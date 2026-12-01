// SPDX-License-Identifier: MIT
//
// Copyright (C) 2025 OpenMV, LLC.
//
// OpenMV wrapper for upstream AprilTag v3.4.5 (configurable fork).
// Provides imlib_find_apriltags() and imlib_find_rects().

#include "imlib.h"
#include "umalloc.h"
#include "fmath.h"

#include "apriltag.h"
#include "common/image_u8.h"
#include "common/matd.h"
#include "common/homography.h"
#include "common/zarray.h"
#include "common/g2d.h"

#ifdef IMLIB_ENABLE_APRILTAGS_TAG16H5
#include "tag16h5.h"
#endif
#ifdef IMLIB_ENABLE_APRILTAGS_TAG25H9
#include "tag25h9.h"
#endif
#ifdef IMLIB_ENABLE_APRILTAGS_TAG36H10
#include "tag36h10.h"
#endif
#ifdef IMLIB_ENABLE_APRILTAGS_TAG36H11
#include "tag36h11.h"
#endif
#ifdef IMLIB_ENABLE_APRILTAGS_TAGCIRCLE21H7
#include "tagCircle21h7.h"
#endif
#ifdef IMLIB_ENABLE_APRILTAGS_TAGCIRCLE49H12
#include "tagCircle49h12.h"
#endif
#ifdef IMLIB_ENABLE_APRILTAGS_TAGCUSTOM48H12
#include "tagCustom48h12.h"
#endif
#ifdef IMLIB_ENABLE_APRILTAGS_TAGSTANDARD41H12
#include "tagStandard41h12.h"
#endif
#ifdef IMLIB_ENABLE_APRILTAGS_TAGSTANDARD52H13
#include "tagStandard52h13.h"
#endif

// Internal AprilTag functions.
extern int quad_update_homographies(struct quad *quad);
extern zarray_t *apriltag_quad_thresh(apriltag_detector_t *td, image_u8_t *im);
extern void refine_edges(apriltag_detector_t *td, image_u8_t *im_orig, struct quad *quad);

#ifdef IMLIB_ENABLE_APRILTAGS
typedef float ippe_real;
#define R_SQRT fast_sqrtf
#define R_FABS fast_fabsf
#define UNDISTORT_ITERS 10

typedef struct {
    ippe_real R[3][3];   /* rotation, row-major          */
    ippe_real t[3];      /* translation, same unit as L  */
    ippe_real err;       /* sum of squared reprojection error (normalized coords) */
} ippe_pose;

/* Camera intrinsics + Brown-Conrady distortion (OpenCV's k1,k2,p1,p2,k3). */
typedef struct {
    ippe_real fx, fy, cx, cy;
    ippe_real k1, k2, p1, p2, k3;
} ippe_camera;

static void ippe_undistort_point(const ippe_camera *c, ippe_real px, ippe_real py,
                                 ippe_real *xn, ippe_real *yn) {
    ippe_real x0 = (px - c->cx) / c->fx;
    ippe_real y0 = (py - c->cy) / c->fy;
    ippe_real x = x0, y = y0;
    for (int i = 0; i < UNDISTORT_ITERS; i++) {
        ippe_real r2 = x * x + y * y;
        ippe_real icdist = 1 / (1 + ((c->k3 * r2 + c->k2) * r2 + c->k1) * r2);
        if (icdist < 0) {
            /* The distortion model isn't invertible here, use the raw point (like OpenCV). */
            x = x0;
            y = y0;
            break;
        }
        ippe_real dx = 2 * c->p1 * x * y + c->p2 * (r2 + 2 * x * x);
        ippe_real dy = c->p1 * (r2 + 2 * y * y) + 2 * c->p2 * x * y;
        x = (x0 - dx) * icdist;
        y = (y0 - dy) * icdist;
    }
    *xn = x;
    *yn = y;
}

/* Solve n x n system in place (augmented matrix a[n][n+1]), partial pivoting. */
static int solve_linear(int n, ippe_real a[8][9], ippe_real *x) {
    for (int col = 0; col < n; col++) {
        int piv = col;
        for (int r = col + 1; r < n; r++) {
            if (R_FABS(a[r][col]) > R_FABS(a[piv][col])) {
                piv = r;
            }
        }
        if (R_FABS(a[piv][col]) < (ippe_real) 1e-12) {
            return -1;
        }
        if (piv != col) {
            for (int k = 0; k <= n; k++) {
                ippe_real t = a[col][k]; a[col][k] = a[piv][k]; a[piv][k] = t;
            }
        }
        for (int r = col + 1; r < n; r++) {
            ippe_real f = a[r][col] / a[col][col];
            for (int k = col; k <= n; k++) {
                a[r][k] -= f * a[col][k];
            }
        }
    }
    for (int r = n - 1; r >= 0; r--) {
        ippe_real s = a[r][n];
        for (int k = r + 1; k < n; k++) {
            s -= a[r][k] * x[k];
        }
        x[r] = s / a[r][r];
    }
    return 0;
}

/* Homography H (h22 = 1) mapping canonical square (+-1) to image points. */
static int square_homography(const ippe_real img[4][2], ippe_real H[3][3]) {
    static const ippe_real obj[4][2] = { {-1, 1}, {1, 1}, {1, -1}, {-1, -1} };
    ippe_real a[8][9], h[8];
    for (int i = 0; i < 4; i++) {
        ippe_real X = obj[i][0], Y = obj[i][1];
        ippe_real u = img[i][0], v = img[i][1];
        ippe_real *r0 = a[2 * i], *r1 = a[2 * i + 1];
        r0[0] = X; r0[1] = Y; r0[2] = 1; r0[3] = 0; r0[4] = 0; r0[5] = 0;
        r0[6] = -u * X; r0[7] = -u * Y; r0[8] = u;
        r1[0] = 0; r1[1] = 0; r1[2] = 0; r1[3] = X; r1[4] = Y; r1[5] = 1;
        r1[6] = -v * X; r1[7] = -v * Y; r1[8] = v;
    }
    if (solve_linear(8, a, h)) {
        return -1;
    }
    H[0][0] = h[0]; H[0][1] = h[1]; H[0][2] = h[2];
    H[1][0] = h[3]; H[1][1] = h[4]; H[1][2] = h[5];
    H[2][0] = h[6]; H[2][1] = h[7]; H[2][2] = 1;
    return 0;
}

/* Least-squares translation for a given rotation (3 unknowns, 8 equations). */
static int compute_translation(const ippe_real obj[4][2], const ippe_real img[4][2],
                               const ippe_real R[3][3], ippe_real t[3]) {
    /* Normal equations M t = b, M = sum A^T A, b = sum A^T y */
    ippe_real M[3][3] = {{0}}, b[3] = {0};
    for (int i = 0; i < 4; i++) {
        ippe_real X = obj[i][0], Y = obj[i][1];
        ippe_real a0 = R[0][0] * X + R[0][1] * Y;
        ippe_real a1 = R[1][0] * X + R[1][1] * Y;
        ippe_real a2 = R[2][0] * X + R[2][1] * Y;
        ippe_real u = img[i][0], v = img[i][1];
        /* rows: [1 0 -u] t = u*a2 - a0 ;  [0 1 -v] t = v*a2 - a1 */
        ippe_real yu = u * a2 - a0, yv = v * a2 - a1;
        M[0][0] += 1;      M[0][2] += -u;
        M[1][1] += 1;      M[1][2] += -v;
        M[2][2] += u * u + v * v;
        b[0] += yu;
        b[1] += yv;
        b[2] += -u * yu - v * yv;
    }
    M[2][0] = M[0][2]; M[2][1] = M[1][2];
    ippe_real det = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                    - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                    + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
    if (R_FABS(det) < (ippe_real) 1e-12) {
        return -1;
    }
    for (int k = 0; k < 3; k++) {
        /* Cramer's rule */
        ippe_real m[3][3];
        for (int r = 0; r < 3; r++) {
            for (int c = 0; c < 3; c++) {
                m[r][c] = (c == k) ? b[r] : M[r][c];
            }
        }
        t[k] = (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])) / det;
    }
    return 0;
}

static ippe_real reproj_error(const ippe_real obj[4][2], const ippe_real img[4][2],
                              const ippe_real R[3][3], const ippe_real t[3]) {
    ippe_real e = 0;
    for (int i = 0; i < 4; i++) {
        ippe_real X = obj[i][0], Y = obj[i][1];
        ippe_real xc = R[0][0] * X + R[0][1] * Y + t[0];
        ippe_real yc = R[1][0] * X + R[1][1] * Y + t[1];
        ippe_real zc = R[2][0] * X + R[2][1] * Y + t[2];
        if (zc <= 0) {
            return FLT_MAX;                /* behind the camera */
        }
        ippe_real du = xc / zc - img[i][0], dv = yc / zc - img[i][1];
        e += du * du + dv * dv;
    }
    return e;
}

static int ippe_square_pose(const ippe_real img[4][2], ippe_real tag_size,
                            ippe_pose *best, ippe_pose *second) {
    ippe_real H[3][3];
    if (square_homography(img, H)) {
        return -1;
    }

    /* Image of the marker centre and the homography's Jacobian there.
     * (Computed on the canonical +-1 square; the scale cancels in R.) */
    ippe_real p = H[0][2], q = H[1][2];
    ippe_real j00 = H[0][0] - H[2][0] * p, j01 = H[0][1] - H[2][1] * p;
    ippe_real j10 = H[1][0] - H[2][0] * q, j11 = H[1][1] - H[2][1] * q;

    /* Rv: rotation taking the z-axis onto the ray v = (p, q, 1). */
    ippe_real n = R_SQRT(p * p + q * q + 1);
    ippe_real vx = p / n, vy = q / n, vz = 1 / n;
    ippe_real kx = -vy, ky = vx;          /* k = z x v (kz = 0) */
    ippe_real f = 1 / (1 + vz);
    ippe_real Rv[3][3] = {
        { 1 - f * ky * ky,  f * kx * ky,      ky },
        { f *kx *ky,      1 - f *kx *kx, -kx },
        { -ky,              kx,               vz },
    };

    /* B = Rv[0:2,0:2] - [p;q] * Rv[2,0:2],  A = B^-1 J */
    ippe_real b00 = Rv[0][0] - p * Rv[2][0], b01 = Rv[0][1] - p * Rv[2][1];
    ippe_real b10 = Rv[1][0] - q * Rv[2][0], b11 = Rv[1][1] - q * Rv[2][1];
    ippe_real bdet = b00 * b11 - b01 * b10;
    if (R_FABS(bdet) < (ippe_real) 1e-12) {
        return -1;
    }
    ippe_real i00 = b11 / bdet, i01 = -b01 / bdet, i10 = -b10 / bdet, i11 = b00 / bdet;
    ippe_real a00 = i00 * j00 + i01 * j10, a01 = i00 * j01 + i01 * j11;
    ippe_real a10 = i10 * j00 + i11 * j10, a11 = i10 * j01 + i11 * j11;

    /* Largest singular value of A */
    ippe_real s00 = a00 * a00 + a01 * a01;
    ippe_real s01 = a00 * a10 + a01 * a11;
    ippe_real s11 = a10 * a10 + a11 * a11;
    ippe_real disc = (s00 - s11) * (s00 - s11) + 4 * s01 * s01;
    ippe_real gamma = R_SQRT((ippe_real) 0.5 * (s00 + s11 + R_SQRT(disc)));
    if (gamma < (ippe_real) 1e-7) {
        return -1;
    }

    ippe_real r00 = a00 / gamma, r01 = a01 / gamma;
    ippe_real r10 = a10 / gamma, r11 = a11 / gamma;
    ippe_real c0 = 1 - r00 * r00 - r10 * r10;
    ippe_real c1 = 1 - r01 * r01 - r11 * r11;
    ippe_real bb0 = R_SQRT(c0 > 0 ? c0 : 0);
    ippe_real bb1 = R_SQRT(c1 > 0 ? c1 : 0);
    if (-(r00 * r01 + r10 * r11) < 0) {
        bb1 = -bb1;
    }

    const ippe_real h = tag_size / 2;
    const ippe_real obj[4][2] = { {-h, h}, {h, h}, {h, -h}, {-h, -h} };
    ippe_pose sol[2];

    for (int s = 0; s < 2; s++) {
        ippe_real sb0 = s ? -bb0 : bb0, sb1 = s ? -bb1 : bb1;
        /* columns of the local rotation: c1 = (r00,r10,sb0), c2 = (r01,r11,sb1), c3 = c1 x c2 */
        ippe_real Ml[3][3] = {
            { r00, r01, r10 * sb1 - sb0 * r11 },
            { r10, r11, sb0 * r01 - r00 * sb1 },
            { sb0, sb1, r00 * r11 - r10 * r01 },
        };
        for (int r = 0; r < 3; r++) {
            for (int c = 0; c < 3; c++) {
                sol[s].R[r][c] = Rv[r][0] * Ml[0][c] + Rv[r][1] * Ml[1][c] + Rv[r][2] * Ml[2][c];
            }
        }
        if (compute_translation(obj, img, sol[s].R, sol[s].t)) {
            return -1;
        }
        sol[s].err = reproj_error(obj, img, sol[s].R, sol[s].t);
    }

    int bi = (sol[1].err < sol[0].err) ? 1 : 0;
    if (!(sol[bi].err < FLT_MAX)) {
        return -1;                           /* also rejects NaN */
    }
    *best = sol[bi];
    if (second) {
        *second = sol[1 - bi];
    }
    return 0;
}

void imlib_find_apriltags(list_t *out, image_t *ptr, rectangle_t *roi, apriltag_families_t families,
                          float fx, float fy, float cx, float cy,
                          float k1, float k2, float p1, float p2, float k3, float tag_size) {
    apriltag_detector_t *td = apriltag_detector_create();
    td->nthreads = 1;
    td->wp = workerpool_create(td->nthreads);

    // Create and add requested tag families.
    #ifdef IMLIB_ENABLE_APRILTAGS_TAG16H5
    apriltag_family_t *tf_tag16h5 = NULL;
    if (families & TAG16H5) {
        tf_tag16h5 = tag16h5_create();
        apriltag_detector_add_family(td, tf_tag16h5);
    }
    #endif

    #ifdef IMLIB_ENABLE_APRILTAGS_TAG25H9
    apriltag_family_t *tf_tag25h9 = NULL;
    if (families & TAG25H9) {
        tf_tag25h9 = tag25h9_create();
        apriltag_detector_add_family(td, tf_tag25h9);
    }
    #endif

    #ifdef IMLIB_ENABLE_APRILTAGS_TAG36H10
    apriltag_family_t *tf_tag36h10 = NULL;
    if (families & TAG36H10) {
        tf_tag36h10 = tag36h10_create();
        apriltag_detector_add_family(td, tf_tag36h10);
    }
    #endif

    #ifdef IMLIB_ENABLE_APRILTAGS_TAG36H11
    apriltag_family_t *tf_tag36h11 = NULL;
    if (families & TAG36H11) {
        tf_tag36h11 = tag36h11_create();
        apriltag_detector_add_family(td, tf_tag36h11);
    }
    #endif

    #ifdef IMLIB_ENABLE_APRILTAGS_TAGCIRCLE21H7
    apriltag_family_t *tf_tagCircle21h7 = NULL;
    if (families & TAGCIRCLE21H7) {
        tf_tagCircle21h7 = tagCircle21h7_create();
        apriltag_detector_add_family(td, tf_tagCircle21h7);
    }
    #endif

    #ifdef IMLIB_ENABLE_APRILTAGS_TAGCIRCLE49H12
    apriltag_family_t *tf_tagCircle49h12 = NULL;
    if (families & TAGCIRCLE49H12) {
        tf_tagCircle49h12 = tagCircle49h12_create();
        apriltag_detector_add_family(td, tf_tagCircle49h12);
    }
    #endif

    #ifdef IMLIB_ENABLE_APRILTAGS_TAGCUSTOM48H12
    apriltag_family_t *tf_tagCustom48h12 = NULL;
    if (families & TAGCUSTOM48H12) {
        tf_tagCustom48h12 = tagCustom48h12_create();
        apriltag_detector_add_family(td, tf_tagCustom48h12);
    }
    #endif

    #ifdef IMLIB_ENABLE_APRILTAGS_TAGSTANDARD41H12
    apriltag_family_t *tf_tagStandard41h12 = NULL;
    if (families & TAGSTANDARD41H12) {
        tf_tagStandard41h12 = tagStandard41h12_create();
        apriltag_detector_add_family(td, tf_tagStandard41h12);
    }
    #endif

    #ifdef IMLIB_ENABLE_APRILTAGS_TAGSTANDARD52H13
    apriltag_family_t *tf_tagStandard52h13 = NULL;
    if (families & TAGSTANDARD52H13) {
        tf_tagStandard52h13 = tagStandard52h13_create();
        apriltag_detector_add_family(td, tf_tagStandard52h13);
    }
    #endif

    // Allocate grayscale image from frame buffer.
    image_t img;
    img.w = roi->w;
    img.h = roi->h;
    img.pixfmt = PIXFORMAT_GRAYSCALE;
    img.data = uma_malloc(image_size(&img), UMA_CACHE);
    imlib_draw_image(&img, ptr, 0, 0, 1.0f, 1.0f, roi, -1, 255, NULL, NULL, 0, NULL, NULL, NULL, NULL);

    image_u8_t im = {
        .width = roi->w,
        .height = roi->h,
        .stride = roi->w,
        .buf = img.data,
    };

    zarray_t *detections = apriltag_detector_detect(td, &im);
    list_init(out, sizeof(find_apriltags_list_lnk_data_t));

    const ippe_camera cam = { fx, fy, cx, cy, k1, k2, p1, p2, k3 };

    for (int i = 0, j = zarray_size(detections); i < j; i++) {
        apriltag_detection_t *det;
        zarray_get(detections, i, &det);

        find_apriltags_list_lnk_data_t lnk_data;
        rectangle_init(&(lnk_data.rect),
                       fast_roundf(det->p[0][0]) + roi->x,
                       fast_roundf(det->p[0][1]) + roi->y, 0, 0);

        for (size_t k = 1, l = (sizeof(det->p) / sizeof(det->p[0])); k < l; k++) {
            rectangle_t temp;
            rectangle_init(&temp,
                           fast_roundf(det->p[k][0]) + roi->x,
                           fast_roundf(det->p[k][1]) + roi->y, 0, 0);
            rectangle_united(&(lnk_data.rect), &temp);
        }

        lnk_data.corners[0].x = fast_roundf(det->p[3][0]) + roi->x;
        lnk_data.corners[0].y = fast_roundf(det->p[3][1]) + roi->y;
        lnk_data.corners[1].x = fast_roundf(det->p[2][0]) + roi->x;
        lnk_data.corners[1].y = fast_roundf(det->p[2][1]) + roi->y;
        lnk_data.corners[2].x = fast_roundf(det->p[1][0]) + roi->x;
        lnk_data.corners[2].y = fast_roundf(det->p[1][1]) + roi->y;
        lnk_data.corners[3].x = fast_roundf(det->p[0][0]) + roi->x;
        lnk_data.corners[3].y = fast_roundf(det->p[0][1]) + roi->y;

        lnk_data.id = det->id;
        lnk_data.family = 0;

        #ifdef IMLIB_ENABLE_APRILTAGS_TAG16H5
        if (tf_tag16h5 && det->family == tf_tag16h5) {
            lnk_data.family |= TAG16H5;
        }
        #endif
        #ifdef IMLIB_ENABLE_APRILTAGS_TAG25H9
        if (tf_tag25h9 && det->family == tf_tag25h9) {
            lnk_data.family |= TAG25H9;
        }
        #endif
        #ifdef IMLIB_ENABLE_APRILTAGS_TAG36H10
        if (tf_tag36h10 && det->family == tf_tag36h10) {
            lnk_data.family |= TAG36H10;
        }
        #endif
        #ifdef IMLIB_ENABLE_APRILTAGS_TAG36H11
        if (tf_tag36h11 && det->family == tf_tag36h11) {
            lnk_data.family |= TAG36H11;
        }
        #endif
        #ifdef IMLIB_ENABLE_APRILTAGS_TAGCIRCLE21H7
        if (tf_tagCircle21h7 && det->family == tf_tagCircle21h7) {
            lnk_data.family |= TAGCIRCLE21H7;
        }
        #endif
        #ifdef IMLIB_ENABLE_APRILTAGS_TAGCIRCLE49H12
        if (tf_tagCircle49h12 && det->family == tf_tagCircle49h12) {
            lnk_data.family |= TAGCIRCLE49H12;
        }
        #endif
        #ifdef IMLIB_ENABLE_APRILTAGS_TAGCUSTOM48H12
        if (tf_tagCustom48h12 && det->family == tf_tagCustom48h12) {
            lnk_data.family |= TAGCUSTOM48H12;
        }
        #endif
        #ifdef IMLIB_ENABLE_APRILTAGS_TAGSTANDARD41H12
        if (tf_tagStandard41h12 && det->family == tf_tagStandard41h12) {
            lnk_data.family |= TAGSTANDARD41H12;
        }
        #endif
        #ifdef IMLIB_ENABLE_APRILTAGS_TAGSTANDARD52H13
        if (tf_tagStandard52h13 && det->family == tf_tagStandard52h13) {
            lnk_data.family |= TAGSTANDARD52H13;
        }
        #endif

        lnk_data.hamming = det->hamming;
        lnk_data.centroid_x = det->c[0] + roi->x;
        lnk_data.centroid_y = det->c[1] + roi->y;
        lnk_data.goodness = 1.0; // removed in upstream v3.4.5
        lnk_data.decision_margin = det->decision_margin / 255.0f;

        // The camera intrinsics are relative to the image, so undo the roi offset.
        ippe_real corners[4][2];
        for (int k = 0; k < 4; k++) {
            ippe_undistort_point(&cam, det->p[k][0] + roi->x, det->p[k][1] + roi->y,
                                 &corners[k][0], &corners[k][1]);
        }

        // The pose is left zeroed if it can't be solved (z_translation is never zero otherwise).
        lnk_data.x_translation = 0.0f;
        lnk_data.y_translation = 0.0f;
        lnk_data.z_translation = 0.0f;
        lnk_data.x_rotation = 0.0f;
        lnk_data.y_rotation = 0.0f;
        lnk_data.z_rotation = 0.0f;

        ippe_pose pose;
        if (ippe_square_pose(corners, tag_size, &pose, NULL) == 0) {
            // IPPE's camera frame is x-right, y-down, z-forward. Negate y/z (a 180 degree rotation
            // about x) to report the pose with y-up and the camera looking down -z.
            lnk_data.x_translation = pose.t[0];
            lnk_data.y_translation = -pose.t[1];
            lnk_data.z_translation = -pose.t[2];
            float r21 = -pose.R[2][1], r22 = -pose.R[2][2];
            lnk_data.x_rotation = fast_atan2f(r21, r22);
            lnk_data.y_rotation = fast_atan2f(pose.R[2][0], fast_sqrtf(r21 * r21 + r22 * r22));
            lnk_data.z_rotation = fast_atan2f(-pose.R[1][0], pose.R[0][0]);
        }

        list_push_back(out, &lnk_data);
    }

    apriltag_detections_destroy(detections);
    apriltag_detector_destroy(td);

    // Destroy tag families.
    #ifdef IMLIB_ENABLE_APRILTAGS_TAG16H5
    if (tf_tag16h5) {
        tag16h5_destroy(tf_tag16h5);
    }
    #endif
    #ifdef IMLIB_ENABLE_APRILTAGS_TAG25H9
    if (tf_tag25h9) {
        tag25h9_destroy(tf_tag25h9);
    }
    #endif
    #ifdef IMLIB_ENABLE_APRILTAGS_TAG36H10
    if (tf_tag36h10) {
        tag36h10_destroy(tf_tag36h10);
    }
    #endif
    #ifdef IMLIB_ENABLE_APRILTAGS_TAG36H11
    if (tf_tag36h11) {
        tag36h11_destroy(tf_tag36h11);
    }
    #endif
    #ifdef IMLIB_ENABLE_APRILTAGS_TAGCIRCLE21H7
    if (tf_tagCircle21h7) {
        tagCircle21h7_destroy(tf_tagCircle21h7);
    }
    #endif
    #ifdef IMLIB_ENABLE_APRILTAGS_TAGCIRCLE49H12
    if (tf_tagCircle49h12) {
        tagCircle49h12_destroy(tf_tagCircle49h12);
    }
    #endif
    #ifdef IMLIB_ENABLE_APRILTAGS_TAGCUSTOM48H12
    if (tf_tagCustom48h12) {
        tagCustom48h12_destroy(tf_tagCustom48h12);
    }
    #endif
    #ifdef IMLIB_ENABLE_APRILTAGS_TAGSTANDARD41H12
    if (tf_tagStandard41h12) {
        tagStandard41h12_destroy(tf_tagStandard41h12);
    }
    #endif
    #ifdef IMLIB_ENABLE_APRILTAGS_TAGSTANDARD52H13
    if (tf_tagStandard52h13) {
        tagStandard52h13_destroy(tf_tagStandard52h13);
    }
    #endif

    uma_free(img.data);
}
#endif //IMLIB_ENABLE_APRILTAGS

#ifdef IMLIB_ENABLE_FIND_RECTS
void imlib_find_rects(list_t *out, image_t *ptr, rectangle_t *roi, uint32_t threshold) {
    int r_diag_len = fast_roundf(fast_sqrtf((roi->w * roi->w) + (roi->h * roi->h))) * 2;

    apriltag_detector_t *td = apriltag_detector_create();
    td->nthreads = 1;
    td->wp = workerpool_create(td->nthreads);

    // Register dummy tag families so that apriltag_quad_thresh accepts
    // both normal and reversed-border quads (needed for rect detection).
    apriltag_family_t dummy_normal = { .width_at_border = 6, .reversed_border = false };
    apriltag_family_t dummy_reversed = { .width_at_border = 6, .reversed_border = true };
    apriltag_family_t *dnp = &dummy_normal, *drp = &dummy_reversed;
    zarray_add(td->tag_families, &dnp);
    zarray_add(td->tag_families, &drp);

    // Allocate grayscale image from frame buffer.
    image_t img;
    img.w = roi->w;
    img.h = roi->h;
    img.pixfmt = PIXFORMAT_GRAYSCALE;
    img.data = uma_malloc(image_size(&img), UMA_CACHE);
    imlib_draw_image(&img, ptr, 0, 0, 1.f, 1.f, roi, -1, 255, NULL, NULL, 0, NULL, NULL, NULL, NULL);

    image_u8_t im = {
        .width = roi->w,
        .height = roi->h,
        .stride = roi->w,
        .buf = img.data,
    };

    // Decimate image for quad detection (same as apriltag_detector_detect).
    image_u8_t *quad_im = &im;
    if (td->quad_decimate > 1) {
        quad_im = image_u8_decimate(&im, td->quad_decimate);
    }

    zarray_t *detections = apriltag_quad_thresh(td, quad_im);
    td->nquads = zarray_size(detections);

    // Scale quad corners back to original resolution.
    if (td->quad_decimate > 1) {
        for (int i = 0; i < zarray_size(detections); i++) {
            struct quad *q;
            zarray_get_volatile(detections, i, &q);
            for (int j = 0; j < 4; j++) {
                q->p[j][0] *= td->quad_decimate;
                q->p[j][1] *= td->quad_decimate;
            }
        }
        image_u8_destroy(quad_im);
    }

    // Refine edges and compute homographies for each quad.
    for (int i = 0; i < zarray_size(detections); i++) {
        struct quad *quad_original;
        zarray_get_volatile(detections, i, &quad_original);

        if (td->refine_edges) {
            refine_edges(td, &im, quad_original);
        }

        if (quad_update_homographies(quad_original)) {
            continue;
        }
    }

    // Remove overlapping quads.
    zarray_t *poly0 = g2d_polygon_create_zeros(4);
    zarray_t *poly1 = g2d_polygon_create_zeros(4);

    for (int i0 = 0; i0 < zarray_size(detections); i0++) {
        struct quad *det0;
        zarray_get_volatile(detections, i0, &det0);

        for (int k = 0; k < 4; k++) {
            double p[2] = { det0->p[k][0], det0->p[k][1] };
            zarray_set(poly0, k, p, NULL);
        }

        for (int i1 = i0 + 1; i1 < zarray_size(detections); i1++) {
            struct quad *det1;
            zarray_get_volatile(detections, i1, &det1);

            for (int k = 0; k < 4; k++) {
                double p[2] = { det1->p[k][0], det1->p[k][1] };
                zarray_set(poly1, k, p, NULL);
            }

            if (g2d_polygon_overlaps_polygon(poly0, poly1)) {
                matd_destroy(det1->H);
                matd_destroy(det1->Hinv);
                zarray_remove_index(detections, i1, 1);
                i1--;
            }
        }
    }

    zarray_destroy(poly0);
    zarray_destroy(poly1);

    list_init(out, sizeof(find_rects_list_lnk_data_t));

    int *theta_buffer = uma_malloc(sizeof(int) * r_diag_len, UMA_DTCM);
    uint32_t *mag_buffer = uma_malloc(sizeof(uint32_t) * r_diag_len, UMA_DTCM);
    point_t *point_buffer = uma_malloc(sizeof(point_t) * r_diag_len, UMA_DTCM);

    for (int i = 0, j = zarray_size(detections); i < j; i++) {
        struct quad *det;
        zarray_get_volatile(detections, i, &det);

        if (!det->H) {
            continue;
        }

        line_t lines[4];
        lines[0].x1 = fast_roundf(det->p[0][0]) + roi->x; lines[0].y1 = fast_roundf(det->p[0][1]) + roi->y;
        lines[0].x2 = fast_roundf(det->p[1][0]) + roi->x; lines[0].y2 = fast_roundf(det->p[1][1]) + roi->y;
        lines[1].x1 = fast_roundf(det->p[1][0]) + roi->x; lines[1].y1 = fast_roundf(det->p[1][1]) + roi->y;
        lines[1].x2 = fast_roundf(det->p[2][0]) + roi->x; lines[1].y2 = fast_roundf(det->p[2][1]) + roi->y;
        lines[2].x1 = fast_roundf(det->p[2][0]) + roi->x; lines[2].y1 = fast_roundf(det->p[2][1]) + roi->y;
        lines[2].x2 = fast_roundf(det->p[3][0]) + roi->x; lines[2].y2 = fast_roundf(det->p[3][1]) + roi->y;
        lines[3].x1 = fast_roundf(det->p[3][0]) + roi->x; lines[3].y1 = fast_roundf(det->p[3][1]) + roi->y;
        lines[3].x2 = fast_roundf(det->p[0][0]) + roi->x; lines[3].y2 = fast_roundf(det->p[0][1]) + roi->y;

        uint32_t magnitude = 0;

        for (int k = 0; k < 4; k++) {
            if (!lb_clip_line(&lines[k], 0, 0, ptr->w, ptr->h)) {
                continue;
            }

            size_t index = trace_line(ptr, &lines[k], theta_buffer, mag_buffer, point_buffer);

            for (int m = 0; m < index; m++) {
                magnitude += mag_buffer[m];
            }
        }

        if (magnitude < threshold) {
            continue;
        }

        find_rects_list_lnk_data_t lnk_data;
        rectangle_init(&(lnk_data.rect),
                       fast_roundf(det->p[0][0]) + roi->x,
                       fast_roundf(det->p[0][1]) + roi->y, 0, 0);

        for (size_t k = 1, l = (sizeof(det->p) / sizeof(det->p[0])); k < l; k++) {
            rectangle_t temp;
            rectangle_init(&temp,
                           fast_roundf(det->p[k][0]) + roi->x,
                           fast_roundf(det->p[k][1]) + roi->y, 0, 0);
            rectangle_united(&(lnk_data.rect), &temp);
        }

        lnk_data.corners[0].x = fast_roundf(det->p[3][0]) + roi->x;
        lnk_data.corners[0].y = fast_roundf(det->p[3][1]) + roi->y;
        lnk_data.corners[1].x = fast_roundf(det->p[2][0]) + roi->x;
        lnk_data.corners[1].y = fast_roundf(det->p[2][1]) + roi->y;
        lnk_data.corners[2].x = fast_roundf(det->p[1][0]) + roi->x;
        lnk_data.corners[2].y = fast_roundf(det->p[1][1]) + roi->y;
        lnk_data.corners[3].x = fast_roundf(det->p[0][0]) + roi->x;
        lnk_data.corners[3].y = fast_roundf(det->p[0][1]) + roi->y;

        lnk_data.magnitude = magnitude;

        list_push_back(out, &lnk_data);
    }

    // Clean up quads.
    for (int i = 0; i < zarray_size(detections); i++) {
        struct quad *quad;
        zarray_get_volatile(detections, i, &quad);
        if (quad->H) {
            matd_destroy(quad->H);
        }
        if (quad->Hinv) {
            matd_destroy(quad->Hinv);
        }
    }

    zarray_destroy(detections);
    apriltag_detector_destroy(td);

    uma_free(point_buffer);
    uma_free(mag_buffer);
    uma_free(theta_buffer);
    uma_free(img.data);
}
#endif //IMLIB_ENABLE_FIND_RECTS
