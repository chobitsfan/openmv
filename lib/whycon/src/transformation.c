/*
 * Date:      2014
 * Author:   Tom Krajnik, Matias Nitsche
 * Description: Transforms detected ellipse position and dimensions to the camera-centric 3D coordinate frame. The method is described in Chapter 4 of the article [1].
 * Licence: if you use this for your research, please cite [1].
 * References: [1] Krajnik, Nitsche et al.: A practical multirobot localization system. Journal of Intelligent and Robotic Systems, 2014.
 *
 * Conic and its eigenvalues are calculated in double precision: the eigenvalues differ by several
 * orders of magnitude, so that single precision is not sufficient for the small one.
 */

#include <math.h>
#include <string.h>

#include "whycon/whycon_internal.h"

/* eigenvalues (descending) and eigenvectors (rows of vec) of a symmetric 3x3 matrix, Jacobi method */
static void eigen_symmetric(double a[3][3], double val[3], double vec[3][3])
{
    double v[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};     // eigenvectors in columns

    for (int sweep = 0; sweep < 30; sweep++)
    {
        const double off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
        const double diag = a[0][0] * a[0][0] + a[1][1] * a[1][1] + a[2][2] * a[2][2];
        if (off <= diag * (double)1e-32f)
            break;

        for (int p = 0; p < 2; p++)
        {
            for (int q = p + 1; q < 3; q++)
            {
                if (a[p][q] == 0)
                    continue;

                // rotation which zeroes a[p][q]
                const double theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
                const double t = (theta >= 0 ? 1 : -1) / (fabs(theta) + sqrt(theta * theta + 1));
                const double c = 1 / sqrt(t * t + 1);
                const double s = t * c;

                for (int k = 0; k < 3; k++)
                {
                    const double akp = a[k][p], akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < 3; k++)
                {
                    const double apk = a[p][k], aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for (int k = 0; k < 3; k++)
                {
                    const double vkp = v[k][p], vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }

    int order[3] = {0, 1, 2};
    for (int i = 0; i < 3; i++)
    {
        const int k = (i == 1) ? 1 : 0;
        if (a[order[k]][order[k]] < a[order[k + 1]][order[k + 1]])
        {
            const int tmp = order[k];
            order[k] = order[k + 1];
            order[k + 1] = tmp;
        }
    }

    for (int i = 0; i < 3; i++)
    {
        val[i] = a[order[i]][order[i]];
        for (int k = 0; k < 3; k++)
            vec[i][k] = v[k][order[i]];
    }
}

/* project a point in camera coords to the image, "plumb bob" distortion model */
static void project(const whycon_config_t *cfg, double x, double y, double z, float *u, float *v)
{
    const double iz = (z != 0) ? 1 / z : 1;
    const double xn = x * iz;
    const double yn = y * iz;

    const double k1 = (double)cfg->dist[0], k2 = (double)cfg->dist[1], p1 = (double)cfg->dist[2];
    const double p2 = (double)cfg->dist[3], k3 = (double)cfg->dist[4];
    const double r2 = xn * xn + yn * yn;
    const double radial = 1 + ((k3 * r2 + k2) * r2 + k1) * r2;
    const double xd = xn * radial + 2 * p1 * xn * yn + p2 * (r2 + 2 * xn * xn);
    const double yd = yn * radial + p1 * (r2 + 2 * yn * yn) + 2 * p2 * xn * yn;

    *u = (float)(xd * (double)cfg->fx + (double)cfg->cx);
    *v = (float)(yd * (double)cfg->fy + (double)cfg->cy);
}

/* image to canonical coords (unbarrel + focal center and length) */
static void undistort(const whycon_config_t *cfg, float u, float v, double *x, double *y)
{
    const double k1 = (double)cfg->dist[0], k2 = (double)cfg->dist[1], p1 = (double)cfg->dist[2];
    const double p2 = (double)cfg->dist[3], k3 = (double)cfg->dist[4];
    const double xd = ((double)u - (double)cfg->cx) / (double)cfg->fx;
    const double yd = ((double)v - (double)cfg->cy) / (double)cfg->fy;
    double xn = xd;
    double yn = yd;

    // inverse of the distortion by fixed-point iteration
    for (int i = 0; i < 5; i++)
    {
        const double r2 = xn * xn + yn * yn;
        const double inv_radial = 1 / (1 + ((k3 * r2 + k2) * r2 + k1) * r2);
        if (inv_radial < 0)
        {
            // too far from the image center for the model, leave the point distorted
            xn = xd;
            yn = yd;
            break;
        }
        const double dx = 2 * p1 * xn * yn + p2 * (r2 + 2 * xn * xn);
        const double dy = p1 * (r2 + 2 * yn * yn) + 2 * p2 * xn * yn;
        xn = (xd - dx) * inv_radial;
        yn = (yd - dy) * inv_radial;
    }

    *x = xn;
    *y = yn;
}

/* calculate the pattern 3D position from its ellipse characteristic equation, see 4.3 of [1] */
static void calc_eigen(const whycon_config_t *cfg, double conic[3][3], whycon_solutions_t *result)
{
    double val[3];
    double vec[3][3];
    eigen_symmetric(conic, val, vec);

    const double L0 = val[0], L1 = val[1], L2 = val[2];

    // partial calculation
    const double c0 = sqrt((L0 - L1) / (L0 - L2));
    const double c0x = c0 * vec[0][0];
    const double c0y = c0 * vec[0][1];
    const double c0z = c0 * vec[0][2];
    const double c1 = sqrt((L1 - L2) / (L0 - L2));
    const double c1x = c1 * vec[2][0];
    const double c1y = c1 * vec[2][1];
    const double c1z = c1 * vec[2][2];
    const double c2 = (double)cfg->circle_diameter / sqrt(-L0 * L2) / 2;

    memset(result, 0, sizeof(*result));
    int idx = 0;

    // solving for all combinations of signs
    for (int i = 0; i < 8 && idx < 2; i++)
    {
        const int s0 = (i & 4) ? -1 : 1;
        const int s1 = (i & 2) ? -1 : 1;
        const int s2 = (i & 1) ? -1 : 1;

        const double n2 = s0 * c0z + s1 * c1z;
        const double t2 = s2 * c2 * (s0 * L2 * c0z + s1 * L0 * c1z);

        // restrictions on orientations
        if (n2 > 0 && t2 > 0)
        {
            const double t0 = s2 * c2 * (s0 * L2 * c0x + s1 * L0 * c1x);
            const double t1 = s2 * c2 * (s0 * L2 * c0y + s1 * L0 * c1y);

            result->n[idx][0] = (float)(s0 * c0x + s1 * c1x);
            result->n[idx][1] = (float)(s0 * c0y + s1 * c1y);
            result->n[idx][2] = (float)n2;

            /* image coords -> camera coords
                   t2  ~  z -> x
                  -t0  ~ -x -> y
                  -t1  ~ -y -> z */
            result->t[idx][0] = (float)t2;
            result->t[idx][1] = (float)-t0;
            result->t[idx][2] = (float)-t1;

            project(cfg, t0, t1, t2, &result->u[idx], &result->v[idx]);
            idx++;
        }
    }
}

void whycon_calc_solutions(const whycon_config_t *cfg, const whycon_ellipse_t *e, whycon_solutions_t *s)
{
    double x, y, x1, x2, y1, y2;

    /* transformation to the canonical camera coordinates, see 4.1 of [1] */
    undistort(cfg, e->x, e->y, &x, &y);

    // vertices and semiaxis of the major axis
    undistort(cfg, e->x + e->v0 * e->m0 * 2, e->y + e->v1 * e->m0 * 2, &x1, &y1);
    undistort(cfg, e->x - e->v0 * e->m0 * 2, e->y - e->v1 * e->m0 * 2, &x2, &y2);
    const double major = sqrt((x1 - x2) * (x1 - x2) + (y1 - y2) * (y1 - y2)) / 2;
    const double v0 = (x2 - x1) / major / 2;
    const double v1 = (y2 - y1) / major / 2;

    // vertices and semiaxis of the minor axis
    undistort(cfg, e->x + e->v1 * e->m1 * 2, e->y - e->v0 * e->m1 * 2, &x1, &y1);
    undistort(cfg, e->x - e->v1 * e->m1 * 2, e->y + e->v0 * e->m1 * 2, &x2, &y2);
    const double minor = sqrt((x1 - x2) * (x1 - x2) + (y1 - y2) * (y1 - y2)) / 2;

    /* construct the ellipse characteristic equation, see 4.2 of [1] */
    const double ia = 1 / (major * major);
    const double ib = 1 / (minor * minor);
    const double a = v0 * v0 * ia + v1 * v1 * ib;
    const double b = v0 * v1 * (ia - ib);
    const double c = v0 * v0 * ib + v1 * v1 * ia;
    const double d = -x * a - b * y;
    const double f = -y * c - b * x;
    const double g = a * x * x + c * y * y + 2 * b * x * y - 1;
    double conic[3][3] = {{a, b, d}, {b, c, f}, {d, f, g}};     // matrix of conic coefficients, see 4.2 of [1]

    calc_eigen(cfg, conic, s);
}

static void normalize(float *v, int len)
{
    float norm = 0;
    for (int i = 0; i < len; i++)
        norm += v[i] * v[i];
    norm = sqrtf(norm);
    for (int i = 0; i < len; i++)
        v[i] = (norm > 0) ? v[i] / norm : 0;
}

/* Hamilton product of quaternions x, y, z, w */
static void hamilton_product(const float q1[4], const float q2[4], float q3[4])
{
    q3[0] = q1[3] * q2[0] + q1[0] * q2[3] + q1[1] * q2[2] - q1[2] * q2[1];
    q3[1] = q1[3] * q2[1] - q1[0] * q2[2] + q1[1] * q2[3] + q1[2] * q2[0];
    q3[2] = q1[3] * q2[2] + q1[0] * q2[1] - q1[1] * q2[0] + q1[2] * q2[3];
    q3[3] = q1[3] * q2[3] - q1[0] * q2[0] - q1[1] * q2[1] - q1[2] * q2[2];
    normalize(q3, 4);
}

static void axis_angle(const float axis[3], float angle, float q[4])
{
    const float s = sinf(angle / 2);
    q[0] = axis[0] * s;
    q[1] = axis[1] * s;
    q[2] = axis[2] * s;
    q[3] = cosf(angle / 2);
    normalize(q, 4);
}

// http://www.euclideanspace.com/maths/geometry/rotations/conversions/angleToQuaternion/index.htm
// https://en.wikipedia.org/wiki/Quaternion#Hamilton_product
void whycon_calc_orientation(const float normal[3], whycon_marker_t *marker)
{
    // rotation from the initial normal (1, 0, 0) to the final one
    float final_norm[3] = {normal[2], -normal[0], -normal[1]};
    normalize(final_norm, 3);

    // final_norm x initial_norm
    float axis[3] = {0, final_norm[2], -final_norm[1]};
    normalize(axis, 3);

    const float dot = fmaxf(-1.0f, fminf(1.0f, final_norm[0]));
    float q1[4], q2[4], q3[4], q[4];
    axis_angle(axis, -acosf(dot), q1);

    // rotation around the final normal
    float angle = marker->angle;
    if (angle > WHYCON_PI)
        angle -= 2 * WHYCON_PI;
    axis_angle(final_norm, angle, q2);

    const float flip[4] = {0, 0, 1, 0};
    hamilton_product(q2, q1, q3);
    hamilton_product(q3, flip, q);

    marker->qx = q[0];
    marker->qy = q[1];
    marker->qz = q[2];
    marker->qw = q[3];

    // https://en.wikipedia.org/wiki/Conversion_between_quaternions_and_Euler_angles
    marker->roll = atan2f(2 * (q[3] * q[0] + q[1] * q[2]), 1 - 2 * (q[0] * q[0] + q[1] * q[1]));

    const float sinp = 2 * (q[3] * q[1] - q[2] * q[0]);
    if (fabsf(sinp) >= 1)
        marker->pitch = copysignf(WHYCON_PI / 2, sinp);     // use 90 degrees if out of range
    else
        marker->pitch = asinf(sinp);

    marker->yaw = atan2f(2 * (q[3] * q[2] + q[0] * q[1]), 1 - 2 * (q[1] * q[1] + q[2] * q[2]));
}
