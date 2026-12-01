/*
 * WhyCon/WhyCode marker detector.
 *
 * Plain C, no dynamic allocation: the caller provides the memory. The image is mono8 with
 * tightly packed rows and it is only read.
 *
 *     whycon_config_t cfg;
 *     whycon_config_default(&cfg, width, height);
 *     cfg.fx = ...;
 *     whycon_t *w = whycon_init(malloc(whycon_state_size(&cfg)), &cfg);
 *     whycon_set_work(w, malloc(whycon_work_size(width, height)));
 *     int n = whycon_process(w, image, NULL, false);       // for each frame
 *     const whycon_marker_t *m = whycon_get_marker(w, i);  // i = 0 .. n - 1
 *
 * References: Krajnik, Nitsche et al.: A practical multirobot localization system. Journal of
 * Intelligent and Robotic Systems, 2014. Referred to as [1] in the sources.
 */

#ifndef WHYCON_H
#define WHYCON_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define WHYCON_MIN_ID_BITS      2
#define WHYCON_MAX_ID_BITS      12
#define WHYCON_MAX_ID_SAMPLES   10000
#define WHYCON_MAX_MARKERS      1000
#define WHYCON_MAX_IMAGE_DIM    16384

typedef struct {
    int width, height;                      // image dimensions [px]

    float fx, fy, cx, cy;                   // camera intrinsics
    float dist[5];                          // distortion coefficients k1, k2, p1, p2, k3

    float circle_diameter;                  // outer diameter of the black circle [m]
    int num_markers;                        // max number of markers to track
    int min_size;                           // min size of a segment [px]
    int max_diameter;                       // max width and height of a marker in the image [px], 0 if not limited
    float final_circularity_tolerance;      // [%]
    float area_ratio_tolerance;             // [%]
    float center_distance_tolerance_ratio;  // [%]
    float center_distance_tolerance_abs;    // [px]

    bool identify;                          // whether to identify ID
    int id_bits;                            // number of ID bits
    int id_samples;                         // number of samples to identify ID
    int hamming_dist;                       // Hamming distance of ID code
} whycon_config_t;

typedef struct {
    int id;                                 // 0 if the code is not valid, -1 without identification
    float u, v;                             // center in the image [px]
    int size;                               // number of pixels
    int minx, maxx, miny, maxy;             // bounding box in the image [px]
    float x, y, z;                          // position in the camera frame, x forward, y left, z up [m]
    float qx, qy, qz, qw;                   // orientation as quaternion
    float roll, pitch, yaw;                 // orientation as Euler angles [rad]
    float angle;                            // rotation around the surface normal [rad]
} whycon_marker_t;

typedef struct whycon whycon_t;

/* default parameters, camera intrinsics have to be set by the caller */
void whycon_config_default(whycon_config_t *cfg, int width, int height);

bool whycon_config_valid(const whycon_config_t *cfg);

/* size of the memory for whycon_init, 0 if the configuration is not valid */
size_t whycon_state_size(const whycon_config_t *cfg);

/* size of the memory for whycon_set_work, 1 byte per pixel */
size_t whycon_work_size(int width, int height);

/* create a detector in the memory of whycon_state_size bytes aligned as for malloc, NULL on failure */
whycon_t *whycon_init(void *state, const whycon_config_t *cfg);

/* Set the work memory of whycon_work_size bytes of any alignment. It has to stay untouched until the
   last call of whycon_process or until it is set again, e.g. newly allocated for each frame. It is
   accessed randomly, so it should be in a fast memory. */
void whycon_set_work(whycon_t *w, void *work);

/* Detect markers in the next frame, returns their number. Markers are tracked between frames and
   the brightness threshold is adapted from frame to frame. If the overlay is not NULL, the result
   is painted into it (mono8 image of the same size, usually a copy of the input image): inside of
   the markers black, samples of the ID and the rings white if draw_segments is set. */
int whycon_process(whycon_t *w, const uint8_t *image, uint8_t *overlay, bool draw_segments);

/* i-th marker found in the last frame, NULL if out of range */
const whycon_marker_t *whycon_get_marker(const whycon_t *w, int i);

#ifdef __cplusplus
}
#endif

#endif
