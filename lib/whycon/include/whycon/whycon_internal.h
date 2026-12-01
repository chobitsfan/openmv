#ifndef WHYCON_INTERNAL_H
#define WHYCON_INTERNAL_H

#include "whycon/whycon.h"

#define WHYCON_PI 3.14159265358979323846f

/* --- necklace code (marker ID) --- */

typedef struct {
    int16_t id;         // -1 if not a valid code
    int16_t rotation;   // rotation of the code relative to the first one with the same ID
} whycon_necklace_t;

/* precalculate IDs of all codes, table of 2^bits items */
void whycon_necklace_init(whycon_necklace_t *table, int bits, int min_hamming);

/* Decode 2 * bits samples of the Manchester encoded ID. Returns ID, -1 if it is not valid,
   and the rotation angle of the marker. */
int whycon_necklace_decode(const whycon_necklace_t *table, int bits, int samples, const uint8_t *code,
                           int max_index, float v0, float v1, float *angle);

/* --- transformation of ellipse to 3D --- */

typedef struct {
    float x, y;         // center in the image
    float m0, m1;       // square roots of eigenvalues of the covariance matrix, see 3.3 of [1]
    float v0, v1;       // eigenvector of the covariance matrix, see 3.3 of [1]
} whycon_ellipse_t;

typedef struct {
    float u[2], v[2];   // centers in the image
    float n[2][3];      // both solutions of the surface normal
    float t[2][3];      // both solutions of the position
} whycon_solutions_t;

/* calculate both solutions of the marker pose from its ellipse, see 4.1-4.3 of [1] */
void whycon_calc_solutions(const whycon_config_t *cfg, const whycon_ellipse_t *e, whycon_solutions_t *s);

/* calculate quaternion and Euler angles from the surface normal and marker->angle */
void whycon_calc_orientation(const float normal[3], whycon_marker_t *marker);

/* --- detector --- */

typedef struct {
    int x, y;                       // center of the bounding box
    int size;                       // number of pixels
    int minx, maxx, miny, maxy;     // bounding box
    int mean;                       // mean brightness
} whycon_segment_t;

/* tracks one marker */
typedef struct {
    bool valid;                     // marker found in the last call
    bool claimed;                   // marker found in the current frame
    bool last_track_ok;             // marker was found without examining anything else
    int threshold;                  // current brightness threshold
    int num_failed;                 // number of failures since the last success
    whycon_segment_t inner;         // the last found inner segment
    whycon_marker_t marker;
} whycon_detector_t;

struct whycon {
    whycon_config_t cfg;
    int num_found;
    uint8_t *labels;                // state of pixels, width * height
    int32_t *queue;                 // positions of pixels of the examined segments, width * height
    int queue_start, queue_end, queue_old_start;
    int num_segments;               // number of segments examined in the current call
    whycon_detector_t *detectors;   // cfg.num_markers
    int32_t *found;                 // indices of detectors with markers found in the last frame
    whycon_necklace_t *necklace;    // 2^id_bits
    float *sample_cos, *sample_sin; // id_samples
    float *sample_x[2], *sample_y[2];
    float *signal;
    uint8_t *binary;
};

void whycon_labels_clear(whycon_t *w);

/* find one marker, see Algorithm 2 of [1], continue from its last position if it is valid */
void whycon_find_marker(whycon_t *w, whycon_detector_t *d, const uint8_t *image, uint8_t *overlay, bool draw_segments);

#endif
