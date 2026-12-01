#include <limits.h>
#include <math.h>
#include <string.h>

#include "whycon/whycon_internal.h"

/* labels of pixels: color, direction from which the flood fill came and progress */
enum {
    UNKNOWN = 0,
    BLACK = 1,
    WHITE = 2,
    COLOR_MASK = 3,
    DIR_SHIFT = 2,
    DONE = 1 << 4,      // belongs to an examined segment
    PASS_1 = 1 << 5,    // visited again for moments
    PASS_2 = 1 << 6,    // and for painting
    TOO_BIG = 1 << 7,   // belongs to a segment over the limit of size, only a part of it has been visited
    BORDER = 0xFF
};

/* inner vs. outer circle diameter */
#define DIAMETER_RATIO (33.0f / 70.0f)

static inline int min_int(int a, int b) { return a < b ? a : b; }
static inline int max_int(int a, int b) { return a > b ? a : b; }

void whycon_labels_clear(whycon_t *w)
{
    const int width = w->cfg.width;
    const int height = w->cfg.height;
    uint8_t *labels = w->labels;

    memset(labels, UNKNOWN, (size_t)width * (size_t)height);
    memset(labels, BORDER, (size_t)width);
    memset(labels + (size_t)(height - 1) * (size_t)width, BORDER, (size_t)width);
    for (int i = 0; i < height; i++)
    {
        labels[width * i] = BORDER;
        labels[width * i + width - 1] = BORDER;
    }
}

/* cleanup the buffer, only around the marker if nothing else was examined - see 3.6 of [1] */
static void labels_cleanup(whycon_t *w, const whycon_detector_t *d)
{
    if (!d->valid || !d->last_track_ok)
    {
        whycon_labels_clear(w);
        return;
    }

    const whycon_marker_t *m = &d->marker;
    const int x0 = max_int(m->minx - 2, 1);
    const int x1 = min_int(m->maxx + 2, w->cfg.width - 1);
    const int y0 = max_int(m->miny - 2, 1);
    const int y1 = min_int(m->maxy + 2, w->cfg.height - 1);
    for (int y = y0; y < y1; y++)
        memset(w->labels + y * w->cfg.width + x0, UNKNOWN, (size_t)(x1 - x0));
}

/* change threshold if circle not detected, see 3.2 of [1] */
static void change_threshold(whycon_detector_t *d)
{
    int div = 1;
    for (int n = d->num_failed; n > 1; n /= 2)
        div *= 2;

    const int step = 256 / div;
    d->threshold = step * (d->num_failed - div) + step / 2;
    if (step <= 16)
        d->num_failed = 0;
}

/* Flood fill without a queue or a stack: label of each pixel holds the direction it was entered from, so that
   the way back is known. ACCEPT is a condition for a neighbour at npos and sets its new label without the
   direction, VISIT is executed for each pixel at x, y, pos. The fill ends early if a neighbour which was not
   accepted meets the condition STOP, or by a break in VISIT. */
#define FLOOD_FILL(w, start, START_LABEL, ACCEPT, STOP, VISIT) \
    do { \
        const int offset_[4] = {1, -(w)->cfg.width, -1, (w)->cfg.width}; \
        static const int8_t dx_[4] = {1, 0, -1, 0}; \
        static const int8_t dy_[4] = {0, -1, 0, 1}; \
        uint8_t *const labels = (w)->labels; \
        int pos = (start), x = pos % (w)->cfg.width, y = pos / (w)->cfg.width, d_ = 0; \
        labels[pos] = (START_LABEL); \
        VISIT; \
        for (;;) { \
            if (d_ < 4) { \
                const int npos = pos + offset_[d_]; \
                uint8_t new_label = 0; \
                if (ACCEPT) { \
                    labels[npos] = (uint8_t)(new_label | (d_ << DIR_SHIFT)); \
                    pos = npos; x += dx_[d_]; y += dy_[d_]; d_ = 0; \
                    VISIT; \
                } else if (STOP) { \
                    break; \
                } else { \
                    d_++; \
                } \
            } else { \
                if (pos == (start)) break; \
                d_ = (labels[pos] >> DIR_SHIFT) & 3; \
                pos -= offset_[d_]; x -= dx_[d_]; y -= dy_[d_]; d_++; \
            } \
        } \
    } while (0)

static inline uint8_t classify(uint8_t *label, uint8_t value, int threshold)
{
    if (*label == UNKNOWN)
        *label = (value > threshold) ? WHITE : BLACK;
    return *label;
}

/* whether the pixel belongs to a segment of the color over the limit of size */
static inline bool is_too_big(uint8_t label, uint8_t color)
{
    return label >= TOO_BIG && (label & (COLOR_MASK | DONE)) == (color | DONE);
}

/* Local pattern search by flood fill - implements Algorithm 1 of [1]. The fill of a segment over the limit
   of size ends early. Its visited pixels are marked so that the rest is not taken for another segment. */
static bool examine_segment(whycon_t *w, const uint8_t *image, int start, int threshold, whycon_segment_t *seg)
{
    const uint8_t type = w->labels[start];
    const uint8_t done = (uint8_t)(type | DONE);
    const int limit = (w->cfg.max_diameter > 0) ? w->cfg.max_diameter : INT_MAX;
    int minx = w->cfg.width, maxx = -1, miny = w->cfg.height, maxy = -1;
    int size = 0;
    uint32_t sum = 0;
    bool too_big = false;

    w->num_segments++;
    FLOOD_FILL(w, start, done,
        (classify(&labels[npos], image[npos], threshold) == type && (new_label = done)),
        (is_too_big(labels[npos], type) && (too_big = true)),
        {
            size++;
            sum += image[pos];
            if (x < minx || x > maxx || y < miny || y > maxy) {
                minx = min_int(minx, x);
                maxx = max_int(maxx, x);
                miny = min_int(miny, y);
                maxy = max_int(maxy, y);
                if (maxx - minx >= limit || maxy - miny >= limit) {
                    too_big = true;
                    break;
                }
            }
        });

    if (too_big)
    {
        FLOOD_FILL(w, start, (uint8_t)(done | TOO_BIG),
            ((labels[npos] & (COLOR_MASK | DONE | TOO_BIG)) == done && (new_label = (uint8_t)(done | TOO_BIG))),
            false, (void)0);
        return false;
    }

    seg->start = start;
    seg->size = size;
    if (size <= w->cfg.min_size)
        return false;

    seg->minx = minx;
    seg->maxx = maxx;
    seg->miny = miny;
    seg->maxy = maxy;
    seg->x = (maxx + minx) / 2;
    seg->y = (maxy + miny) / 2;
    seg->mean = (int)(sum / (uint32_t)size);
    return true;
}

/* sums of pixel coordinates relative to the origin, 32 bits are not enough for large segments */
typedef struct {
    int ox, oy;
    int64_t x, y, xx, xy, yy;
} moments_t;

static void add_moments(whycon_t *w, int start, moments_t *m)
{
    const uint8_t done = (uint8_t)((w->labels[start] & COLOR_MASK) | DONE);
    FLOOD_FILL(w, start, (uint8_t)(done | PASS_1),
        ((labels[npos] & (COLOR_MASK | DONE | PASS_1)) == done && (new_label = (uint8_t)(done | PASS_1))),
        false,
        {
            const int rx = x - m->ox;
            const int ry = y - m->oy;
            m->x += rx;
            m->y += ry;
            m->xx += rx * rx;
            m->xy += rx * ry;
            m->yy += ry * ry;
        });
}

static void paint_segment(whycon_t *w, int start, uint8_t *overlay, uint8_t value)
{
    const uint8_t done = (uint8_t)((w->labels[start] & COLOR_MASK) | DONE);
    FLOOD_FILL(w, start, (uint8_t)(done | PASS_2),
        ((labels[npos] & (COLOR_MASK | DONE | PASS_2)) == done && (new_label = (uint8_t)(done | PASS_2))),
        false,
        overlay[pos] = value);
}

/* calculate the ellipse by means of eigenvalue decomposition, see 3.3 of [1] */
static void calc_ellipse(const moments_t *m, int size, whycon_ellipse_t *e)
{
    const float n = (float)size;
    const float sx = (float)m->x / n;
    const float sy = (float)m->y / n;
    const float fm0 = (float)m->xx / n - sx * sx;
    const float fm1 = (float)m->xy / n - sx * sy;
    const float fm2 = (float)m->yy / n - sy * sy;
    const float diff = fm0 - fm2;
    const float det = sqrtf(diff * diff + 4 * fm1 * fm1);
    const float f0 = ((fm0 + fm2) + det) / 2;
    const float f1 = ((fm0 + fm2) - det) / 2;

    e->x = (float)m->ox + sx;
    e->y = (float)m->oy + sy;
    e->m0 = sqrtf(fmaxf(f0, 0));
    e->m1 = sqrtf(fmaxf(f1, 0));
    if (fm1 != 0)
    {
        const float norm = sqrtf(fm1 * fm1 + (fm0 - f0) * (fm0 - f0));
        e->v0 = -fm1 / norm;
        e->v1 = (fm0 - f0) / norm;
    }
    else
    {
        e->v0 = (fm0 > fm2) ? 1 : 0;
        e->v1 = (fm0 > fm2) ? 0 : 1;
    }
}

static float normalize_angle(float a)
{
    while (a > WHYCON_PI) a -= 2 * WHYCON_PI;
    while (a < -WHYCON_PI) a += 2 * WHYCON_PI;
    return a;
}

/* Whether the pixel is inside of a marker already found in this frame. Then it must not be found again. */
static bool is_claimed(const whycon_t *w, int x, int y)
{
    for (int i = 0; i < w->cfg.num_markers; i++)
    {
        const whycon_detector_t *d = &w->detectors[i];
        if (d->claimed && x >= d->inner.minx && x <= d->inner.maxx && y >= d->inner.miny && y <= d->inner.maxy)
            return true;
    }
    return false;
}

/* examine the black segment at the position, returns true if it is a marker */
static bool examine_candidate(whycon_t *w, whycon_detector_t *d, const uint8_t *image, int start,
                              whycon_segment_t *outer, whycon_ellipse_t *outer_e, whycon_ellipse_t *inner_e)
{
    const whycon_config_t *cfg = &w->cfg;
    whycon_segment_t inner;

    if (!examine_segment(w, image, start, d->threshold, outer))
        return false;

    // the center has to be white
    const int pos = outer->y * cfg->width + outer->x;
    if (is_claimed(w, outer->x, outer->y))
        return false;
    if (w->labels[pos] == UNKNOWN)
        w->labels[pos] = (image[pos] >= d->threshold) ? WHITE : BLACK;
    if (w->labels[pos] != WHITE)
        return false;
    if (!examine_segment(w, image, pos, d->threshold, &inner))
        return false;

    // ratio of black and white areas
    const float areas_ratio = (1 - DIAMETER_RATIO * DIAMETER_RATIO) / (DIAMETER_RATIO * DIAMETER_RATIO);
    const float ratio = (float)outer->size / areas_ratio / (float)inner.size;
    const float ratio_tolerance = 1 + cfg->area_ratio_tolerance / 100;
    if (!(ratio - ratio_tolerance < 1 && ratio + ratio_tolerance > 1))
        return false;

    // concentricity
    const float dist_abs = (float)(int)cfg->center_distance_tolerance_abs;
    const float dist_ratio = cfg->center_distance_tolerance_ratio / 100;
    if ((float)max_int(inner.x - outer->x, outer->x - inner.x) > dist_abs + dist_ratio * (float)(outer->maxx - outer->minx)
        || (float)max_int(inner.y - outer->y, outer->y - inner.y) > dist_abs + dist_ratio * (float)(outer->maxy - outer->miny))
        return false;

    // inner ellipse and outer ellipse including the inner one, coordinates relative to
    // the center keep the precision independent of the position in the image
    moments_t m = {.ox = outer->x, .oy = outer->y};
    add_moments(w, inner.start, &m);
    calc_ellipse(&m, inner.size, inner_e);
    add_moments(w, outer->start, &m);
    calc_ellipse(&m, outer->size + inner.size, outer_e);

    // circularity
    const float circularity = WHYCON_PI * 4 * outer_e->m0 * outer_e->m1 / (float)(outer->size + inner.size);
    if (!(fabsf(circularity - 1) < cfg->final_circularity_tolerance / 100))
        return false;

    d->threshold = (outer->mean + inner.mean) / 2;
    d->inner = inner;
    outer->size += inner.size;
    return true;
}

/* Choose one of the solutions according to the variance of edges of the code and decode ID. Returns index of the solution, -1 on failure. */
static int identify(whycon_t *w, const uint8_t *image, uint8_t *overlay, const whycon_ellipse_t *e,
                    const whycon_solutions_t *solutions, whycon_marker_t *marker)
{
    const int width = w->cfg.width;
    const int height = w->cfg.height;
    const int samples = w->cfg.id_samples;
    const int bits = w->cfg.id_bits;
    const int segment_width = samples / bits / 2;
    const float m0 = DIAMETER_RATIO * e->m0;
    const float m1 = DIAMETER_RATIO * e->m1;
    uint8_t code[2][2 * WHYCON_MAX_ID_BITS];
    float variance[2];
    int max_idx[2];

    for (int i = 0; i < 2; i++)
    {
        float *px = w->sample_x[i];
        float *py = w->sample_y[i];

        // calculate positions of samples
        for (int a = 0; a < samples; a++)
        {
            const float c = m0 * w->sample_cos[a];
            const float s = m1 * w->sample_sin[a];
            px[a] = solutions->u[i] + (c * e->v0 + s * e->v1) * 2;
            py[a] = solutions->v[i] + (c * e->v1 - s * e->v0) * 2;

            // bilinear interpolation reads the next column and row as well, negated to reject NaN too
            if (!(px[a] >= 0 && px[a] < (float)(width - 1) && py[a] >= 0 && py[a] < (float)(height - 1)))
                return -1;
        }

        // retrieve the image brightness by bilinear interpolation
        float avg = 0;
        for (int a = 0; a < samples; a++)
        {
            const int x = (int)px[a];
            const int y = (int)py[a];
            const float gx = px[a] - (float)x;
            const float gy = py[a] - (float)y;
            const uint8_t *p = image + y * width + x;
            w->signal[a] = ((float)p[0] * (1 - gx) + (float)p[1] * gx) * (1 - gy)
                         + ((float)p[width] * (1 - gx) + (float)p[width + 1] * gx) * gy;
            avg += w->signal[a];
        }
        avg /= (float)samples;

        // binarize the signal
        for (int a = 0; a < samples; a++)
            w->binary[a] = (w->signal[a] > avg) ? 1 : 0;

        // find mean phase of the edges
        float sx = 0, sy = 0;
        float num_edges = 0;
        for (int a = 0; a < samples; a++)
        {
            if (w->binary[a] != w->binary[(a + samples - 1) % samples])
            {
                const float phase = 2 * WHYCON_PI * (float)(a % segment_width) / (float)segment_width;
                sx += cosf(phase);
                sy += sinf(phase);
                num_edges++;
            }
        }
        // the phase is often an exact integer, the small bias keeps rounding errors from changing the result
        max_idx[i] = (int)(atan2f(sy, sx) / 2 / WHYCON_PI * (float)segment_width + (float)(segment_width / 2) + 1e-3f);

        // and its variance, the edge at index 0 is not included
        const float mean_x = sx / num_edges;
        const float mean_y = sy / num_edges;
        float sum = 0;
        for (int a = 1; a < samples; a++)
        {
            if (w->binary[a] != w->binary[a - 1])
            {
                const float phase = 2 * WHYCON_PI * (float)(a % segment_width) / (float)segment_width;
                const float ex = cosf(phase) - mean_x;
                const float ey = sinf(phase) - mean_y;
                sum += ex * ex + ey * ey;
            }
        }
        variance[i] = sum / num_edges;

        // determine raw code
        for (int a = 0; a < bits * 2; a++)
            code[i][a] = w->binary[(max_idx[i] + a * segment_width) % samples];
    }

    const int idx = (variance[0] < variance[1]) ? 0 : 1;

    marker->id = 1 + whycon_necklace_decode(w->necklace, bits, samples, code[idx], max_idx[idx], e->v0, e->v1, &marker->angle);

    if (overlay != NULL)
    {
        for (int a = 0; a < samples; a++)
        {
            const int pos = (int)w->sample_x[idx][a] + (int)w->sample_y[idx][a] * width;
            overlay[pos] = (uint8_t)(255 * a / samples);
        }
    }

    return idx;
}

/* choose one of the solutions according to the distance from the inner center */
static int choose_plain(const whycon_ellipse_t *outer, const whycon_ellipse_t *inner,
                        const whycon_solutions_t *s, whycon_marker_t *marker)
{
    const float dx0 = inner->x - s->u[0], dy0 = inner->y - s->v[0];
    const float dx1 = inner->x - s->u[1], dy1 = inner->y - s->v[1];

    const float orient = atan2f(outer->y - inner->y, outer->x - inner->x);
    float angle = atan2f(outer->v1, outer->v0);
    if (fabsf(normalize_angle(angle - orient)) > WHYCON_PI / 2)
        angle = normalize_angle(angle + WHYCON_PI);

    marker->id = -1;
    marker->angle = angle;
    return (dx0 * dx0 + dy0 * dy0 < dx1 * dx1 + dy1 * dy1) ? 0 : 1;
}

void whycon_find_marker(whycon_t *w, whycon_detector_t *d, const uint8_t *image, uint8_t *overlay, bool draw_segments)
{
    const int width = w->cfg.width;
    const int len = width * w->cfg.height;
    const bool tracking = d->valid;
    const int start = tracking ? (int)d->marker.v * width + (int)d->marker.u : 0;
    whycon_segment_t outer;
    whycon_ellipse_t outer_e, inner_e;
    bool found = false;

    w->num_segments = 0;

    int pos = start;
    do
    {
        if (w->labels[pos] == UNKNOWN && image[pos] < d->threshold)
            w->labels[pos] = BLACK;
        if (w->labels[pos] == BLACK
            && (is_too_big(w->labels[pos - 1], BLACK) || is_too_big(w->labels[pos - width], BLACK)))
        {
            // the rest of a segment over the limit of size, there is no need to fill it
            w->labels[pos] = BLACK | DONE | TOO_BIG;
        }
        else if (w->labels[pos] == BLACK)
        {
            found = examine_candidate(w, d, image, pos, &outer, &outer_e, &inner_e);
            if (found || tracking)
                break;
        }
        if (++pos >= len)
            pos = 0;
    } while (pos != start);

    d->valid = false;
    if (found)
    {
        d->last_track_ok = (w->num_segments == 2);
        d->num_failed = 0;

        whycon_marker_t *marker = &d->marker;
        marker->u = outer_e.x;
        marker->v = outer_e.y;
        marker->size = outer.size;
        marker->minx = outer.minx;
        marker->maxx = outer.maxx;
        marker->miny = outer.miny;
        marker->maxy = outer.maxy;

        // resolve ambiguity, decode ID and calculate the pose
        whycon_solutions_t solutions;
        whycon_calc_solutions(&w->cfg, &outer_e, &solutions);
        const int idx = w->cfg.identify ? identify(w, image, overlay, &outer_e, &solutions, marker)
                                        : choose_plain(&outer_e, &inner_e, &solutions, marker);
        if (idx >= 0)
        {
            marker->x = solutions.t[idx][0];
            marker->y = solutions.t[idx][1];
            marker->z = solutions.t[idx][2];
            whycon_calc_orientation(solutions.n[idx], marker);
            d->valid = d->claimed = true;
        }
    }
    else
    {
        d->num_failed++;
        change_threshold(d);
    }

    if (d->valid && overlay != NULL)
    {
        paint_segment(w, d->inner.start, overlay, 0);
        if (draw_segments)
            paint_segment(w, outer.start, overlay, 255);
    }

    labels_cleanup(w, d);
}
