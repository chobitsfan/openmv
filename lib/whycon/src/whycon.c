#include <math.h>
#include <string.h>

#include "whycon/whycon_internal.h"

void whycon_config_default(whycon_config_t *cfg, int width, int height)
{
    memset(cfg, 0, sizeof(*cfg));
    cfg->width = width;
    cfg->height = height;
    cfg->circle_diameter = 0.122f;
    cfg->num_markers = 5;
    cfg->min_size = 30;
    cfg->final_circularity_tolerance = 2.0f;
    cfg->area_ratio_tolerance = 40.0f;
    cfg->center_distance_tolerance_ratio = 10.0f;
    cfg->center_distance_tolerance_abs = 5.0f;
    cfg->identify = true;
    cfg->id_bits = 4;
    cfg->id_samples = 360;
    cfg->hamming_dist = 1;
}

bool whycon_config_valid(const whycon_config_t *cfg)
{
    return cfg->width >= 1 && cfg->width <= WHYCON_MAX_IMAGE_DIM
        && cfg->height >= 1 && cfg->height <= WHYCON_MAX_IMAGE_DIM
        && cfg->fx > 0 && cfg->fy > 0
        && cfg->circle_diameter > 0
        && cfg->num_markers >= 1 && cfg->num_markers <= WHYCON_MAX_MARKERS
        && cfg->id_bits >= WHYCON_MIN_ID_BITS && cfg->id_bits <= WHYCON_MAX_ID_BITS
        && cfg->id_samples >= 2 * cfg->id_bits && cfg->id_samples <= WHYCON_MAX_ID_SAMPLES;
}

size_t whycon_state_size(const whycon_config_t *cfg)
{
    if (!whycon_config_valid(cfg))
        return 0;

    const size_t n = (size_t)cfg->id_samples;
    return sizeof(whycon_t)
        + (size_t)cfg->num_markers * (sizeof(whycon_detector_t) + sizeof(int32_t))
        + ((size_t)1 << cfg->id_bits) * sizeof(whycon_necklace_t)
        + 7 * n * sizeof(float) + n;
}

size_t whycon_work_size(int width, int height)
{
    return (size_t)width * (size_t)height * (sizeof(int32_t) + sizeof(uint8_t));
}

whycon_t *whycon_init(void *state, const whycon_config_t *cfg)
{
    if (state == NULL || !whycon_config_valid(cfg))
        return NULL;

    memset(state, 0, whycon_state_size(cfg));

    // all the parts consist of 4-byte items or smaller, the first one is the only one with pointers
    const size_t n = (size_t)cfg->id_samples;
    whycon_t *w = (whycon_t *)state;
    w->cfg = *cfg;
    w->detectors = (whycon_detector_t *)(w + 1);
    w->found = (int32_t *)(w->detectors + cfg->num_markers);
    w->necklace = (whycon_necklace_t *)(w->found + cfg->num_markers);
    w->sample_cos = (float *)(w->necklace + ((size_t)1 << cfg->id_bits));
    w->sample_sin = w->sample_cos + n;
    w->sample_x[0] = w->sample_sin + n;
    w->sample_x[1] = w->sample_x[0] + n;
    w->sample_y[0] = w->sample_x[1] + n;
    w->sample_y[1] = w->sample_y[0] + n;
    w->signal = w->sample_y[1] + n;
    w->binary = (uint8_t *)(w->signal + n);

    for (int i = 0; i < cfg->num_markers; i++)
        w->detectors[i].threshold = 128;

    whycon_necklace_init(w->necklace, cfg->id_bits, cfg->hamming_dist);

    for (int a = 0; a < cfg->id_samples; a++)
    {
        const float angle = 2.0f * WHYCON_PI * (float)a / (float)cfg->id_samples;
        w->sample_cos[a] = cosf(angle);
        w->sample_sin[a] = sinf(angle);
    }

    return w;
}

void whycon_set_work(whycon_t *w, void *work)
{
    w->queue = (int32_t *)work;
    w->labels = (uint8_t *)(w->queue + (size_t)w->cfg.width * (size_t)w->cfg.height);
    whycon_labels_clear(w);
}

int whycon_process(whycon_t *w, const uint8_t *image, uint8_t *overlay, bool draw_segments)
{
    const int num_markers = w->cfg.num_markers;

    for (int i = 0; i < num_markers; i++)
        w->detectors[i].claimed = false;

    // track the markers found in the last frame
    for (int i = 0; i < num_markers; i++)
    {
        if (w->detectors[i].valid)
            whycon_find_marker(w, &w->detectors[i], image, overlay, draw_segments);
    }

    // search for untracked markers
    for (int i = 0; i < num_markers; i++)
    {
        if (!w->detectors[i].valid)
            whycon_find_marker(w, &w->detectors[i], image, overlay, draw_segments);

        // does not make sense to search for more markers if the last one was not found
        if (!w->detectors[i].valid)
            break;
    }

    w->num_found = 0;
    for (int i = 0; i < num_markers; i++)
    {
        if (w->detectors[i].valid)
            w->found[w->num_found++] = i;
    }

    return w->num_found;
}

const whycon_marker_t *whycon_get_marker(const whycon_t *w, int i)
{
    if (i < 0 || i >= w->num_found)
        return NULL;
    return &w->detectors[w->found[i]].marker;
}
