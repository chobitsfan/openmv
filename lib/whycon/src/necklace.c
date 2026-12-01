#include <math.h>

#include "whycon/whycon_internal.h"

static int hamming(int a, int b)
{
    int ham = 0;
    for (int diff = a ^ b; diff > 0; diff >>= 1)
        ham += diff & 1;
    return ham;
}

/* code lower than len, which is the first one with its ID and has the minimal Hamming distance to the code a */
static int find_nearest(const whycon_necklace_t *table, int a, int len)
{
    int min_dist = 10000;
    int nearest = 10000;
    for (int i = 1; i < len; i++)
    {
        if (table[i].rotation == 0)
        {
            const int dist = hamming(a, i);
            if (dist < min_dist)
            {
                min_dist = dist;
                nearest = i;
            }
        }
    }
    return nearest;
}

void whycon_necklace_init(whycon_necklace_t *table, int bits, int min_hamming)
{
    int current_id = 0;

    // for every possible code
    for (int id = 0; id < (1 << bits); id++)
    {
        // check if there is a lower number that could be created by bit shifting it
        int code = id;
        int rotations = 0;
        int cached[WHYCON_MAX_ID_BITS];
        bool symmetrical = false;
        int min_ham = 1000;
        do
        {
            const int nearest = find_nearest(table, code, id);
            const int ham = hamming(code, nearest);
            if (ham < min_ham)
            {
                min_ham = ham;
                if (min_ham == 0)
                {
                    table[id].id = table[nearest].id;
                    table[id].rotation = (int16_t)(table[nearest].rotation + rotations);
                }
            }

            const int bit = code & 1;
            code = (code >> 1) | (bit << (bits - 1));

            if (bit || id == 0)
            {
                for (int i = 0; i < rotations && !symmetrical; i++)
                    symmetrical = (cached[i] == code);
            }
            cached[rotations] = code;
        } while (rotations++ < bits - 1 && !symmetrical);

        if (min_ham >= min_hamming && !symmetrical)
        {
            table[id].id = (int16_t)current_id++;
            table[id].rotation = 0;
        }
        else if (min_ham > 0 || symmetrical)
        {
            table[id].id = -1;
            table[id].rotation = -1;
        }
    }
}

int whycon_necklace_decode(const whycon_necklace_t *table, int bits, int samples, const uint8_t *code,
                           int max_index, float v0, float v1, float *angle)
{
    // determine the control edges' positions
    int edge_index = 0;
    for (int a = 0; a < bits * 2; a++)
    {
        const int p = (a + 1) % (bits * 2);
        if (code[a] == 0 && code[p] == 0)
            edge_index = a;
    }
    edge_index = 1 - (edge_index % 2);

    int sequence = 0;
    for (int a = 0; a < bits; a++)
        sequence = sequence * 2 + code[edge_index + 2 * a];

    whycon_necklace_t result = {-1, -1};
    if (sequence > 0)
        result = table[sequence];

    float segment_angle = 2.0f * WHYCON_PI * (-(float)max_index / (float)samples
                                              - (float)edge_index / (float)bits / 2.0f
                                              + (float)result.rotation / (float)bits) + atan2f(v1, v0);

    // compensation of the addition of half of the segment width to max_index
    segment_angle += 2.0f * WHYCON_PI * ((float)(samples / bits) / 2.0f) / 2.0f / (float)samples;

    while (segment_angle > WHYCON_PI) segment_angle -= 2.0f * WHYCON_PI;
    while (segment_angle < -WHYCON_PI) segment_angle += 2.0f * WHYCON_PI;

    *angle = segment_angle;
    return result.id;
}
