/*
 * WhyCon/WhyCode circular marker detector Python module.
 */
#if MICROPY_PY_WHYCON
#include "py/runtime.h"
#include "py/obj.h"
#include "py/objtuple.h"

#include "umalloc.h"
#include "py_helper.h"
#include "whycon/whycon.h"

typedef struct {
    mp_obj_base_t base;
    int width;
    int height;
    whycon_t *whycon;       // GC heap, start of the block
} py_whycon_obj_t;

static const qstr py_whycon_fields[] = {
    MP_QSTR_id, MP_QSTR_u, MP_QSTR_v, MP_QSTR_size, MP_QSTR_rect,
    MP_QSTR_x, MP_QSTR_y, MP_QSTR_z,
    MP_QSTR_qx, MP_QSTR_qy, MP_QSTR_qz, MP_QSTR_qw,
    MP_QSTR_roll, MP_QSTR_pitch, MP_QSTR_yaw, MP_QSTR_angle,
};

// whycon.Detector(width, height, fx, fy, cx, cy, *, dist=(k1, k2, p1, p2, k3), diameter=0.122, ...)
// diameter is the size of the marker in meters, max_diameter the limit of its size in the image in
// pixels, 0 is no limit. The limit makes the search of an image without markers faster.
static mp_obj_t py_whycon_make_new(const mp_obj_type_t *type, size_t n_args, size_t n_kw, const mp_obj_t *all_args) {
    enum {
        ARG_width, ARG_height, ARG_fx, ARG_fy, ARG_cx, ARG_cy,
        ARG_dist, ARG_diameter, ARG_num_markers, ARG_min_size, ARG_max_diameter,
        ARG_identify, ARG_id_bits, ARG_id_samples, ARG_hamming_dist,
        ARG_circularity_tolerance, ARG_area_ratio_tolerance,
        ARG_center_tolerance_ratio, ARG_center_tolerance_abs,
    };
    static const mp_arg_t allowed_args[] = {
        { MP_QSTR_width,                  MP_ARG_INT | MP_ARG_REQUIRED, {.u_int = 0} },
        { MP_QSTR_height,                 MP_ARG_INT | MP_ARG_REQUIRED, {.u_int = 0} },
        { MP_QSTR_fx,                     MP_ARG_OBJ | MP_ARG_REQUIRED, {.u_rom_obj = MP_ROM_NONE} },
        { MP_QSTR_fy,                     MP_ARG_OBJ | MP_ARG_REQUIRED, {.u_rom_obj = MP_ROM_NONE} },
        { MP_QSTR_cx,                     MP_ARG_OBJ | MP_ARG_REQUIRED, {.u_rom_obj = MP_ROM_NONE} },
        { MP_QSTR_cy,                     MP_ARG_OBJ | MP_ARG_REQUIRED, {.u_rom_obj = MP_ROM_NONE} },
        { MP_QSTR_dist,                   MP_ARG_OBJ | MP_ARG_KW_ONLY,  {.u_rom_obj = MP_ROM_NONE} },
        { MP_QSTR_diameter,               MP_ARG_OBJ | MP_ARG_KW_ONLY,  {.u_rom_obj = MP_ROM_NONE} },
        { MP_QSTR_num_markers,            MP_ARG_INT | MP_ARG_KW_ONLY,  {.u_int = 1} },
        { MP_QSTR_min_size,               MP_ARG_INT | MP_ARG_KW_ONLY,  {.u_int = 30} },
        { MP_QSTR_max_diameter,           MP_ARG_INT | MP_ARG_KW_ONLY,  {.u_int = 0} },
        { MP_QSTR_identify,               MP_ARG_BOOL | MP_ARG_KW_ONLY, {.u_bool = true} },
        { MP_QSTR_id_bits,                MP_ARG_INT | MP_ARG_KW_ONLY,  {.u_int = 4} },
        { MP_QSTR_id_samples,             MP_ARG_INT | MP_ARG_KW_ONLY,  {.u_int = 360} },
        { MP_QSTR_hamming_dist,           MP_ARG_INT | MP_ARG_KW_ONLY,  {.u_int = 1} },
        { MP_QSTR_circularity_tolerance,  MP_ARG_OBJ | MP_ARG_KW_ONLY,  {.u_rom_obj = MP_ROM_NONE} },
        { MP_QSTR_area_ratio_tolerance,   MP_ARG_OBJ | MP_ARG_KW_ONLY,  {.u_rom_obj = MP_ROM_NONE} },
        { MP_QSTR_center_tolerance_ratio, MP_ARG_OBJ | MP_ARG_KW_ONLY,  {.u_rom_obj = MP_ROM_NONE} },
        { MP_QSTR_center_tolerance_abs,   MP_ARG_OBJ | MP_ARG_KW_ONLY,  {.u_rom_obj = MP_ROM_NONE} },
    };

    mp_arg_val_t args[MP_ARRAY_SIZE(allowed_args)];
    mp_arg_parse_all_kw_array(n_args, n_kw, all_args, MP_ARRAY_SIZE(allowed_args), allowed_args, args);

    whycon_config_t cfg;
    whycon_config_default(&cfg, args[ARG_width].u_int, args[ARG_height].u_int);
    cfg.fx = mp_obj_get_float_to_f(args[ARG_fx].u_obj);
    cfg.fy = mp_obj_get_float_to_f(args[ARG_fy].u_obj);
    cfg.cx = mp_obj_get_float_to_f(args[ARG_cx].u_obj);
    cfg.cy = mp_obj_get_float_to_f(args[ARG_cy].u_obj);
    py_helper_arg_to_float_array(args[ARG_dist].u_obj, cfg.dist, MP_ARRAY_SIZE(cfg.dist));
    cfg.circle_diameter = py_helper_arg_to_float(args[ARG_diameter].u_obj, cfg.circle_diameter);
    cfg.num_markers = args[ARG_num_markers].u_int;
    cfg.min_size = args[ARG_min_size].u_int;
    cfg.max_diameter = args[ARG_max_diameter].u_int;
    cfg.identify = args[ARG_identify].u_bool;
    cfg.id_bits = args[ARG_id_bits].u_int;
    cfg.id_samples = args[ARG_id_samples].u_int;
    cfg.hamming_dist = args[ARG_hamming_dist].u_int;
    cfg.final_circularity_tolerance = py_helper_arg_to_float(args[ARG_circularity_tolerance].u_obj,
                                                             cfg.final_circularity_tolerance);
    cfg.area_ratio_tolerance = py_helper_arg_to_float(args[ARG_area_ratio_tolerance].u_obj,
                                                      cfg.area_ratio_tolerance);
    cfg.center_distance_tolerance_ratio = py_helper_arg_to_float(args[ARG_center_tolerance_ratio].u_obj,
                                                                 cfg.center_distance_tolerance_ratio);
    cfg.center_distance_tolerance_abs = py_helper_arg_to_float(args[ARG_center_tolerance_abs].u_obj,
                                                               cfg.center_distance_tolerance_abs);

    if (!whycon_config_valid(&cfg)) {
        mp_raise_ValueError(MP_ERROR_TEXT("Invalid detector arguments"));
    }

    py_whycon_obj_t *self = mp_obj_malloc(py_whycon_obj_t, type);
    self->width = cfg.width;
    self->height = cfg.height;
    self->whycon = whycon_init(m_malloc(whycon_state_size(&cfg)), &cfg);
    return MP_OBJ_FROM_PTR(self);
}

// Detector.find(image), returns a list of markers found in the next frame. The image isn't modified.
static mp_obj_t py_whycon_find(mp_obj_t self_in, mp_obj_t image_in) {
    py_whycon_obj_t *self = MP_OBJ_TO_PTR(self_in);
    image_t *image = py_helper_arg_to_image(image_in, ARG_IMAGE_UNCOMPRESSED | ARG_IMAGE_GRAYSCALE);

    if (image->w != self->width || image->h != self->height) {
        mp_raise_ValueError(MP_ERROR_TEXT("Image and detector sizes are different"));
    }

    // Needed only during the call. Nothing may raise an exception until it is released.
    // It is accessed randomly, so prefer DTCM, the default pool is used if it doesn't fit.
    void *work = uma_malloc(whycon_work_size(self->width, self->height), UMA_DTCM | UMA_CACHE | UMA_MAYBE);
    if (!work) {
        mp_raise_msg(&mp_type_MemoryError, MP_ERROR_TEXT("Not enough memory for the detector"));
    }

    whycon_set_work(self->whycon, work);
    int count = whycon_process(self->whycon, image->data, NULL, false);
    uma_free(work);

    mp_obj_list_t *list = MP_OBJ_TO_PTR(mp_obj_new_list(count, NULL));
    for (int i = 0; i < count; i++) {
        list->items[i] = mp_const_none;
    }

    for (int i = 0; i < count; i++) {
        const whycon_marker_t *m = whycon_get_marker(self->whycon, i);
        mp_obj_t rect = mp_obj_new_tuple(4, (mp_obj_t []) {
            mp_obj_new_int(m->minx),
            mp_obj_new_int(m->miny),
            mp_obj_new_int(m->maxx - m->minx + 1),
            mp_obj_new_int(m->maxy - m->miny + 1),
        });
        mp_obj_t items[] = {
            mp_obj_new_int(m->id),
            mp_obj_new_float_from_f(m->u),
            mp_obj_new_float_from_f(m->v),
            mp_obj_new_int(m->size),
            rect,
            mp_obj_new_float_from_f(m->x),
            mp_obj_new_float_from_f(m->y),
            mp_obj_new_float_from_f(m->z),
            mp_obj_new_float_from_f(m->qx),
            mp_obj_new_float_from_f(m->qy),
            mp_obj_new_float_from_f(m->qz),
            mp_obj_new_float_from_f(m->qw),
            mp_obj_new_float_from_f(m->roll),
            mp_obj_new_float_from_f(m->pitch),
            mp_obj_new_float_from_f(m->yaw),
            mp_obj_new_float_from_f(m->angle),
        };
        list->items[i] = mp_obj_new_attrtuple(py_whycon_fields, MP_ARRAY_SIZE(py_whycon_fields), items);
    }
    return MP_OBJ_FROM_PTR(list);
}
static MP_DEFINE_CONST_FUN_OBJ_2(py_whycon_find_obj, py_whycon_find);

static const mp_rom_map_elem_t py_whycon_locals_dict_table[] = {
    { MP_ROM_QSTR(MP_QSTR_find), MP_ROM_PTR(&py_whycon_find_obj) },
};
static MP_DEFINE_CONST_DICT(py_whycon_locals_dict, py_whycon_locals_dict_table);

static MP_DEFINE_CONST_OBJ_TYPE(
    py_whycon_type,
    MP_QSTR_Detector,
    MP_TYPE_FLAG_NONE,
    make_new, py_whycon_make_new,
    locals_dict, &py_whycon_locals_dict
    );

static const mp_rom_map_elem_t whycon_globals_table[] = {
    { MP_ROM_QSTR(MP_QSTR___name__), MP_ROM_QSTR(MP_QSTR_whycon) },
    { MP_ROM_QSTR(MP_QSTR_Detector), MP_ROM_PTR(&py_whycon_type) },
};
static MP_DEFINE_CONST_DICT(whycon_globals, whycon_globals_table);

const mp_obj_module_t whycon_user_cmodule = {
    .base = { &mp_type_module },
    .globals = (mp_obj_dict_t *) &whycon_globals,
};

MP_REGISTER_MODULE(MP_QSTR_whycon, whycon_user_cmodule);
#endif // MICROPY_PY_WHYCON
