# WhyCon/WhyCode marker detector Makefile

ifeq ($(MICROPY_PY_WHYCON), 1)
WHYCON_DIR = lib/whycon/src

WHYCON_SRC_C += \
    circle_detect.c \
    necklace.c \
    transformation.c \
    whycon.c \

CFLAGS += -I$(TOP_DIR)/lib/whycon/include

OMV_FIRM_OBJ += $(addprefix $(BUILD)/$(WHYCON_DIR)/, $(WHYCON_SRC_C:.c=.o))
endif
