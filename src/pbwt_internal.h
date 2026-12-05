#ifndef PBWT_INTERNAL_H
#define PBWT_INTERNAL_H

#include "pbwt.h"

typedef struct {
    size_t *order;
    size_t *divergence;
} PbwtColumn;

/* Convert the order and divergence before site to their values after site. */
PbwtStatus pbwt_step(const uint8_t *alleles, size_t rows, size_t site, PbwtColumn current,
                     PbwtColumn next);

#endif
