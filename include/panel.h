#ifndef PBWT_PANEL_H
#define PBWT_PANEL_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

typedef enum {
    PBWT_OK = 0,
    PBWT_INVALID_INPUT,
    PBWT_IO_ERROR,
    PBWT_OUT_OF_MEMORY,
    PBWT_STOPPED
} PbwtStatus;

typedef struct {
    size_t row_count;
    size_t site_count;
    /* Binary alleles in column-major order: alleles[site * row_count + row]. */
    uint8_t *alleles;
} HaplotypePanel;

/* Read a normalized panel from a caller-owned stream into a zero-initialized panel. */
PbwtStatus panel_read(FILE *input, HaplotypePanel *out);

/* Free the allele buffer allocated by panel_read and reset the panel. */
void panel_free(HaplotypePanel *panel);

#endif
