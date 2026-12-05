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

/* Load into an empty panel from path. The caller frees the allele buffer on success. */
PbwtStatus panel_load(HaplotypePanel *panel, const char *path);

/* Read the panel at path, or exit on error. The caller frees panel->alleles. */
void panel_read(HaplotypePanel *panel, const char *path);

#endif
