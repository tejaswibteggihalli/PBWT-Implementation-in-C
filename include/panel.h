#ifndef PANEL_H
#define PANEL_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Minimal HaplotypePanel representation for Developer 1 PBWT matching.
 *
 * Designed to cleanly align with Developer 2's panel loader upon integration.
 * The panel represents M aligned binary sequences (rows) across N markers (columns).
 *
 * Memory layout:
 * - Data is stored in contiguous column-major order.
 * - For row r (0 <= r < num_rows) and column c (0 <= c < num_columns), the allele
 *   bit is located at offset: (c * num_rows + r).
 * - Each marker column c forms a contiguous slice of length num_rows in memory.
 * - Memory ownership: The caller owns and manages the alleles buffer.
 */
typedef struct HaplotypePanel {
    size_t num_rows;        /**< M: Number of haplotypes / chromosome copies */
    size_t num_columns;     /**< N: Number of marker sites / columns */
    const uint8_t *alleles; /**< Column-major binary allele buffer (0 or 1) */
} HaplotypePanel;

/* Load into an empty panel from path. The caller frees the allele buffer on success. */
PbwtStatus panel_load(HaplotypePanel *panel, const char *path);

/* Read the panel at path, or exit on error. The caller frees panel->alleles. */
void panel_read(HaplotypePanel *panel, const char *path);

#ifdef __cplusplus
}
#endif

#endif /* PANEL_H */
