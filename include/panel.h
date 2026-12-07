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

/**
 * @brief Fetch the binary allele at a specific row and column.
 *
 * @param panel Pointer to the HaplotypePanel.
 * @param row Zero-based row index (0 <= row < num_rows).
 * @param col Zero-based column index (0 <= col < num_columns).
 * @return uint8_t Binary allele (0 or 1).
 */
static inline uint8_t panel_get_allele(const HaplotypePanel *panel, size_t row, size_t col) {
    return panel->alleles[col * panel->num_rows + row];
}

/**
 * @brief Validate that the panel has valid dimensions and contains strictly binary alleles.
 *
 * @param panel Pointer to the panel to validate.
 * @return true if valid, false if NULL, zero dimensions, or non-binary entries found.
 */
static inline bool panel_is_valid(const HaplotypePanel *panel) {
    if (!panel || !panel->alleles || panel->num_rows == 0 || panel->num_columns == 0) {
        return false;
    }
    size_t total = panel->num_rows * panel->num_columns;
    for (size_t i = 0; i < total; ++i) {
        if (panel->alleles[i] > 1) {
            return false;
        }
    }
    return true;
}

#ifdef __cplusplus
}
#endif

#endif /* PANEL_H */
