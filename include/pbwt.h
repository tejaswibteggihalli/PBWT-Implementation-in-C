#ifndef PBWT_H
#define PBWT_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include "panel.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Represents a maximal exact match interval between two haplotypes.
 *
 * Interval convention:
 * - row_a < row_b: Original 0-based row identifiers.
 * - [start, end): Zero-based half-open column index interval.
 * - Match length: (end - start).
 * - Maximality:
 *     - Cannot extend left: either start == 0 or allele(row_a, start-1) != allele(row_b, start-1).
 *     - Cannot extend right: either end == num_columns or allele(row_a, end) != allele(row_b, end).
 */
typedef struct PbwtMatch {
    size_t row_a; /**< Original row ID of first haplotype (guaranteed row_a < row_b) */
    size_t row_b; /**< Original row ID of second haplotype */
    size_t start; /**< Inclusive start column index (0-based) */
    size_t end;   /**< Exclusive end column index (0-based), length = end - start */
} PbwtMatch;

/**
 * @brief Match sink callback invoked for each qualifying maximal exact match.
 *
 * Lifetime and ownership:
 * - The pointer `match` and its referenced data are valid ONLY for the duration
 *   of the callback execution. Sinks needing persistence must copy the record.
 * - `user_data` is the unmodified context pointer supplied by the caller.
 *
 * Return value:
 * - 0 to continue searching.
 * - Non-zero to request early termination of the PBWT scan.
 */
typedef int (*PbwtMatchSink)(const PbwtMatch *match, void *user_data);

/**
 * @brief Return status codes for PBWT functions.
 */
typedef enum PbwtStatus {
    PBWT_SUCCESS = 0,           /**< PBWT sweep and query completed successfully */
    PBWT_ERR_INVALID_ARG = -1,  /**< Invalid argument (NULL panel/alleles/sink, L == 0, etc.) */
    PBWT_ERR_OUT_OF_MEMORY = -2,/**< Memory allocation failed for working buffers */
    PBWT_EARLY_STOP = 1         /**< Sink callback requested early termination */
} PbwtStatus;

/**
 * @brief Discover all maximal exact matches of length >= min_len in the panel.
 *
 * Executes the Positional Burrows-Wheeler Transform (PBWT) and query algorithms
 * based on Richard Durbin (Bioinformatics, 2014).
 *
 * Complexity:
 * - Transform sweep: O(M * N) time and O(M) working memory.
 * - Match reporting: O(M + log M) per emitted match using Range-Maximum Segment Tree.
 *
 * Memory ownership:
 * - Input panel is owned by the caller (read-only).
 * - All scratch and buffer memory is allocated and freed internally by this function.
 *
 * @param panel Pointer to the input binary HaplotypePanel (caller retains ownership).
 * @param min_len Minimum required match length L (must be >= 1).
 * @param sink Non-NULL callback function invoked for every emitted match.
 * @param user_data Caller context pointer forwarded to the sink callback.
 * @return PbwtStatus status code indicating result or failure reason.
 */
PbwtStatus pbwt_find_matches(const HaplotypePanel *panel,
                             size_t min_len,
                             PbwtMatchSink sink,
                             void *user_data);

#ifdef __cplusplus
}
#endif

#endif /* PBWT_H */
