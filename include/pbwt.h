#ifndef PBWT_H
#define PBWT_H

#include "panel.h"

#include <stdbool.h>

typedef struct {
    size_t row_a;
    size_t row_b;
    size_t start;
    size_t end;
} PbwtMatch;

/* The match is valid during the callback. Return false to stop the scan. */
typedef bool (*PbwtMatchSink)(const PbwtMatch *match, void *context);

/* Emit every maximal exact run of at least min_length markers once.
 * Rows satisfy row_a < row_b. Marker indices are zero-based and [start, end) is half-open.
 * min_length must be positive. A false result from the sink returns PBWT_STOPPED.
 * Output order is unspecified. The input panel stays owned by the caller.
 */
PbwtStatus pbwt_find_matches(const HaplotypePanel *panel, size_t min_length, PbwtMatchSink sink,
                             void *context);

#endif
