#ifndef PBWT_TOP_K_H
#define PBWT_TOP_K_H

#include "pbwt.h"

typedef PbwtStatus (*PbwtMatcher)(const HaplotypePanel *panel, size_t min_length,
                                  PbwtMatchSink sink, void *context);

/* Emit up to k matches, longest first. Ties favor smaller (row_a, row_b, start, end).
 * k must be positive. The heap uses O(k) extra space.
 */
PbwtStatus top_k_find_matches(PbwtMatcher matcher, const HaplotypePanel *panel, size_t min_length,
                              size_t k, PbwtMatchSink sink, void *context);

#endif
