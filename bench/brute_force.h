#ifndef PBWT_BRUTE_FORCE_H
#define PBWT_BRUTE_FORCE_H

#include "pbwt.h"

/* Independent pairwise scan with the same contract as pbwt_find_matches. */
PbwtStatus brute_force_find_matches(const HaplotypePanel *panel, size_t min_length,
                                    PbwtMatchSink sink, void *context);

#endif
