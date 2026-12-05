#define _POSIX_C_SOURCE 200809L

#include "brute_force.h"
#include "number.h"
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct {
    PbwtMatch *matches;
    size_t count;
    size_t capacity;
} MatchList;

static bool collect(const PbwtMatch *match, void *context) {
    MatchList *list = context;
    if (list->count == list->capacity) {
        size_t limit = SIZE_MAX / sizeof *list->matches;
        if (list->capacity == limit) {
            return false;
        }
        size_t capacity = list->capacity == 0 ? 1 : list->capacity * 2;
        if (capacity > limit) {
            capacity = limit;
        }
        PbwtMatch *matches = realloc(list->matches, capacity * sizeof *matches);
        if (matches == NULL) {
            return false;
        }
        list->matches = matches;
        list->capacity = capacity;
    }
    list->matches[list->count++] = *match;
    return true;
}

static int compare(const void *left, const void *right) {
    const PbwtMatch *a = left;
    const PbwtMatch *b = right;
    if (a->row_a != b->row_a) {
        return a->row_a < b->row_a ? -1 : 1;
    }
    if (a->row_b != b->row_b) {
        return a->row_b < b->row_b ? -1 : 1;
    }
    if (a->start != b->start) {
        return a->start < b->start ? -1 : 1;
    }
    return (a->end > b->end) - (a->end < b->end);
}

static bool check_matches(const HaplotypePanel *panel, size_t length) {
    MatchList pbwt = {0};
    MatchList brute = {0};
    bool agree = pbwt_find_matches(panel, length, collect, &pbwt) == PBWT_OK &&
                 brute_force_find_matches(panel, length, collect, &brute) == PBWT_OK &&
                 pbwt.count == brute.count;
    if (agree && pbwt.count > 1) {
        qsort(pbwt.matches, pbwt.count, sizeof *pbwt.matches, compare);
        qsort(brute.matches, brute.count, sizeof *brute.matches, compare);
    }
    for (size_t i = 0; agree && i < pbwt.count; i++) {
        agree = compare(&pbwt.matches[i], &brute.matches[i]) == 0;
    }
    if (agree) {
        printf("Verified %zu exact match records.\n", pbwt.count);
    }
    free(pbwt.matches);
    free(brute.matches);
    return agree;
}

static bool count_match(const PbwtMatch *match, void *context) {
    (void)match;
    size_t *count = context;
    if (*count == SIZE_MAX) {
        return false;
    }
    (*count)++;
    return true;
}

static bool time_matches(const HaplotypePanel *panel, size_t length, bool use_pbwt) {
    size_t count = 0;
    struct timespec start;
    struct timespec end;
    if (clock_gettime(CLOCK_MONOTONIC, &start) != 0) {
        return false;
    }
    PbwtStatus status = use_pbwt ? pbwt_find_matches(panel, length, count_match, &count)
                                 : brute_force_find_matches(panel, length, count_match, &count);
    if (clock_gettime(CLOCK_MONOTONIC, &end) != 0 || status != PBWT_OK) {
        return false;
    }
    double elapsed =
        (double)(end.tv_sec - start.tv_sec) + (double)(end.tv_nsec - start.tv_nsec) / 1000000000.0;
    return printf("algorithm\trows\tmarkers\tL\tmatches\tseconds\n"
                  "%s\t%zu\t%zu\t%zu\t%zu\t%.9f\n",
                  use_pbwt ? "pbwt" : "brute", panel->row_count, panel->site_count, length, count,
                  elapsed) >= 0;
}

int main(int argc, char **argv) {
    size_t length;
    if (argc != 4 || !parse_size(argv[3], &length) || length == 0 ||
        (strcmp(argv[1], "check") != 0 && strcmp(argv[1], "pbwt") != 0 &&
         strcmp(argv[1], "brute") != 0)) {
        fprintf(stderr, "Usage: %s check|pbwt|brute PANEL L\n", argv[0]);
        return EXIT_FAILURE;
    }
    HaplotypePanel panel = {0};
    PbwtStatus status = panel_load(&panel, argv[2]);
    if (status != PBWT_OK) {
        fprintf(stderr, "Could not load panel '%s' (status %d).\n", argv[2], status);
        return EXIT_FAILURE;
    }

    bool success = strcmp(argv[1], "check") == 0
                       ? check_matches(&panel, length)
                       : time_matches(&panel, length, strcmp(argv[1], "pbwt") == 0);
    free(panel.alleles);
    if (!success || fflush(stdout) == EOF) {
        fputs("Benchmark failed or match records differ.\n", stderr);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
