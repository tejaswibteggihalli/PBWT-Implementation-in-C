#include "brute_force.h"
#include "pbwt_internal.h"
#include "top_k.h"
#include <assert.h>
#include <stdlib.h>

typedef struct {
    PbwtMatch records[4096];
    size_t count;
} Matches;

static bool collect(const PbwtMatch *match, void *context) {
    Matches *matches = context;
    assert(matches->count < sizeof matches->records / sizeof *matches->records);
    matches->records[matches->count++] = *match;
    return true;
}

static bool stop(const PbwtMatch *match, void *context) {
    collect(match, context);
    return false;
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

static void compare_matchers(const HaplotypePanel *panel, size_t length) {
    Matches pbwt;
    Matches brute;
    pbwt.count = 0;
    brute.count = 0;
    assert(pbwt_find_matches(panel, length, collect, &pbwt) == PBWT_OK);
    assert(brute_force_find_matches(panel, length, collect, &brute) == PBWT_OK);
    assert(pbwt.count == brute.count);
    qsort(pbwt.records, pbwt.count, sizeof *pbwt.records, compare);
    qsort(brute.records, brute.count, sizeof *brute.records, compare);
    for (size_t i = 0; i < pbwt.count; i++) {
        assert(compare(&pbwt.records[i], &brute.records[i]) == 0);
    }
}

static void check_exhaustive(void) {
    size_t panels = 0;
    size_t cases = 0;
    uint8_t alleles[12];
    for (size_t rows = 1; rows <= 4; rows++) {
        for (size_t sites = 1; sites <= 3; sites++) {
            HaplotypePanel panel = {rows, sites, alleles};
            size_t cells = rows * sites;
            for (size_t bits = 0; bits < ((size_t)1 << cells); bits++) {
                for (size_t i = 0; i < cells; i++) {
                    alleles[i] = (uint8_t)((bits >> i) & 1);
                }
                for (size_t length = 1; length <= sites + 1; length++) {
                    compare_matchers(&panel, length);
                    cases++;
                }
                panels++;
            }
        }
    }
    printf("Compared both C matchers on %zu panels and %zu thresholds.\n", panels, cases);
}

static void check_random(void) {
    uint32_t state = 2014;
    uint8_t alleles[12 * 32];
    for (size_t trial = 0; trial < 256; trial++) {
        size_t rows = 2 + trial % 11;
        size_t sites = 1 + trial % 32;
        HaplotypePanel panel = {rows, sites, alleles};
        for (size_t i = 0; i < rows * sites; i++) {
            state = UINT32_C(1664525) * state + UINT32_C(1013904223);
            unsigned bias = 1 + (unsigned)(trial % 7);
            alleles[i] = (uint8_t)((state >> 29) < bias);
        }
        for (size_t length = 1; length <= sites + 1; length++) {
            compare_matchers(&panel, length);
        }
    }
    puts("Compared both C matchers on 256 seeded panels with varied allele frequencies.");
}

static void check_boundaries(void) {
    uint8_t alleles[] = {0, 0, 1, 1};
    HaplotypePanel panel = {2, 2, alleles};
    HaplotypePanel overflow = {2, SIZE_MAX, alleles};
    HaplotypePanel empty = {0};
    PbwtMatcher matchers[] = {pbwt_find_matches, brute_force_find_matches};
    for (size_t i = 0; i < sizeof matchers / sizeof *matchers; i++) {
        PbwtMatcher match = matchers[i];
        Matches results;
        results.count = 0;
        assert(match(NULL, 1, collect, &results) == PBWT_INVALID_INPUT);
        assert(match(&empty, 1, collect, &results) == PBWT_INVALID_INPUT);
        assert(match(&overflow, 1, collect, &results) == PBWT_INVALID_INPUT);
        assert(match(&panel, 0, collect, &results) == PBWT_INVALID_INPUT);
        assert(match(&panel, 1, NULL, NULL) == PBWT_INVALID_INPUT);
        assert(match(&panel, SIZE_MAX, collect, &results) == PBWT_OK);
        assert(top_k_find_matches(match, &panel, 1, 0, collect, &results) == PBWT_INVALID_INPUT);
        assert(results.count == 0);
        assert(match(&panel, 1, stop, &results) == PBWT_STOPPED);
        assert(results.count == 1);
        results.count = 0;
        assert(top_k_find_matches(match, &panel, 1, 1, stop, &results) == PBWT_STOPPED);
        assert(results.count == 1);
    }
    puts("Checked invalid matcher arguments and callback cancellation.");
}

static int print_trace(const char *path) {
    HaplotypePanel panel = {0};
    if (panel_load(&panel, path) != PBWT_OK) {
        return EXIT_FAILURE;
    }
    size_t rows = panel.row_count;
    assert(rows <= SIZE_MAX / (4 * sizeof(size_t)));
    size_t *work = calloc(4 * rows, sizeof *work);
    assert(work != NULL);
    PbwtColumn current = {work, work + rows};
    PbwtColumn next = {work + 2 * rows, work + 3 * rows};
    for (size_t row = 0; row < rows; row++) {
        current.order[row] = row;
    }
    for (size_t end = 0; end <= panel.site_count; end++) {
        if (end > 0) {
            size_t site = end - 1;
            assert(pbwt_step(panel.alleles + site * rows, rows, site, current, next) == PBWT_OK);
            PbwtColumn previous = current;
            current = next;
            next = previous;
        }
        printf("%zu\t", end);
        for (size_t rank = 0; rank < rows; rank++) {
            printf("%s%zu", rank == 0 ? "" : ",", current.order[rank]);
        }
        putchar('\t');
        for (size_t rank = 1; rank < rows; rank++) {
            printf("%s%zu", rank == 1 ? "" : ",", current.divergence[rank]);
        }
        putchar('\n');
    }
    free(work);
    free(panel.alleles);
    return EXIT_SUCCESS;
}

int main(int argc, char **argv) {
    if (argc == 2) {
        return print_trace(argv[1]);
    }
    check_boundaries();
    check_exhaustive();
    check_random();
    return EXIT_SUCCESS;
}
