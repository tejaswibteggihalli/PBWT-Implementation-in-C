#include "number.h"
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

enum { ANCESTORS = 8, BLOCK_SIZE = 64 };

static uint32_t random_value(uint32_t *state) {
    *state = UINT32_C(1664525) * *state + UINT32_C(1013904223);
    return *state >> 8;
}

int main(int argc, char **argv) {
    size_t rows;
    size_t sites;
    size_t seed;
    if (argc != 4 || !parse_size(argv[1], &rows) || !parse_size(argv[2], &sites) ||
        !parse_size(argv[3], &seed) || rows == 0 || sites == 0 || seed > UINT32_MAX ||
        sites > SIZE_MAX / ANCESTORS || rows > SIZE_MAX / sites) {
        fprintf(stderr, "Usage: %s ROWS MARKERS SEED\n", argv[0]);
        return EXIT_FAILURE;
    }

    uint8_t *ancestors = malloc(ANCESTORS * sites);
    if (ancestors == NULL) {
        fputs("Could not allocate ancestor rows.\n", stderr);
        return EXIT_FAILURE;
    }
    uint32_t state = (uint32_t)seed;
    for (size_t i = 0; i < ANCESTORS * sites; i++) {
        ancestors[i] = (uint8_t)(random_value(&state) % 2);
    }
    printf("%zu %zu\n", rows, sites);
    for (size_t row = 0; row < rows && !ferror(stdout); row++) {
        size_t ancestor = 0;
        for (size_t site = 0; site < sites; site++) {
            if (site % BLOCK_SIZE == 0) {
                ancestor = (size_t)(random_value(&state) % ANCESTORS);
            }
            uint8_t bit = ancestors[ancestor * sites + site];
            if (random_value(&state) % 100 < 2) {
                bit ^= 1;
            }
            putchar('0' + bit);
        }
        putchar('\n');
    }
    free(ancestors);
    return fflush(stdout) == EOF || ferror(stdout) ? EXIT_FAILURE : EXIT_SUCCESS;
}
