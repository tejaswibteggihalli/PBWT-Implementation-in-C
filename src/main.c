#define _POSIX_C_SOURCE 200809L

#include "brute_force.h"
#include "number.h"
#include "pbwt_internal.h"
#include "top_k.h"
#include "tree.h"
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int read_choice(void) {
    int choice;
    printf("Choice: ");
    fflush(stdout);

    // Choices have at most two digits, so scanf cannot overflow an int.
    int result = scanf("%2d", &choice);
    if (result == EOF) {
        return 0;
    }
    if (result != 1) {
        choice = -1;
    }

    // Clear the rest of the line and reject extra text like "2abc".
    int ch;
    while ((ch = getchar()) != '\n' && ch != EOF) {
        if (ch != ' ' && ch != '\t' && ch != '\r') {
            choice = -1;
        }
    }
    return choice;
}

static const char *choose_test_case(void) {
    puts("\nBundled test cases\n"
         "\nSample panels\n"
         " 1. Small panel (3 rows x 5 markers)\n"
         " 2. Moderate panel (64 rows x 512 markers)\n"
         "\nEdge cases\n"
         " 3. Single cell\n"
         " 4. Single haplotype\n"
         " 5. Single marker\n"
         " 6. All zeroes\n"
         " 7. All ones\n"
         " 8. Complementary rows\n"
         " 9. Match length thresholds\n"
         "10. First and last marker mismatches\n"
         "11. Alternating match runs\n"
         "12. Multiple match blocks\n"
         "13. Matches between non-adjacent PBWT rows\n"
         "14. Duplicate rows\n"
         "15. Monomorphic columns\n"
         "16. 64-marker match boundary\n"
         "\n 0. Back to the main menu");

    int choice;
    const char *path = NULL;
    do {
        choice = read_choice();
        switch (choice) {
        case 1:
            path = "tests/fixtures/panel.txt";
            break;
        case 2:
            path = "tests/fixtures/panel-64x512.txt";
            break;
        case 3:
            path = "tests/fixtures/edge/single-cell.txt";
            break;
        case 4:
            path = "tests/fixtures/edge/single-haplotype.txt";
            break;
        case 5:
            path = "tests/fixtures/edge/single-marker.txt";
            break;
        case 6:
            path = "tests/fixtures/edge/all-zero.txt";
            break;
        case 7:
            path = "tests/fixtures/edge/all-one.txt";
            break;
        case 8:
            path = "tests/fixtures/edge/complements.txt";
            break;
        case 9:
            path = "tests/fixtures/edge/threshold-boundaries.txt";
            break;
        case 10:
            path = "tests/fixtures/edge/first-last-mismatch.txt";
            break;
        case 11:
            path = "tests/fixtures/edge/alternating-runs.txt";
            break;
        case 12:
            path = "tests/fixtures/edge/multiple-blocks.txt";
            break;
        case 13:
            path = "tests/fixtures/edge/range-max.txt";
            break;
        case 14:
            path = "tests/fixtures/edge/duplicate-rows.txt";
            break;
        case 15:
            path = "tests/fixtures/edge/monomorphic-columns.txt";
            break;
        case 16:
            path = "tests/fixtures/edge/word-boundary.txt";
            break;
        case 0:
            return NULL;
        default:
            puts("Invalid test case. Enter a number from 0 to 16.");
            break;
        }
    } while (path == NULL);

    return path;
}

/* Return 0 at EOF and -1 for a line that cannot fit in the buffer as text. */
static int read_line(const char *prompt, char *line, size_t capacity) {
    printf("%s", prompt);
    fflush(stdout);

    size_t end = 0;
    bool invalid = false;
    int ch;
    while ((ch = getchar()) != '\n' && ch != EOF) {
        if (ch == '\0' || end == capacity - 1) {
            invalid = true;
        } else {
            line[end++] = (char)ch;
        }
    }
    if (invalid) {
        return -1;
    }
    if (ch == EOF && end == 0) {
        return 0;
    }
    if (end > 0 && line[end - 1] == '\r') {
        end--;
    }
    line[end] = '\0';
    return 1;
}

static size_t read_positive_size(const char *prompt, const char *error) {
    char line[64];
    do {
        int result = read_line(prompt, line, sizeof line);
        if (result == 0) {
            return 0;
        }
        size_t value;
        if (result > 0 && parse_size(line, &value) && value != 0) {
            return value;
        }
        puts(error);
    } while (!feof(stdin) && !ferror(stdin));
    return 0;
}

static bool print_match(const PbwtMatch *match, void *context) {
    FILE *output = context;
    return fprintf(output, "%zu\t%zu\t%zu\t%zu\n", match->row_a, match->row_b, match->start,
                   match->end) >= 0;
}

static PbwtStatus print_matches(PbwtMatcher matcher, const HaplotypePanel *panel, size_t length,
                                size_t k) {
    if (puts("row_a\trow_b\tstart\tend") == EOF) {
        return PBWT_IO_ERROR;
    }
    PbwtStatus status = k == 0 ? matcher(panel, length, print_match, stdout)
                               : top_k_find_matches(matcher, panel, length, k, print_match, stdout);
    if (fflush(stdout) == EOF || status == PBWT_STOPPED) {
        return PBWT_IO_ERROR;
    }
    return status;
}

static PbwtStatus print_panel(const HaplotypePanel *panel) {
    if (printf("\nInput haplotypes (%zu rows x %zu markers):\n", panel->row_count,
               panel->site_count) < 0) {
        return PBWT_IO_ERROR;
    }
    for (size_t row = 0; row < panel->row_count; row++) {
        if (printf("row %zu: ", row) < 0) {
            return PBWT_IO_ERROR;
        }
        for (size_t site = 0; site < panel->site_count; site++) {
            if (fputc('0' + panel->alleles[site * panel->row_count + row], stdout) == EOF) {
                return PBWT_IO_ERROR;
            }
        }
        if (fputc('\n', stdout) == EOF) {
            return PBWT_IO_ERROR;
        }
    }
    return PBWT_OK;
}

static bool wait_for_go(void) {
    char line[16];
    for (;;) {
        int result = read_line(
            "\nPress Enter to GO and run PBWT plus brute-force, or type q to cancel: ", line,
            sizeof line);
        if (result == 0 || (result > 0 && (strcmp(line, "q") == 0 || strcmp(line, "Q") == 0))) {
            return false;
        }
        if (result > 0 && line[0] == '\0') {
            return true;
        }
        puts("Press Enter to GO, or type q to cancel.");
    }
}

static PbwtStatus print_pbwt_order(const HaplotypePanel *panel) {
    size_t rows = panel->row_count;
    if (rows > SIZE_MAX / (4 * sizeof(size_t))) {
        return PBWT_OUT_OF_MEMORY;
    }
    size_t *work = malloc(4 * rows * sizeof *work);
    if (work == NULL) {
        return PBWT_OUT_OF_MEMORY;
    }

    PbwtColumn current = {work, work + rows};
    PbwtColumn next = {work + 2 * rows, work + 3 * rows};
    for (size_t row = 0; row < rows; row++) {
        current.order[row] = row;
        current.divergence[row] = 0;
    }

    PbwtStatus status = PBWT_OK;
    for (size_t site = 0; site < panel->site_count; site++) {
        status = pbwt_step(panel->alleles + site * rows, rows, site, current, next);
        if (status != PBWT_OK) {
            break;
        }
        PbwtColumn previous = current;
        current = next;
        next = previous;
    }

    if (status == PBWT_OK && printf("Final PBWT order after %zu markers (rank -> original row):\n",
                                    panel->site_count) < 0) {
        status = PBWT_IO_ERROR;
    }
    for (size_t rank = 0; status == PBWT_OK && rank < rows; rank++) {
        size_t row = current.order[rank];
        if (printf("rank %zu -> row %zu: ", rank, row) < 0) {
            status = PBWT_IO_ERROR;
            break;
        }
        for (size_t site = 0; site < panel->site_count; site++) {
            if (fputc('0' + panel->alleles[site * rows + row], stdout) == EOF) {
                status = PBWT_IO_ERROR;
                break;
            }
        }
        if (status == PBWT_OK && fputc('\n', stdout) == EOF) {
            status = PBWT_IO_ERROR;
        }
    }

    free(work);
    return status;
}

typedef struct {
    size_t matches;
    double seconds;
} MatcherTiming;

static bool count_match(const PbwtMatch *match, void *context) {
    (void)match;
    MatcherTiming *timing = context;
    if (timing->matches == SIZE_MAX) {
        return false;
    }
    timing->matches++;
    return true;
}

static PbwtStatus time_matcher(PbwtMatcher matcher, const HaplotypePanel *panel, size_t length,
                               MatcherTiming *timing) {
    struct timespec start;
    struct timespec end;
    if (clock_gettime(CLOCK_MONOTONIC, &start) != 0) {
        perror("clock_gettime");
        return PBWT_IO_ERROR;
    }
    PbwtStatus status = matcher(panel, length, count_match, timing);
    if (status != PBWT_OK) {
        return status;
    }
    if (clock_gettime(CLOCK_MONOTONIC, &end) != 0) {
        perror("clock_gettime");
        return PBWT_IO_ERROR;
    }
    timing->seconds =
        (double)(end.tv_sec - start.tv_sec) + (double)(end.tv_nsec - start.tv_nsec) / 1000000000.0;
    return PBWT_OK;
}

static PbwtStatus print_timing_comparison(const HaplotypePanel *panel, size_t length) {
    MatcherTiming pbwt = {0};
    MatcherTiming brute = {0};
    PbwtStatus status = time_matcher(pbwt_find_matches, panel, length, &pbwt);
    if (status == PBWT_OK) {
        status = time_matcher(brute_force_find_matches, panel, length, &brute);
    }
    if (status != PBWT_OK) {
        return status;
    }
    if (printf("\nTiming comparison (one full match pass; excludes loading and output):\n"
               "algorithm\tmatches\tseconds\n"
               "pbwt\t%zu\t%.9f\n"
               "brute\t%zu\t%.9f\n"
               "Brute force scans row pairs directly; only PBWT builds the displayed order.\n"
               "Single-run timings can be noisy, especially for small panels.\n",
               pbwt.matches, pbwt.seconds, brute.matches, brute.seconds) < 0) {
        return PBWT_IO_ERROR;
    }
    return PBWT_OK;
}

typedef struct {
    size_t row;
    PbwtMatch best;
} NearestMatch;

static bool keep_nearest(const PbwtMatch *match, void *context) {
    NearestMatch *nearest = context;
    if (match->row_a != nearest->row && match->row_b != nearest->row) {
        return true;
    }
    PbwtMatch best = nearest->best;
    size_t length = match->end - match->start;
    size_t best_length = best.end - best.start;
    size_t other = match->row_a == nearest->row ? match->row_b : match->row_a;
    size_t best_other = best.row_a == nearest->row ? best.row_b : best.row_a;
    if (length > best_length ||
        (length == best_length &&
         (other < best_other || (other == best_other && match->start < best.start)))) {
        nearest->best = *match;
    }
    return true;
}

static PbwtStatus print_nearest(const HaplotypePanel *panel, size_t row, size_t length) {
    if (row >= panel->row_count) {
        return PBWT_INVALID_INPUT;
    }
    NearestMatch nearest = {.row = row};
    PbwtStatus status = pbwt_find_matches(panel, length, keep_nearest, &nearest);
    if (status == PBWT_OK && (puts("row_a\trow_b\tstart\tend") == EOF ||
                              (nearest.best.end != 0 && !print_match(&nearest.best, stdout)))) {
        return PBWT_IO_ERROR;
    }
    return status;
}

static void usage(const char *program) {
    fprintf(stderr,
            "Usage: %s\n"
            "       %s matches pbwt|brute PANEL L [K]\n"
            "       %s nearest PANEL ROW [L]\n"
            "       %s tree PANEL [START END]\n",
            program, program, program, program);
}

static int run_command(int argc, char **argv) {
    const char *path = NULL;
    PbwtMatcher matcher = NULL;
    size_t length = 1;
    size_t k = 0;
    size_t row = 0;
    size_t start = 0;
    size_t end = 0;

    if (strcmp(argv[1], "matches") == 0 && (argc == 5 || argc == 6) &&
        parse_size(argv[4], &length) && length > 0 &&
        (argc == 5 || (parse_size(argv[5], &k) && k > 0))) {
        if (strcmp(argv[2], "pbwt") == 0) {
            matcher = pbwt_find_matches;
        } else if (strcmp(argv[2], "brute") == 0) {
            matcher = brute_force_find_matches;
        }
        if (matcher != NULL) {
            path = argv[3];
        }
    } else if (strcmp(argv[1], "nearest") == 0 && (argc == 4 || argc == 5) &&
               parse_size(argv[3], &row) &&
               (argc == 4 || (parse_size(argv[4], &length) && length > 0))) {
        path = argv[2];
    } else if (strcmp(argv[1], "tree") == 0 &&
               (argc == 3 || (argc == 5 && parse_size(argv[3], &start) &&
                              parse_size(argv[4], &end) && start < end))) {
        path = argv[2];
    }
    if (path == NULL) {
        usage(argv[0]);
        return EXIT_FAILURE;
    }

    HaplotypePanel panel = {0};
    PbwtStatus status = panel_load(&panel, path);
    if (status != PBWT_OK) {
        fprintf(stderr, "Could not load panel '%s' (status %d).\n", path, status);
        return EXIT_FAILURE;
    }
    if (matcher != NULL) {
        status = print_matches(matcher, &panel, length, k);
    } else if (strcmp(argv[1], "nearest") == 0) {
        status = print_nearest(&panel, row, length);
    } else {
        status = haplotype_tree_write(&panel, start, argc == 3 ? panel.site_count : end, stdout);
    }
    free(panel.alleles);
    if (status != PBWT_OK || fflush(stdout) == EOF) {
        fprintf(stderr, "Could not complete %s (status %d).\n", argv[1],
                status == PBWT_OK ? PBWT_IO_ERROR : status);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

int main(int argc, char **argv) {
    if (argc > 1) {
        return run_command(argc, argv);
    }

    int choice;
    char local_path[4096];
    puts("\nWelcome to Tejaswi's and Tanush's implementation of the Positional Burrows–Wheeler "
         "Transform in C!");
    do {
        const char *path = NULL;
        puts("\nChoose an input source\n"
             "1. Try a bundled test case\n"
             "2. Enter your own file path\n"
             "3. Find the top K matches\n"
             "0. Exit");
        choice = read_choice();
        int source = choice;
        if (choice == 3) {
            puts("\nChoose a panel for the top K search\n"
                 "1. Try a bundled test case\n"
                 "2. Enter your own file path\n"
                 "0. Back");
            source = read_choice();
        }
        switch (source) {
        case 1:
            path = choose_test_case();
            break;
        case 2: {
            int result = read_line("File path: ", local_path, sizeof local_path);
            if (result > 0 && local_path[0] != '\0') {
                path = local_path;
            } else if (result != 0) {
                puts("Enter a nonempty file path of at most 4095 bytes.");
            }
            break;
        }
        case 0:
            if (choice == 0) {
                printf("Exiting the program. Goodbye!\n");
            }
            break;
        default:
            puts("Invalid choice. Please try again.");
            break;
        }

        if (path == NULL) {
            continue;
        }

        size_t min_length =
            read_positive_size("Minimum match length (L): ",
                               "Invalid minimum match length. Enter a positive integer.");
        if (min_length == 0) {
            break;
        }

        size_t k = 0;
        if (choice == 3) {
            k = read_positive_size("Number of matches (K): ",
                                   "Invalid K. Enter a positive integer.");
            if (k == 0) {
                break;
            }
        }

        HaplotypePanel panel = {0};
        PbwtStatus status = panel_load(&panel, path);
        if (status != PBWT_OK) {
            fprintf(stderr, "Could not load panel '%s' (status %d).\n", path, status);
            continue;
        }
        printf("Loaded %s (%zu rows, %zu markers), L = %zu\n", path, panel.row_count,
               panel.site_count, min_length);
        status = print_panel(&panel);
        bool run_demo = status == PBWT_OK && wait_for_go();
        if (run_demo) {
            status = print_pbwt_order(&panel);
        }
        if (run_demo && status == PBWT_OK) {
            status = print_matches(pbwt_find_matches, &panel, min_length, k);
        }
        if (run_demo && status == PBWT_OK) {
            status = print_timing_comparison(&panel, min_length);
        }
        free(panel.alleles);
        if (status != PBWT_OK) {
            fprintf(stderr, "Could not complete match search (status %d).\n", status);
            return EXIT_FAILURE;
        }
    } while (choice != 0 && !feof(stdin) && !ferror(stdin));
    return ferror(stdin) ? 1 : 0;
}
