#include "panel.h"
#include <stdlib.h>
#include <string.h>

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

/* Return 0 at EOF and -1 if the line is too long. */
static int read_line(const char *prompt, char *line, int capacity) {
    printf("%s", prompt);
    fflush(stdout);
    if (fgets(line, capacity, stdin) == NULL) {
        return 0;
    }

    size_t end = strcspn(line, "\n");
    if (line[end] == '\0') {
        int ch = getchar();
        if (ch != '\n' && ch != EOF) {
            while ((ch = getchar()) != '\n' && ch != EOF) {
            }
            return -1;
        }
    }
    if (end > 0 && line[end - 1] == '\r') {
        end--;
    }
    line[end] = '\0';
    return 1;
}

static size_t read_min_length(void) {
    char line[64];
    size_t length;
    do {
        int result = read_line("Minimum match length (L): ", line, sizeof line);
        if (result == 0) {
            return 0;
        }

        length = 0;
        if (result > 0) {
            const char *digit = line + strspn(line, " \t");
            while (*digit >= '0' && *digit <= '9') {
                size_t value = (size_t)(*digit - '0');
                if (length > (SIZE_MAX - value) / 10) {
                    length = 0;
                    break;
                }
                length = length * 10 + value;
                digit++;
            }
            if (digit[strspn(digit, " \t")] != '\0') {
                length = 0;
            }
        }
        if (length == 0) {
            puts("Invalid minimum match length. Enter a positive integer.");
        }
    } while (length == 0);
    return length;
}

int main(void) {
    int choice;
    char local_path[4096];
    printf("\nWelcome to Tejaswi's and Tanush's Implementation of Positional Wheeler Burrows "
           "Transform in C!\n");
    do {
        const char *path = NULL;
        puts("\nChoose an input source\n"
             "1. Try a bundled test case\n"
             "2. Enter your own file path\n"
             "0. Exit");
        choice = read_choice();
        switch (choice) {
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
            printf("Exiting the program. Goodbye!\n");
            break;
        default:
            puts("Invalid choice. Please try again.");
            break;
        }

        if (path == NULL) {
            continue;
        }

        size_t min_length = read_min_length();
        if (min_length == 0) {
            break;
        }

        HaplotypePanel panel = {0};
        panel_read(&panel, path);
        printf("Loaded %s (%zu rows, %zu markers), L = %zu\n", path, panel.row_count,
               panel.site_count, min_length);
        // TODO: Pass panel and min_length to the matcher.
        free(panel.alleles);
    } while (choice != 0 && !feof(stdin) && !ferror(stdin));
    return ferror(stdin) ? 1 : 0;
}
