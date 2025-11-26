#include <stdlib.h>
#include <stdio.h>
#include <matrix.h>
#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <getopt.h>
#include <time.h>

void print_usage(char* prog) {
    fprintf(stderr, "Usage: %s [-h] -n <matrix dimension>\n", prog);
    exit(EXIT_FAILURE);
}

int main(int argc, char** argv) {
    clock_t start, end;
    double  time_elapsed;

    if (argc != 3) {
        print_usage(argv[0]);
    }

    srand(time(NULL));

    int   opt;
    int   dim;
    char* endptr;

    while ((opt = getopt(argc, argv, ":hn:")) != -1) {
        switch (opt) {
            case 'h':
                print_usage(argv[0]);
                break;
            case 'n':
                dim = strtol(optarg, &endptr, 10);
                if (*endptr != '\0') {
                    print_usage(argv[0]);
                }
                break;
            case ':':
            case '?':
                print_usage(argv[0]);
                break;
        }
    }

    if (optind < argc) {
        print_usage(argv[0]);
    }

    uint32_t** A = init_matrix(dim);
    if (A == NULL) {
        fprintf(stderr, "Error calloc A\n");
        exit(EXIT_FAILURE);
    }

    uint32_t** B = init_matrix(dim);
    if (B == NULL) {
        fprintf(stderr, "Error calloc B\n");
        exit(EXIT_FAILURE);
    }

    uint32_t** C = init_matrix(dim);
    if (C == NULL) {
        fprintf(stderr, "Error calloc C\n");
        exit(EXIT_FAILURE);
    }

    uint32_t** D = init_matrix(dim);
    if (D == NULL) {
        fprintf(stderr, "Error calloc D\n");
        exit(EXIT_FAILURE);
    }

    fill_matrix(A, dim);
    fill_matrix(B, dim);

    start = clock();
    mat_mul_rec(A, 0, 0, B, 0, 0, C, 0, 0, dim);
    end = clock();

    time_elapsed = ((double)(end - start)) / CLOCKS_PER_SEC;

    printf("Recursive Mat Mul Time Elapsed in Seconds: %10.f\n", time_elapsed);

    start = clock();
    strassen(A, 0, 0, B, 0, 0, D, 0, 0, dim);
    end = clock();

    time_elapsed = ((double)(end - start)) / CLOCKS_PER_SEC;

    printf("Strassen Time Elapsed in Seconds: %10.f\n", time_elapsed);

    printf("\n");
    print_matrix(A, dim);
    printf("\n\n");
    print_matrix(B, dim);
    printf("\n\n");
    print_matrix(C, dim);
    printf("\n\n");
    print_matrix(D, dim);
    printf("\n");

    free_matrix(A, dim);
    free_matrix(B, dim);
    free_matrix(C, dim);
    free_matrix(D, dim);

    return 0;
}
