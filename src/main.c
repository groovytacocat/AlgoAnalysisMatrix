#include <stdlib.h>
#include <stdio.h>
#include <matrix.h>
#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <time.h>
#include <getopt.h>

typedef void (*mat_mul_fn)(size_t dim, const uint32_t A[dim][dim], size_t row_A,
                           size_t col_A, const uint32_t B[dim][dim], size_t row_B,
                           size_t col_B, uint32_t C[dim][dim], size_t row_C,
                           size_t col_C);

void print_usage(char* prog) {
    fprintf(stderr, "Usage: %s [-h] -n <matrix dimension>\n", prog);
    exit(EXIT_FAILURE);
}

double timespec_secs(const struct timespec* start_t, const struct timespec* end_t) {
    return (double)(end_t->tv_sec - start_t->tv_sec) +
           (double)(end_t->tv_nsec - start_t->tv_nsec) * 1e-9;
}

double benchmark(mat_mul_fn method, size_t dim, uint32_t A[dim][dim],
                 uint32_t B[dim][dim], uint32_t C[dim][dim], int iter) {
    struct timespec start_t, end_t;

    double time_elapsed = 0.0;

    fill_matrix(dim, A);
    fill_matrix(dim, B);

    for (int i = 0; i < iter; i++) {
        clock_gettime(CLOCK_MONOTONIC, &start_t);
        method(dim, (const uint32_t(*)[dim])A, 0, 0, (const uint32_t(*)[dim])B, 0, 0,
               (uint32_t(*)[dim])C, 0, 0);
        clock_gettime(CLOCK_MONOTONIC, &end_t);

        clear_matrix(C, dim);
        time_elapsed += timespec_secs(&start_t, &end_t);
    }

    return time_elapsed / (double)iter;
}

int main(int argc, char** argv) {
    if (argc != 5) {
        print_usage(argv[0]);
    }

    srand(time(NULL));

    int   opt;
    int   dim  = 0;
    int   iter = 0;
    char* endptr;

    while ((opt = getopt(argc, argv, ":hn:i:")) != -1) {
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
            case 'i':
                iter = strtol(optarg, &endptr, 10);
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

    uint32_t* A = init_matrix(dim);
    if (A == NULL) {
        fprintf(stderr, "Error calloc A\n");
        exit(EXIT_FAILURE);
    }

    uint32_t* B = init_matrix(dim);
    if (B == NULL) {
        fprintf(stderr, "Error calloc B\n");
        exit(EXIT_FAILURE);
    }

    uint32_t* C = init_matrix(dim);
    if (C == NULL) {
        fprintf(stderr, "Error calloc C\n");
        exit(EXIT_FAILURE);
    }

    printf("Matrix-Multiply-Recursive Time with %d iterations on a %u x %u matrix\n",
           iter, dim, dim);
    double rec_time = benchmark(mat_mul_rec, dim, A, B, C, iter);
    printf("Average: %.10f\n", rec_time);

    printf("Strassen's Algorithm Time with %d iterations on a %u x %u matrix\n", iter,
           dim, dim);
    double stras_time = benchmark(strassen, dim, A, B, C, iter);
    printf("Average: %.10f\n", stras_time);

    free(A);
    free(B);
    free(C);

    return 0;
}
