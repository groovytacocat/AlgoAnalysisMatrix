#include <stdlib.h>
#include <stdio.h>
#include <matrix.h>
#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <time.h>

#define ITERATIONS 100

void print_usage(char* prog) {
    fprintf(stderr, "Usage: %s [-h] -n <matrix dimension>\n", prog);
    exit(EXIT_FAILURE);
}

double timespec_secs(const struct timespec* start_t, const struct timespec* end_t) {
    return (double)(end_t->tv_sec - start_t->tv_sec) +
           (double)(end_t->tv_nsec - start_t->tv_nsec) * 1e-9;
}

double rec_bench(size_t dim, const uint32_t A[dim][dim], const uint32_t B[dim][dim],
                 uint32_t C[dim][dim], int iter) {
    struct timespec start_t, end_t;

    double time_elapsed = 0.0;

    for (int i = 0; i < iter; i++) {
        clear_matrix(dim, C);

        clock_gettime(CLOCK_MONOTONIC, &start_t);

        mat_mul_rec(dim, (const uint32_t(*)[dim])A, 0, 0, (const uint32_t(*)[dim])B, 0, 0,
                    (uint32_t(*)[dim])C, 0, 0);

        clock_gettime(CLOCK_MONOTONIC, &end_t);

        time_elapsed += timespec_secs(&start_t, &end_t);
    }

    return time_elapsed / (double)iter;
}

double stras_bench(size_t dim, const uint32_t A[dim][dim], const uint32_t B[dim][dim],
                   uint32_t C[dim][dim], int iter) {
    struct timespec start_t, end_t;

    double time_elapsed = 0.0;

    for (int i = 0; i < iter; i++) {
        clear_matrix(dim, C);

        clock_gettime(CLOCK_MONOTONIC, &start_t);

        strassen(dim, A, B, C);

        clock_gettime(CLOCK_MONOTONIC, &end_t);

        time_elapsed += timespec_secs(&start_t, &end_t);
    }

    return time_elapsed / (double)iter;
}

int main() {
    srand(time(NULL));

    const int Dimensions[] = {2, 4, 8, 16, 32, 64, 128, 256, 512, 1024};
    size_t    len          = sizeof(Dimensions) / sizeof(Dimensions[0]);

    for (size_t i = 0; i < len; i++) {
        int dim = Dimensions[i];

        uint32_t* A = init_matrix(dim);
        uint32_t* B = init_matrix(dim);
        uint32_t* C = init_matrix(dim);

        printf("Average time to multiply matrices of size %u x %u with %d iterations\n", dim, dim, ITERATIONS);
        fill_matrix(dim, (uint32_t(*)[dim])A);
        fill_matrix(dim, (uint32_t(*)[dim])B);

        const uint32_t(*Am)[dim] = (const uint32_t(*)[dim])A;
        const uint32_t(*Bm)[dim] = (const uint32_t(*)[dim])B;
        uint32_t(*Cm)[dim]       = (uint32_t(*)[dim])C;

        double rec_time   = rec_bench(dim, Am, Bm, Cm, ITERATIONS);
        double stras_time = stras_bench(dim, Am, Bm, Cm, ITERATIONS);

        free(A);
        free(B);
        free(C);

        printf("Recursive: %12.10f\n", rec_time);

        printf("Strassens: %12.10f\n\n", stras_time);
    }
    return 0;
}
