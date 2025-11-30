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

double rec_bench(size_t dim, size_t N, const int32_t A[dim][dim],
                 const int32_t B[dim][dim], int32_t C[dim][dim], int iter) {
    struct timespec start_t, end_t;

    double time_elapsed = 0.0;

    for (int i = 0; i < iter; i++) {
        clear_matrix(dim, C);

        clock_gettime(CLOCK_MONOTONIC, &start_t);

        mat_mul_rec(dim, N, (const int32_t(*)[dim])A, 0, 0, (const int32_t(*)[dim])B, 0,
                    0, (int32_t(*)[dim])C, 0, 0);

        clock_gettime(CLOCK_MONOTONIC, &end_t);

        time_elapsed += timespec_secs(&start_t, &end_t);
    }

    return time_elapsed / (double)iter;
}

double stras_bench(size_t dim, const int32_t A[dim][dim], const int32_t B[dim][dim],
                   int32_t C[dim][dim], int iter) {
    struct timespec start_t, end_t;

    double time_elapsed = 0.0;

    for (int i = 0; i < iter; i++) {
        clear_matrix(dim, C);

        clock_gettime(CLOCK_MONOTONIC, &start_t);

        strassen(dim, dim, A, B, C);

        clock_gettime(CLOCK_MONOTONIC, &end_t);

        time_elapsed += timespec_secs(&start_t, &end_t);
    }

    return time_elapsed / (double)iter;
}

void compareMatrices(size_t dim, int32_t A[dim][dim], int32_t B[dim][dim]) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            if (A[i][j] != B[i][j]) {
                fprintf(stderr, "Matrices are not equivalent\n");
                printMatrix(dim, A);
                printf("\n\n");
                printMatrix(dim, B);
                exit(EXIT_FAILURE);
            }
        }
    }

    printf("Matrix values are good\n");
}

void matrix_solve(size_t dim, const int32_t A[dim][dim], const int32_t B[dim][dim],
                  int32_t C[dim][dim]) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            C[i][j] = 0;
            for (size_t k = 0; k < dim; k++) {
                C[i][j] += A[i][k] * B[k][j];
            }
        }
    }
}

int main() {
    srand(time(NULL));
    const int Dimensions[] = {2, 4, 8, 16, 32, 64, 128, 256, 512, 1024};
    size_t    len          = sizeof(Dimensions) / sizeof(Dimensions[0]);
    /*
        for (size_t i = 0; i < 6; i++) {
            int dim = Dimensions[i];

            int32_t* A = init_matrix(dim);
            int32_t* B = init_matrix(dim);
            int32_t* C = init_matrix(dim);
            int32_t* D = init_matrix(dim);
            int32_t* E = init_matrix(dim);

            printf("Average time to multiply matrices of size %u x %u with %d
       iterations\n", dim, dim, ITERATIONS);

            fill_matrix(dim, (int32_t(*)[dim])A);
            fill_matrix(dim, (int32_t(*)[dim])B);

            const int32_t(*Am)[dim] = (const int32_t(*)[dim])A;
            const int32_t(*Bm)[dim] = (const int32_t(*)[dim])B;
            int32_t(*Cm)[dim]       = (int32_t(*)[dim])C;
            int32_t(*Dm)[dim]       = (int32_t(*)[dim])D;
            int32_t(*Em)[dim]       = (int32_t(*)[dim])E;

            double rec_time   = rec_bench(dim, dim, Am, Bm, Cm, ITERATIONS);
            double stras_time = stras_bench(dim, Am, Bm, Dm, ITERATIONS);

            matrix_solve(dim, Am, Bm, Em);

            printf("Solution is:\n");
            printMatrix(dim, Em);
            printf("Checking Recursive == Strassen\n");
            compareMatrices(dim, Cm, Dm);

            printf("Checking solution vs Rec\n");
            compareMatrices(dim, Em, Cm);

            printf("Checking Solution vs Strass\n");
            compareMatrices(dim, Em, Dm);

            free(A);
            free(B);
            free(C);
            free(D);
            free(E);
            printf("Recursive: %12.10f\n", rec_time);

            printf("Strassens: %12.10f\n\n", stras_time);
        }
    */
    int32_t A[4][4] = {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}};
    int32_t B[4][4] = {{1, 1, 1, 1}, {2, 2, 2, 2}, {3, 3, 3, 3}, {4, 4, 4, 4}};

    printf("A\n");
    printMatrix(4, A);
    printf("\nB\n");
    printMatrix(4, B);

    int32_t C[4][4] = {0};
    int32_t D[4][4] = {0};
    int32_t E[4][4] = {0};

    mat_mul_rec(4, 4, A, 0, 0, B, 0, 0, C, 0, 0);

    strassen(4, 4, A, B, D);

    matrix_solve(4, A, B, E);

    printf("Rec vs Stras\n");
    compareMatrices(4, C, D);

    printf("Rec vs Correct\n");
    compareMatrices(4, C, E);

    printf("Stras vs Correct\n");
    compareMatrices(4, D, E);

    return 0;
}
