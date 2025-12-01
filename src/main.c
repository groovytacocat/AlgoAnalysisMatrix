#include <stdlib.h>
#include <stdio.h>
#include <matrix.h>
#include <testing.h>

#define ITERATIONS 5

void print_usage(char* prog) {
    fprintf(stderr, "Usage: %s [-h] -n <matrix dimension>\n", prog);
    exit(EXIT_FAILURE);
}

int main() {
    srand(time(NULL));
    const int Dimensions[] = {2, 4, 8, 16, 32, 64, 128, 256, 512, 1024};
    size_t    len          = sizeof(Dimensions) / sizeof(Dimensions[0]);
    for (size_t i = 0; i < len; i++) {
        int dim = Dimensions[i];

        int32_t** A = init_matrix(dim);
        int32_t** B = init_matrix(dim);
        int32_t** C = init_matrix(dim);
        int32_t** D = init_matrix(dim);
        int32_t** E = init_matrix(dim);

        printf("Average time to multiply matrices of size %u x %u with %d iterations\n",
               dim, dim, ITERATIONS);

        fill_matrix(A, dim);
        fill_matrix(B, dim);

        naive((const int32_t**)A, 0, 0, (const int32_t**)B, 0, 0, E, 0, 0, dim);

        double rec_time = benchmark(mat_mul, (const int32_t**)A, (const int32_t**)B, C,
                                    dim, ITERATIONS);
        printf("Comparing Rec to Solution\n");
        compareMatrices((const int32_t**)C, (const int32_t**)E, dim);

        double stras_time = benchmark(strassen, (const int32_t**)A, (const int32_t**)B, D,
                                      dim, ITERATIONS);

        printf("Comparing Rec to Strass\n");
        compareMatrices((const int32_t**)C, (const int32_t**)D, dim);

        free(A);
        free(B);
        free(C);
        free(D);
        free(E);
        printf("Recursive: %12.10f\n", rec_time);

        printf("Strassens: %12.10f\n\n", stras_time);
    }

    return 0;
}
