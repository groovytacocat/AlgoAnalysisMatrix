#include <matrix.h>

void fill_matrix(int32_t** M, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            M[i][j] = rand();
        }
    }
}

int32_t** init_matrix(size_t dim) {
    int32_t** M = (int32_t**)calloc(dim, sizeof(int32_t*));

    for (size_t i = 0; i < dim; i++) {
        M[i] = (int32_t*)calloc(dim, sizeof(int32_t));
    }

    return M;
}

void free_matrix(int32_t** M, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        free(M[i]);
    }

    free(M);
}

void print_matrix(int32_t** M, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        printf("[ ");
        for (size_t j = 0; j < dim - 1; j++) {
            printf("%11d\t", M[i][j]);
        }

        printf("%11d ]\n", M[i][dim - 1]);
    }
}

void mat_mul_rec(int32_t** A, size_t row_A, size_t col_A, int32_t** B, size_t row_B,
                 size_t col_B, int32_t** C, size_t row_C, size_t col_C, size_t dim) {
    if (dim == 1) {
        C[row_C][col_C] += A[row_A][col_C] * B[row_B][col_B];
        return;
    }

    size_t partition = dim / 2;

    // C11 = A11 * B 11
    mat_mul_rec(A, row_A, col_A, B, row_B, col_B, C, row_C, col_C, partition);

    // C12 = A11 * B12
    mat_mul_rec(A, row_A, col_A, B, row_B, col_B + partition, C, row_C, col_C + partition,
                partition);

    // C21 = A21 * B11
    mat_mul_rec(A, row_A + partition, col_A, B, row_B, col_B, C, row_C + partition, col_C,
                partition);

    // C22 = A21 * B12
    mat_mul_rec(A, row_A + partition, col_A, B, row_B, col_B + partition, C,
                row_C + partition, col_C + partition, partition);

    // C11 = A12 * B22
    mat_mul_rec(A, row_A, col_A + partition, B, row_B + partition, col_B, C, row_C, col_C,
                partition);

    // C12 = A12 * B22
    mat_mul_rec(A, row_A, col_A + partition, B, row_B + partition, col_B + partition, C,
                row_C, col_C + partition, partition);

    // C21 = A22 * B21
    mat_mul_rec(A, row_A + partition, col_A + partition, B, row_B + partition, col_B, C,
                row_C + partition, col_C, partition);

    // C22 = A22 * B22
    mat_mul_rec(A, row_A + partition, col_A + partition, B, row_B + partition,
                col_B + partition, C, row_C + partition, col_C + partition, partition);
}
