#include <matrix.h>
#include <stdint.h>
#include <stdlib.h>

void fill_matrix(size_t dim, uint32_t M[dim][dim]) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            M[i][j] = rand() % (RAND_CAP + 1);
        }
    }
}

uint32_t* init_matrix(size_t dim) {
    uint32_t* M = calloc(dim * dim, sizeof(uint32_t));

    return M;
}

void clear_matrix(size_t dim, uint32_t M[dim][dim]) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            M[i][j] = 0;
        }
    }
}

void free_matrix(uint32_t** M, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        free(M[i]);
    }

    free(M);
}

void print_matrix(uint32_t** M, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        printf("[ ");
        for (size_t j = 0; j < dim - 1; j++) {
            printf("%11d\t", M[i][j]);
        }

        printf("%11d ]\n", M[i][dim - 1]);
    }
}

void mat_mul_rec(size_t dim, uint32_t A[dim][dim], size_t row_A, size_t col_A,
                 uint32_t B[dim][dim], size_t row_B, size_t col_B, uint32_t C[dim][dim],
                 size_t row_C, size_t col_C) {
    if (dim == 1) {
        C[row_C][col_C] += A[row_A][col_A] * B[row_B][col_B];
        return;
    }

    size_t partition = dim / 2;

    // C11 = A11 * B 11
    mat_mul_rec(partition, A, row_A, col_A, B, row_B, col_B, C, row_C, col_C);

    // C12 = A11 * B12
    mat_mul_rec(partition, A, row_A, col_A, B, row_B, col_B + partition, C, row_C,
                col_C + partition);

    // C21 = A21 * B11
    mat_mul_rec(partition, A, row_A + partition, col_A, B, row_B, col_B, C,
                row_C + partition, col_C);

    // C22 = A21 * B12
    mat_mul_rec(partition, A, row_A + partition, col_A, B, row_B, col_B + partition, C,
                row_C + partition, col_C + partition);

    // C11 = A12 * B22
    mat_mul_rec(partition, A, row_A, col_A + partition, B, row_B + partition, col_B, C,
                row_C, col_C);

    // C12 = A12 * B22
    mat_mul_rec(partition, A, row_A, col_A + partition, B, row_B + partition,
                col_B + partition, C, row_C, col_C + partition);

    // C21 = A22 * B21
    mat_mul_rec(partition, A, row_A + partition, col_A + partition, B, row_B + partition,
                col_B, C, row_C + partition, col_C);

    // C22 = A22 * B22
    mat_mul_rec(partition, A, row_A + partition, col_A + partition, B, row_B + partition,
                col_B + partition, C, row_C + partition, col_C + partition);
}

void strassen(size_t dim, const uint32_t A[dim][dim], size_t row_A, size_t col_A,
              const uint32_t B[dim][dim], size_t row_B, size_t col_B,
              uint32_t C[dim][dim], size_t row_C, size_t col_C) {
    if (dim == 1) {
        C[row_C][col_C] += A[row_A][col_A] * B[row_B][col_B];
        return;
    }

    size_t partition = dim / 2;

    uint32_t S1[partition][partition];
    uint32_t S2[partition][partition];
    uint32_t S3[partition][partition];
    uint32_t S4[partition][partition];
    uint32_t S5[partition][partition];
    uint32_t S6[partition][partition];
    uint32_t S7[partition][partition];
    uint32_t S8[partition][partition];
    uint32_t S9[partition][partition];
    uint32_t S10[partition][partition];

    for (size_t i = 0; i < partition; i++) {
        for (size_t j = 0; j < partition; j++) {
            S1[i][j] = B[row_B + i][col_B + partition + j] -
                       B[row_B + partition + i][col_B + partition + j];
            S2[i][j] = A[row_A + i][col_A + j] + A[row_A + i][col_A + partition + j];
            S3[i][j] = A[row_A + partition + i][col_A + j] +
                       A[row_A + partition + i][col_A + partition + j];
            S4[i][j] = B[row_B + partition + i][col_B + j] - B[row_B + i][col_B + j];
            S5[i][j] =
                A[row_A + i][col_A + j] + A[row_A + partition + i][col_A + partition + j];
            S6[i][j] =
                B[row_B + i][col_B + j] + B[row_B + partition + i][col_B + partition + j];
            S7[i][j] = A[row_A + i][col_A + partition + j] -
                       A[row_A + partition + i][col_A + partition + j];
            S8[i][j] = B[row_B + partition + i][col_B + j] +
                       B[row_B + partition + i][col_B + partition + j];
            S9[i][j]  = A[row_A + i][col_A + j] - A[row_A + partition + i][col_A + j];
            S10[i][j] = B[row_B + i][col_B + j] + B[row_B + i][col_B + partition + j];
        }
    }

    uint32_t P1[partition][partition];
    uint32_t P2[partition][partition];
    uint32_t P3[partition][partition];
    uint32_t P4[partition][partition];
    uint32_t P5[partition][partition];
    uint32_t P6[partition][partition];
    uint32_t P7[partition][partition];

    strassen(partition, A, row_A, col_A, S1, 0, 0, P1, 0, 0);
    strassen(partition, S2, 0, 0, B, row_B + partition, col_B + partition, P2, 0, 0);
    strassen(partition, S3, 0, 0, B, row_B, col_B, P3, 0, 0);
    strassen(partition, A, row_A + partition, col_A + partition, S4, 0, 0, P4, 0, 0);
    strassen(partition, S5, 0, 0, S6, 0, 0, P5, 0, 0);
    strassen(partition, S7, 0, 0, S8, 0, 0, P6, 0, 0);
    strassen(partition, S9, 0, 0, S10, 0, 0, P7, 0, 0);
    /*
    strassen(S2, 0, 0, B, row_B + partition, col_B + partition, P2, 0, 0, partition);
    strassen(S3, 0, 0, B, row_B, col_B, P3, 0, 0, partition);
    strassen(A, row_A + partition, col_A + partition, S4, 0, 0, P4, 0, 0, partition);
    strassen(S5, 0, 0, S6, 0, 0, P5, 0, 0, partition);
    strassen(S7, 0, 0, S8, 0, 0, P6, 0, 0, partition);
    strassen(S9, 0, 0, S10, 0, 0, P7, 0, 0, partition);
*/
    for (size_t i = 0; i < partition; i++) {
        for (size_t j = 0; j < partition; j++) {
            C[row_C + i][col_C + j] += P5[i][j] + P4[i][j] - P2[i][j] + P6[i][j];
            C[row_C + i][col_C + partition + j] += P1[i][j] + P2[i][j];
            C[row_C + partition + i][col_C + j] += P3[i][j] + P4[i][j];
            C[row_C + partition + i][col_C + partition + j] +=
                P5[i][j] + P1[i][j] - P3[i][j] - P7[i][j];
        }
    }
}
