#include <matrix.h>

void fill_matrix(uint32_t** M, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            M[i][j] = rand() % (RAND_CAP + 1);
        }
    }
}

uint32_t** init_matrix(size_t dim) {
    uint32_t** M = calloc(dim, sizeof(uint32_t*));

    for (size_t i = 0; i < dim; i++) {
        M[i] = calloc(dim, sizeof(uint32_t));
    }

    return M;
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

void mat_mul_rec(uint32_t** A, size_t row_A, size_t col_A, uint32_t** B, size_t row_B,
                 size_t col_B, uint32_t** C, size_t row_C, size_t col_C, size_t dim) {
    if (dim == 1) {
        C[row_C][col_C] += A[row_A][col_A] * B[row_B][col_B];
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

void strassen(uint32_t** A, size_t row_A, size_t col_A, uint32_t** B, size_t row_B,
              size_t col_B, uint32_t** C, size_t row_C, size_t col_C, size_t dim) {
    if (dim == 1) {
        C[row_C][col_C] += A[row_A][col_A] * B[row_B][col_B];
        return;
    }

    size_t partition = dim / 2;

    uint32_t** S1  = malloc(partition * sizeof(uint32_t*));
    uint32_t** S2  = malloc(partition * sizeof(uint32_t*));
    uint32_t** S3  = malloc(partition * sizeof(uint32_t*));
    uint32_t** S4  = malloc(partition * sizeof(uint32_t*));
    uint32_t** S5  = malloc(partition * sizeof(uint32_t*));
    uint32_t** S6  = malloc(partition * sizeof(uint32_t*));
    uint32_t** S7  = malloc(partition * sizeof(uint32_t*));
    uint32_t** S8  = malloc(partition * sizeof(uint32_t*));
    uint32_t** S9  = malloc(partition * sizeof(uint32_t*));
    uint32_t** S10 = malloc(partition * sizeof(uint32_t*));

    for (size_t i = 0; i < partition; i++) {
        S1[i]  = malloc(partition * sizeof(uint32_t));
        S2[i]  = malloc(partition * sizeof(uint32_t));
        S3[i]  = malloc(partition * sizeof(uint32_t));
        S4[i]  = malloc(partition * sizeof(uint32_t));
        S5[i]  = malloc(partition * sizeof(uint32_t));
        S6[i]  = malloc(partition * sizeof(uint32_t));
        S7[i]  = malloc(partition * sizeof(uint32_t));
        S8[i]  = malloc(partition * sizeof(uint32_t));
        S9[i]  = malloc(partition * sizeof(uint32_t));
        S10[i] = malloc(partition * sizeof(uint32_t));
    }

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

    uint32_t** P1 = calloc(partition, sizeof(uint32_t*));
    uint32_t** P2 = calloc(partition, sizeof(uint32_t*));
    uint32_t** P3 = calloc(partition, sizeof(uint32_t*));
    uint32_t** P4 = calloc(partition, sizeof(uint32_t*));
    uint32_t** P5 = calloc(partition, sizeof(uint32_t*));
    uint32_t** P6 = calloc(partition, sizeof(uint32_t*));
    uint32_t** P7 = calloc(partition, sizeof(uint32_t*));

    for (size_t i = 0; i < partition; i++) {
        P1[i] = calloc(partition, sizeof(uint32_t));
        P2[i] = calloc(partition, sizeof(uint32_t));
        P3[i] = calloc(partition, sizeof(uint32_t));
        P4[i] = calloc(partition, sizeof(uint32_t));
        P5[i] = calloc(partition, sizeof(uint32_t));
        P6[i] = calloc(partition, sizeof(uint32_t));
        P7[i] = calloc(partition, sizeof(uint32_t));
    }

    strassen(A, row_A, col_A, S1, 0, 0, P1, 0, 0, partition);
    strassen(S2, 0, 0, B, row_B + partition, col_B + partition, P2, 0, 0, partition);
    strassen(S3, 0, 0, B, row_B, col_B, P3, 0, 0, partition);
    strassen(A, row_A + partition, col_A + partition, S4, 0, 0, P4, 0, 0, partition);
    strassen(S5, 0, 0, S6, 0, 0, P5, 0, 0, partition);
    strassen(S7, 0, 0, S8, 0, 0, P6, 0, 0, partition);
    strassen(S9, 0, 0, S10, 0, 0, P7, 0, 0, partition);

    for (size_t i = 0; i < partition; i++) {
        for (size_t j = 0; j < partition; j++) {
            C[row_C + i][col_C + j] += P5[i][j] + P4[i][j] - P2[i][j] + P6[i][j];
            C[row_C + i][col_C + partition + j] += P1[i][j] + P2[i][j];
            C[row_C + partition + i][col_C + j] += P3[i][j] + P4[i][j];
            C[row_C + partition + i][col_C + partition + j] +=
                P5[i][j] + P1[i][j] - P3[i][j] - P7[i][j];
        }
    }

    free_matrix(P1, partition);
    free_matrix(P2, partition);
    free_matrix(P3, partition);
    free_matrix(P4, partition);
    free_matrix(P5, partition);
    free_matrix(P6, partition);
    free_matrix(P7, partition);
    free_matrix(S1, partition);
    free_matrix(S2, partition);
    free_matrix(S3, partition);
    free_matrix(S4, partition);
    free_matrix(S5, partition);
    free_matrix(S6, partition);
    free_matrix(S7, partition);
    free_matrix(S8, partition);
    free_matrix(S9, partition);
    free_matrix(S10, partition);
}
