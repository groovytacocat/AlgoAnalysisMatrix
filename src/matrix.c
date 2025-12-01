#include <matrix.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <stdlib.h>

int32_t** init_matrix(size_t dim) {
    int32_t** M = (int32_t**)calloc(dim, sizeof(int32_t*));
    if (!M) {
        fprintf(stderr, "Init Matrix Malloc Fail\n");
        exit(EXIT_FAILURE);
    }
    for (size_t i = 0; i < dim; i++) {
        M[i] = calloc(dim, sizeof(int32_t));
        if (!M[i]) {
            fprintf(stderr, "Init Matrix Calloc Fail\n");
            exit(EXIT_FAILURE);
        }
    }

    return M;
}

void free_matrix(int32_t** M, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        free(M[i]);
    }

    free(M);
}

void printMatrix(const int32_t** M, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            printf("%d ", M[i][j]);
        }
        printf("\n");
    }
    printf("\n\n");
}

void fill_matrix(int32_t** M, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            M[i][j] = rand() % (RAND_CAP + 1);
        }
    }
}

void clear_matrix(int32_t** M, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            M[i][j] = 0;
        }
    }
}

void compareMatrices(const int32_t** A, const int32_t** B, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            if (A[i][j] != B[i][j]) {
                fprintf(stderr,
                        "Matrices are not equivalent\nA[%lu][%lu]: %d\nB[%lu][%lu]: %d\n",
                        i, j, A[i][j], i, j, B[i][j]);
                exit(EXIT_FAILURE);
            }
        }
    }
}

void mat_mul_rec(const int32_t** A, size_t row_A, size_t col_A, const int32_t** B,
                 size_t row_B, size_t col_B, int32_t** C, size_t row_C, size_t col_C,
                 size_t dim) {

    if (dim == 1) {
        C[row_C][col_C] += A[row_A][col_A] * B[row_B][col_B];

        return;
    }

    size_t partition = dim / 2;

    // C11 = A11 * B11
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

    // C11 = A12 * B21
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

void mat_mul(const int32_t** A, const int32_t** B, int32_t** C, size_t dim) {
    mat_mul_rec(A, 0, 0, B, 0, 0, C, 0, 0, dim);
}

void add(const int32_t** A, size_t rowA, size_t colA, const int32_t** B, size_t rowB,
         size_t colB, int32_t** C, size_t rowC, size_t colC, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            C[rowC + i][colC + j] = A[rowA + i][colA + j] + B[rowB + i][colB + j];
        }
    }
}

void sub(const int32_t** A, size_t rowA, size_t colA, const int32_t** B, size_t rowB,
         size_t colB, int32_t** C, size_t rowC, size_t colC, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            C[rowC + i][colC + j] = A[rowA + i][colA + j] - B[rowB + i][colB + j];
        }
    }
}

void naive(const int32_t** A, size_t rowA, size_t colA, const int32_t** B, size_t rowB,
           size_t colB, int32_t** C, size_t rowC, size_t colC, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            int32_t x = 0;
            for (size_t k = 0; k < dim; k++) {
                x += A[rowA + i][colA + k] * B[rowB + k][colB + j];
            }
            C[rowC + i][colC + j] = x;
        }
    }
}

void strassen_rec(const int32_t** A, size_t rowA, size_t colA, const int32_t** B,
                  size_t rowB, size_t colB, int32_t** C, size_t rowC, size_t colC,
                  size_t dim) {
    if (dim <= 128) {
        naive(A, rowA, colA, B, rowB, colB, C, rowC, colC, dim);
        return;
    }

    size_t p = dim / 2;

    int32_t*** S = (int32_t***)malloc(10 * sizeof(int32_t**));
    if (!S) {
        fprintf(stderr, "Malloc S arrays fail\n");
        exit(EXIT_FAILURE);
    }
    for (int i = 0; i < 10; i++) {
        S[i] = init_matrix(p);
    }

    int32_t*** P = (int32_t***)malloc(7 * sizeof(int32_t**));
    if (!P) {
        fprintf(stderr, "Malloc P arrays fail\n");
        exit(EXIT_FAILURE);
    }
    for (int i = 0; i < 7; i++) {
        P[i] = init_matrix(p);
    }

    // S1 = B12 - B22
    sub(B, rowB, colB + p, B, rowB + p, colB + p, S[0], 0, 0, p);

    // S2 = A11 + A12
    add(A, rowA, colA, A, rowA, colA + p, S[1], 0, 0, p);

    // S3 = A21 + A22
    add(A, rowA + p, colA, A, rowA + p, colA + p, S[2], 0, 0, p);

    // S4 = B21 - B11
    sub(B, rowB + p, colB, B, rowB, colB, S[3], 0, 0, p);

    // S5 = A11 + A22
    add(A, rowA, colA, A, rowA + p, colA + p, S[4], 0, 0, p);

    // S6 = B11 + B22
    add(B, rowB, colB, B, rowB + p, colB + p, S[5], 0, 0, p);

    // S7 = A12 - A22
    sub(A, rowA, colA + p, A, rowA + p, colA + p, S[6], 0, 0, p);

    // S8 = B21 + B22
    add(B, rowB + p, colB, B, rowB + p, colB + p, S[7], 0, 0, p);

    // S9 = A11 - A21
    sub(A, rowA, colA, A, rowA + p, colA, S[8], 0, 0, p);

    // S10 = B11 + B12
    add(B, rowB, colB, B, rowB, colB + p, S[9], 0, 0, p);

    // P1 = A11 * S1
    strassen_rec(A, rowA, colA, (const int32_t**)S[0], 0, 0, P[0], 0, 0, p);

    // P2 = S2 * B22
    strassen_rec((const int32_t**)S[1], 0, 0, B, rowB + p, colB + p, P[1], 0, 0, p);

    // P3 = S3 * B11
    strassen_rec((const int32_t**)S[2], 0, 0, B, rowB, colB, P[2], 0, 0, p);

    // P4 = A22 * S4
    strassen_rec(A, rowA + p, colA + p, (const int32_t**)S[3], 0, 0, P[3], 0, 0, p);

    // P5 = S5 * S6
    strassen_rec((const int32_t**)S[4], 0, 0, (const int32_t**)S[5], 0, 0, P[4], 0, 0, p);

    // P6 = S7 * S8
    strassen_rec((const int32_t**)S[6], 0, 0, (const int32_t**)S[7], 0, 0, P[5], 0, 0, p);

    // P7 = S9 * 10
    strassen_rec((const int32_t**)S[8], 0, 0, (const int32_t**)S[9], 0, 0, P[6], 0, 0, p);

    // C submatrix combinations
    for (size_t i = 0; i < p; i++) {
        for (size_t j = 0; j < p; j++) {
            C[rowC + i][colC + j] += P[4][i][j] + P[3][i][j] - P[1][i][j] + P[5][i][j];
            C[rowC + i][colC + j + p] += P[0][i][j] + P[1][i][j];
            C[rowC + i + p][colC + j] += P[2][i][j] + P[3][i][j];
            C[rowC + i + p][colC + j + p] +=
                P[4][i][j] + P[0][i][j] - P[2][i][j] - P[6][i][j];
        }
    }

    for (int i = 0; i < 10; i++) {
        free_matrix(S[i], p);
    }
    free(S);

    for (int i = 0; i < 7; i++) {
        free_matrix(P[i], p);
    }
    free(P);
}

void strassen(const int32_t** A, const int32_t** B, int32_t** C, size_t dim) {
    strassen_rec(A, 0, 0, B, 0, 0, C, 0, 0, dim);
}
