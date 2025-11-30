#include <matrix.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>

void printMatrix(size_t dim, const int32_t M[dim][dim]) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            printf("%d ", M[i][j]);
        }
        printf("\n");
    }
    printf("\n\n");
}

void fill_matrix(size_t dim, int32_t M[dim][dim]) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            M[i][j] = rand() % (RAND_CAP + 1);
        }
    }
}

int32_t* init_matrix(size_t dim) {
    return calloc(dim * dim, sizeof(int32_t));
}

void clear_matrix(size_t dim, int32_t M[dim][dim]) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            M[i][j] = 0;
        }
    }
}

void print_sub(size_t dim, const int32_t A[dim][dim], size_t row_A, size_t col_A) {
    size_t part = dim / 2;
    for (size_t i = 0; i < part; i++) {
        for (size_t j = 0; j < part; j++) {
            printf("%d ", A[row_A + i][col_A + j]);
        }
        printf("\n");
    }

    printf("\n\n");
}

void mat_mul_rec(size_t dim, size_t N, const int32_t A[N][N], size_t row_A, size_t col_A,
                 const int32_t B[N][N], size_t row_B, size_t col_B, int32_t C[N][N],
                 size_t row_C, size_t col_C) {

    if (dim == 1) {
        C[row_C][col_C] += A[row_A][col_A] * B[row_B][col_B];

        return;
    }

    size_t partition = dim / 2;

    // C11 = A11 * B11
    mat_mul_rec(partition, N, A, row_A, col_A, B, row_B, col_B, C, row_C, col_C);

    // C12 = A11 * B12
    mat_mul_rec(partition, N, A, row_A, col_A, B, row_B, col_B + partition, C, row_C,
                col_C + partition);

    // C21 = A21 * B11
    mat_mul_rec(partition, N, A, row_A + partition, col_A, B, row_B, col_B, C,
                row_C + partition, col_C);

    // C22 = A21 * B12
    mat_mul_rec(partition, N, A, row_A + partition, col_A, B, row_B, col_B + partition, C,
                row_C + partition, col_C + partition);

    // C11 = A12 * B21
    mat_mul_rec(partition, N, A, row_A, col_A + partition, B, row_B + partition, col_B, C,
                row_C, col_C);

    // C12 = A12 * B22
    mat_mul_rec(partition, N, A, row_A, col_A + partition, B, row_B + partition,
                col_B + partition, C, row_C, col_C + partition);

    // C21 = A22 * B21
    mat_mul_rec(partition, N, A, row_A + partition, col_A + partition, B,
                row_B + partition, col_B, C, row_C + partition, col_C);

    // C22 = A22 * B22
    mat_mul_rec(partition, N, A, row_A + partition, col_A + partition, B,
                row_B + partition, col_B + partition, C, row_C + partition,
                col_C + partition);
}

// Add matrices: C = A + B
void mat_add(size_t dim, const int32_t* A, size_t stride_A, const int32_t* B,
             size_t stride_B, int32_t* C, size_t stride_C) {
    for (size_t i = 0; i < dim; i++)
        for (size_t j = 0; j < dim; j++)
            C[i * stride_C + j] = A[i * stride_A + j] + B[i * stride_B + j];
}

// Subtract matrices: C = A - B
void mat_sub(size_t dim, const int32_t* A, size_t stride_A, const int32_t* B,
             size_t stride_B, int32_t* C, size_t stride_C) {
    for (size_t i = 0; i < dim; i++)
        for (size_t j = 0; j < dim; j++)
            C[i * stride_C + j] = A[i * stride_A + j] - B[i * stride_B + j];
}

// Recursive Strassen multiplication
void strassen_rec(size_t dim, const int32_t* A, size_t stride_A, const int32_t* B,
                  size_t stride_B, int32_t* C, size_t stride_C) {

    if (dim == 1) {
        C[0] = A[0] * B[0];
        return;
    }

    size_t p    = dim / 2;
    size_t size = p * p;

    // Allocate S1..S10 and P1..P7
    int32_t* S1  = calloc(size, sizeof(int32_t));
    int32_t* S2  = calloc(size, sizeof(int32_t));
    int32_t* S3  = calloc(size, sizeof(int32_t));
    int32_t* S4  = calloc(size, sizeof(int32_t));
    int32_t* S5  = calloc(size, sizeof(int32_t));
    int32_t* S6  = calloc(size, sizeof(int32_t));
    int32_t* S7  = calloc(size, sizeof(int32_t));
    int32_t* S8  = calloc(size, sizeof(int32_t));
    int32_t* S9  = calloc(size, sizeof(int32_t));
    int32_t* S10 = calloc(size, sizeof(int32_t));

    int32_t* P1 = calloc(size, sizeof(int32_t));
    int32_t* P2 = calloc(size, sizeof(int32_t));
    int32_t* P3 = calloc(size, sizeof(int32_t));
    int32_t* P4 = calloc(size, sizeof(int32_t));
    int32_t* P5 = calloc(size, sizeof(int32_t));
    int32_t* P6 = calloc(size, sizeof(int32_t));
    int32_t* P7 = calloc(size, sizeof(int32_t));

    // Fill S matrices
    for (size_t i = 0; i < p; i++) {
        for (size_t j = 0; j < p; j++) {
            S1[i * p + j]  = B[i * stride_B + (j + p)] - B[(i + p) * stride_B + (j + p)];
            S2[i * p + j]  = A[i * stride_A + j] + A[i * stride_A + (j + p)];
            S3[i * p + j]  = A[(i + p) * stride_A + j] + A[(i + p) * stride_A + (j + p)];
            S4[i * p + j]  = B[(i + p) * stride_B + j] - B[i * stride_B + j];
            S5[i * p + j]  = A[i * stride_A + j] + A[(i + p) * stride_A + (j + p)];
            S6[i * p + j]  = B[i * stride_B + j] + B[(i + p) * stride_B + (j + p)];
            S7[i * p + j]  = A[i * stride_A + (j + p)] - A[(i + p) * stride_A + (j + p)];
            S8[i * p + j]  = B[(i + p) * stride_B + j] + B[(i + p) * stride_B + (j + p)];
            S9[i * p + j]  = A[i * stride_A + j] - A[(i + p) * stride_A + j];
            S10[i * p + j] = B[i * stride_B + j] + B[i * stride_B + (j + p)];
        }
    }

    // Recursive multiplications
    strassen_rec(p, A, stride_A, S1, p, P1, p);
    strassen_rec(p, S2, p, B + p * stride_B + p, stride_B, P2, p);
    strassen_rec(p, S3, p, B, stride_B, P3, p);
    strassen_rec(p, A + p * stride_A + p, stride_A, S4, p, P4, p);
    strassen_rec(p, S5, p, S6, p, P5, p);
    strassen_rec(p, S7, p, S8, p, P6, p);
    strassen_rec(p, S9, p, S10, p, P7, p);

    // Combine P matrices into C
    for (size_t i = 0; i < p; i++) {
        for (size_t j = 0; j < p; j++) {
            C[i * stride_C + j] =
                P5[i * p + j] + P4[i * p + j] - P2[i * p + j] + P6[i * p + j];
            C[i * stride_C + (j + p)] = P1[i * p + j] + P2[i * p + j];
            C[(i + p) * stride_C + j] = P3[i * p + j] + P4[i * p + j];
            C[(i + p) * stride_C + (j + p)] =
                P5[i * p + j] + P1[i * p + j] - P3[i * p + j] - P7[i * p + j];
        }
    }

    // Free dynamically allocated matrices
    free(S1);
    free(S2);
    free(S3);
    free(S4);
    free(S5);
    free(S6);
    free(S7);
    free(S8);
    free(S9);
    free(S10);
    free(P1);
    free(P2);
    free(P3);
    free(P4);
    free(P5);
    free(P6);
    free(P7);
}
