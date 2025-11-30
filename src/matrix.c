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

void mat_add(size_t dim, int32_t A[dim][dim], int32_t B[dim][dim], int32_t C[dim][dim]) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            C[i][j] = A[i][j] + B[i][j];
        }
    }
}

void mat_sub(size_t dim, int32_t A[dim][dim], int32_t B[dim][dim], int32_t C[dim][dim]) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            C[i][j] = A[i][j] - B[i][j];
        }
    }
}

void strassen_rec(size_t dim, size_t N, const int32_t A[N][N], size_t row_A, size_t col_A,
                  const int32_t B[N][N], size_t row_B, size_t col_B, int32_t C[N][N],
                  size_t row_C, size_t col_C, StrassComp* SC) {
    if (dim == 1) {
        C[row_C][col_C] += A[row_A][col_A] * B[row_B][col_B];
        return;
    }

    size_t partition = dim / 2;

    int32_t(*S1)[partition]  = (int32_t(*)[partition])SC->S1;
    int32_t(*S2)[partition]  = (int32_t(*)[partition])SC->S2;
    int32_t(*S3)[partition]  = (int32_t(*)[partition])SC->S3;
    int32_t(*S4)[partition]  = (int32_t(*)[partition])SC->S4;
    int32_t(*S5)[partition]  = (int32_t(*)[partition])SC->S5;
    int32_t(*S6)[partition]  = (int32_t(*)[partition])SC->S6;
    int32_t(*S7)[partition]  = (int32_t(*)[partition])SC->S7;
    int32_t(*S8)[partition]  = (int32_t(*)[partition])SC->S8;
    int32_t(*S9)[partition]  = (int32_t(*)[partition])SC->S9;
    int32_t(*S10)[partition] = (int32_t(*)[partition])SC->S10;

    int32_t(*P1)[partition] = (int32_t(*)[partition])SC->P1;
    int32_t(*P2)[partition] = (int32_t(*)[partition])SC->P2;
    int32_t(*P3)[partition] = (int32_t(*)[partition])SC->P3;
    int32_t(*P4)[partition] = (int32_t(*)[partition])SC->P4;
    int32_t(*P5)[partition] = (int32_t(*)[partition])SC->P5;
    int32_t(*P6)[partition] = (int32_t(*)[partition])SC->P6;
    int32_t(*P7)[partition] = (int32_t(*)[partition])SC->P7;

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

    strassen_rec(partition, partition, A, row_A, col_A, S1, 0, 0, P1, 0, 0, SC);
    printf("P1:\n");
    printMatrix(partition, P1);

    strassen_rec(partition, partition, S2, 0, 0, B, row_B + partition, col_B + partition,
                 P2, 0, 0, SC);
    printf("P2:\n");
    printMatrix(partition, P2);

    strassen_rec(partition, partition, S3, 0, 0, B, row_B, col_B, P3, 0, 0, SC);
    printf("P3:\n");
    printMatrix(partition, P3);

    strassen_rec(partition, partition, A, row_A + partition, col_A + partition, S4, 0, 0,
                 P4, 0, 0, SC);
    printf("P4:\n");
    printMatrix(partition, P4);

    strassen_rec(partition, partition, S5, 0, 0, S6, 0, 0, P5, 0, 0, SC);
    printf("P5:\n");
    printMatrix(partition, P5);

    strassen_rec(partition, partition, S7, 0, 0, S8, 0, 0, P6, 0, 0, SC);
    printf("P6:\n");
    printMatrix(partition, P6);

    strassen_rec(partition, partition, S9, 0, 0, S10, 0, 0, P7, 0, 0, SC);
    printf("P7:\n");
    printMatrix(partition, P7);

    for (size_t i = 0; i < partition; i++) {
        for (size_t j = 0; j < partition; j++) {
            C[row_C + i][col_C + j] += P5[i][j] + P4[i][j] - P2[i][j] + P6[i][j];
            C[row_C + i][col_C + partition + j] += P1[i][j] + P2[i][j];
            C[row_C + partition + i][col_C + j] += P3[i][j] + P4[i][j];
            C[row_C + partition + i][col_C + partition + j] +=
                P5[i][j] + P1[i][j] - P3[i][j] - P7[i][j];
        }
    }

    printf("\n----DONE-----\n\n");
    printf("C\n");
    printMatrix(dim, C);
}

void strassen(size_t dim, size_t N, const int32_t A[N][N], const int32_t B[N][N],
              int32_t C[N][N]) {

    StrassComp helper;
    size_t     partition = dim / 2;
    helper.dim           = partition;

    helper.S1  = init_matrix(partition);
    helper.S2  = init_matrix(partition);
    helper.S3  = init_matrix(partition);
    helper.S4  = init_matrix(partition);
    helper.S5  = init_matrix(partition);
    helper.S6  = init_matrix(partition);
    helper.S7  = init_matrix(partition);
    helper.S8  = init_matrix(partition);
    helper.S9  = init_matrix(partition);
    helper.S10 = init_matrix(partition);

    helper.P1 = init_matrix(partition);
    helper.P2 = init_matrix(partition);
    helper.P3 = init_matrix(partition);
    helper.P4 = init_matrix(partition);
    helper.P5 = init_matrix(partition);
    helper.P6 = init_matrix(partition);
    helper.P7 = init_matrix(partition);

    strassen_rec(dim, dim, A, 0, 0, B, 0, 0, C, 0, 0, &helper);

    free(helper.S1);
    free(helper.S2);
    free(helper.S3);
    free(helper.S4);
    free(helper.S5);
    free(helper.S6);
    free(helper.S7);
    free(helper.S8);
    free(helper.S9);
    free(helper.S10);
    free(helper.P1);
    free(helper.P2);
    free(helper.P3);
    free(helper.P4);
    free(helper.P5);
    free(helper.P6);
    free(helper.P7);
}
