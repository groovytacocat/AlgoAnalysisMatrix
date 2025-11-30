#include <random>
#include <iostream>
#include "matrix.h"

using namespace std;

int STRAS_CAP = 64;

void printMatrix(Matrix M, int dim);
void add(Matrix& A, int rowA, int colA, Matrix& B, int rowB, int colB, Matrix& C,
         int rowC, int colC, int dim);
void sub(Matrix& A, int rowA, int colA, Matrix& B, int rowB, int colB, Matrix& C,
         int rowC, int colC, int dim);
void mat_mul_rec(Matrix& A, Matrix& B, Matrix& C, int dim);
void mat_mul_inner(Matrix& A, int rowA, int colA, Matrix& B, int rowB, int colB,
                   Matrix& C, int rowC, int colC, int dim);
void naive(Matrix& A, Matrix& B, Matrix& C, int dim);
void strassen(Matrix& A, Matrix& B, Matrix& C, int dim);
void strassen_rec(Matrix& A, int rowA, int colA, Matrix& B, int rowB, int colB, Matrix& C,
                  int rowC, int colC, int dim);
void fill_matrix(Matrix& M, int dim);

void printMatrix(Matrix M, int dim) {
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            cout << M[i][j] << " ";
        }
        cout << endl;
    }
    cout << endl;
}

void add(Matrix& A, int rowA, int colA, Matrix& B, int rowB, int colB, Matrix& C,
         int rowC, int colC, int dim) {
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            C[i + rowC][j + colC] = A[i + rowA][j + colA] + B[i + rowB][j + colB];
        }
    }
}

void sub(Matrix& A, int rowA, int colA, Matrix& B, int rowB, int colB, Matrix& C,
         int rowC, int colC, int dim) {
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            C[i + rowC][j + colC] = A[i + rowA][j + colA] - B[i + rowB][j + colB];
        }
    }
}

void mat_mul_rec(Matrix& A, Matrix& B, Matrix& C, int dim) {

    mat_mul_inner(A, 0, 0, B, 0, 0, C, 0, 0, dim);
}

void mat_mul_inner(Matrix& A, int rowA, int colA, Matrix& B, int rowB, int colB,
                   Matrix& C, int rowC, int colC, int dim) {
    if (dim == 1) {
        C[rowC][colC] += A[rowA][colA] * B[rowB][colB];
        return;
    }

    int part = dim / 2;
    // C11 = A11 * B11
    mat_mul_inner(A, rowA, colA, B, rowB, colB, C, rowC, colC, part);

    // C12 = A11 * B12
    mat_mul_inner(A, rowA, colA, B, rowB, colB + part, C, rowC, colC + part, part);

    // C21 = A21 * B11
    mat_mul_inner(A, rowA + part, colA, B, rowB, colB, C, rowC + part, colC, part);

    // C22 = A21 * B12
    mat_mul_inner(A, rowA + part, colA, B, rowB, colB + part, C, rowC + part, colC + part,
                  part);

    // C11 = A12 * B21
    mat_mul_inner(A, rowA, colA + part, B, rowB + part, colB, C, rowC, colC, part);

    // C12 = A12 * B22
    mat_mul_inner(A, rowA, colA + part, B, rowB + part, colB + part, C, rowC, colC + part,
                  part);

    // C21 = A22 * B21
    mat_mul_inner(A, rowA + part, colA + part, B, rowB + part, colB, C, rowC + part, colC,
                  part);

    // C22 = A22 * B22
    mat_mul_inner(A, rowA + part, colA + part, B, rowB + part, colB + part, C,
                  rowC + part, colC + part, part);
}

void naive(Matrix& A, Matrix& B, Matrix& C, int dim) {
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            for (int k = 0; k < dim; k++) {
                C[i][j] += A[i][k] * B[k][j];
            }
        }
    }
}

void strassen_rec(Matrix& A, int rowA, int colA, Matrix& B, int rowB, int colB, Matrix& C,
                  int rowC, int colC, int dim) {
    if (dim <= STRAS_CAP) {
        naive(A, B, C, dim);
        return;
    }

    int         part = dim / 2;
    vector<int> inner(part);
    Matrix      S1(part, inner);
    Matrix      S2(part, inner);
    Matrix      S3(part, inner);
    Matrix      S4(part, inner);
    Matrix      S5(part, inner);
    Matrix      S6(part, inner);
    Matrix      S7(part, inner);
    Matrix      S8(part, inner);
    Matrix      S9(part, inner);
    Matrix      S10(part, inner);
    Matrix      P1(part, inner);
    Matrix      P2(part, inner);
    Matrix      P3(part, inner);
    Matrix      P4(part, inner);
    Matrix      P5(part, inner);
    Matrix      P6(part, inner);
    Matrix      P7(part, inner);

    // S1 = B12 - B22
    sub(B, rowB, colB + part, B, rowB + part, colB + part, S1, 0, 0, part);

    // S2 = A11 + A12
    add(A, rowA, colA, A, rowA, colA + part, S2, 0, 0, part);

    // S3 = A21 + A22
    add(A, rowA + part, colA, A, rowA + part, colA + part, S3, 0, 0, part);

    // S4 = B21 - B11
    sub(B, rowB + part, colB, B, rowB, colB, S4, 0, 0, part);

    // S5 = A11 + A22
    add(A, rowA, colA, A, rowA + part, colA + part, S5, 0, 0, part);

    // S6 = B11 + B22
    add(B, rowB, colB, B, rowB + part, colB + part, S6, 0, 0, part);

    // S7 = A12 - A22
    sub(A, rowA, colA + part, A, rowA + part, colA + part, S7, 0, 0, part);

    // S8 = B21 + B22
    add(B, rowB + part, colB, B, rowB + part, colB + part, S8, 0, 0, part);

    // S9 = A11 - A21
    sub(A, rowA, colA, A, rowA + part, colA, S9, 0, 0, part);

    // S10 = B11 + B12
    add(B, rowB, colB, B, rowB, colB + part, S10, 0, 0, part);

    // P1 = A11 * S1
    strassen_rec(A, rowA, colA, S1, 0, 0, P1, 0, 0, part);

    // P2 = S2 * B22
    strassen_rec(S2, 0, 0, B, rowB + part, colB + part, P2, 0, 0, part);

    // P3 = S3 * B11
    strassen_rec(S3, 0, 0, B, rowB, colB, P3, 0, 0, part);

    // P4 = A22 * S4
    strassen_rec(A, rowA + part, colA + part, S4, 0, 0, P4, 0, 0, part);

    // P5 = S5 * S6
    strassen_rec(S5, 0, 0, S6, 0, 0, P5, 0, 0, part);

    // P6 = S7 * S8
    strassen_rec(S7, 0, 0, S8, 0, 0, P6, 0, 0, part);

    // P7 = S9 * S10
    strassen_rec(S9, 0, 0, S10, 0, 0, P7, 0, 0, part);

    for (int i = 0; i < part; i++) {
        for (int j = 0; j < part; j++) {
            C[rowC + i][colC + j] += P5[i][j] + P4[i][j] - P2[i][j] + P6[i][j];
            C[rowC + i][colC + j + part] += P1[i][j] + P2[i][j];
            C[rowC + i + part][colC + j] += P3[i][j] + P4[i][j];
            C[rowC + i + part][colC + j + part] +=
                P5[i][j] + P1[i][j] - P3[i][j] - P7[i][j];
        }
    }
}

void strassen(Matrix& A, Matrix& B, Matrix& C, int dim) {
    strassen_rec(A, 0, 0, B, 0, 0, C, 0, 0, dim);
}

void fill_matrix(Matrix& M, int dim) {
    random_device              rd;
    mt19937                    gen(rd());
    uniform_int_distribution<> dis(0, 2500);
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            M[i][j] = dis(gen);
        }
    }
}
