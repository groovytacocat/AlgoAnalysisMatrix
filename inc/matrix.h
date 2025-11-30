#include <stddef.h>
#include <stdint.h>

#define RAND_CAP 2896

typedef struct {
    size_t dim;

    int32_t* S1;
    int32_t* S2;
    int32_t* S3;
    int32_t* S4;
    int32_t* S5;
    int32_t* S6;
    int32_t* S7;
    int32_t* S8;
    int32_t* S9;
    int32_t* S10;

    int32_t* P1;
    int32_t* P2;
    int32_t* P3;
    int32_t* P4;
    int32_t* P5;
    int32_t* P6;
    int32_t* P7;
} StrassComp;

// BEGIN PROTO
void     printMatrix(size_t dim, const int32_t M[dim][dim]);
void     fill_matrix(size_t dim, int32_t M[dim][dim]);
int32_t* init_matrix(size_t dim);
void     clear_matrix(size_t dim, int32_t M[dim][dim]);
void mat_mul_rec(size_t dim, size_t N, const int32_t A[N][N], size_t row_A, size_t col_A,
                 const int32_t B[N][N], size_t row_B, size_t col_B, int32_t C[N][N],
                 size_t row_C, size_t col_C);
void strassen_rec(size_t dim, size_t N, const int32_t A[N][N], size_t row_A, size_t col_A,
                  const int32_t B[N][N], size_t row_B, size_t col_B, int32_t C[N][N],
                  size_t row_C, size_t col_C, StrassComp* SC);
void strassen(size_t dim, size_t N, const int32_t A[N][N], const int32_t B[N][N],
              int32_t C[N][N]);
// END PROTO
