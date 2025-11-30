#include <stddef.h>
#include <stdint.h>

#define RAND_CAP 2896

// BEGIN PROTO
void     printMatrix(size_t dim, const int32_t M[dim][dim]);
void     fill_matrix(size_t dim, int32_t M[dim][dim]);
int32_t* init_matrix(size_t dim);
void     clear_matrix(size_t dim, int32_t M[dim][dim]);
void mat_mul_rec(size_t dim, size_t N, const int32_t A[N][N], size_t row_A, size_t col_A,
                 const int32_t B[N][N], size_t row_B, size_t col_B, int32_t C[N][N],
                 size_t row_C, size_t col_C);
void strassen_rec(size_t dim, const int32_t* A, size_t stride_A, const int32_t* B,
                  size_t stride_B, int32_t* C, size_t stride_C);
// END PROTO
