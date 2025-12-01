#include <stddef.h>
#include <stdint.h>

#define RAND_CAP 2896

// BEGIN PROTO
int32_t** init_matrix(size_t dim);
void      free_matrix(int32_t** M, size_t dim);
void      printMatrix(const int32_t** M, size_t dim);
void      fill_matrix(int32_t** M, size_t dim);
void      clear_matrix(int32_t** M, size_t dim);
void      compareMatrices(const int32_t** A, const int32_t** B, size_t dim);
void      mat_mul_rec(const int32_t** A, size_t row_A, size_t col_A, const int32_t** B,
                      size_t row_B, size_t col_B, int32_t** C, size_t row_C, size_t col_C,
                      size_t dim);
void      mat_mul(const int32_t** A, const int32_t** B, int32_t** C, size_t dim);
void      add(const int32_t** A, size_t rowA, size_t colA, const int32_t** B, size_t rowB,
              size_t colB, int32_t** C, size_t rowC, size_t colC, size_t dim);
void      sub(const int32_t** A, size_t rowA, size_t colA, const int32_t** B, size_t rowB,
              size_t colB, int32_t** C, size_t rowC, size_t colC, size_t dim);
void naive(const int32_t** A, size_t rowA, size_t colA, const int32_t** B, size_t rowB,
           size_t colB, int32_t** C, size_t rowC, size_t colC, size_t dim);
void strassen_rec(const int32_t** A, size_t rowA, size_t colA, const int32_t** B,
                  size_t rowB, size_t colB, int32_t** C, size_t rowC, size_t colC,
                  size_t dim);
void strassen(const int32_t** A, const int32_t** B, int32_t** C, size_t dim);
// END PROTO
