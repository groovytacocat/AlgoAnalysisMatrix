#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>

#define RAND_CAP 32767

// BEGIN PROTO
void fill_matrix(int32_t** M, size_t dim);
int32_t** init_matrix(size_t dim);
void free_matrix(int32_t** M, size_t dim);
void print_matrix(int32_t** M, size_t dim);
void mat_mul_rec(int32_t** A, size_t row_A, size_t col_A, int32_t** B, size_t row_B, size_t col_B, int32_t** C, size_t row_C, size_t col_C, size_t dim);
void strassen(int32_t** A, size_t row_A, size_t col_A, int32_t** B, size_t row_B, size_t col_B, int32_t** C, size_t row_C, size_t col_C, size_t dim);
// END PROTO
