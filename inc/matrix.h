#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>

#define RAND_CAP 11585

// BEGIN PROTO
void fill_matrix(uint32_t** M, size_t dim);
uint32_t** init_matrix(size_t dim);
void free_matrix(uint32_t** M, size_t dim);
void print_matrix(uint32_t** M, size_t dim);
void mat_mul_rec(uint32_t** A, size_t row_A, size_t col_A, uint32_t** B, size_t row_B, size_t col_B, uint32_t** C, size_t row_C, size_t col_C, size_t dim);
void strassen(uint32_t** A, size_t row_A, size_t col_A, uint32_t** B, size_t row_B, size_t col_B, uint32_t** C, size_t row_C, size_t col_C, size_t dim);
// END PROTO
