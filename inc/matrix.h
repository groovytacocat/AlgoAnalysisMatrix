#include <stddef.h>
#include <stdint.h>

#define RAND_CAP 2896

typedef struct {
    uint32_t** S[10];
    uint32_t** P[7];
} Strassen;

// BEGIN PROTO
void       fill_matrix(uint32_t** M, size_t dim);
uint32_t** init_matrix(size_t dim);
void       clear_matrix(uint32_t** M, size_t dim);
void       free_matrix(uint32_t** M, size_t dim);
void       print_matrix(uint32_t** M, size_t dim);
void       mat_mul_rec(size_t dim, const uint32_t A[dim][dim], size_t row_A, size_t col_A,
                       const uint32_t B[dim][dim], size_t row_B, size_t col_B,
                       uint32_t C[dim][dim], size_t row_C, size_t col_C);
void       strassen(size_t dim, const uint32_t A[dim][dim], size_t row_A, size_t col_A,
                    const uint32_t B[dim][dim], size_t row_B, size_t col_B,
                    uint32_t C[dim][dim], size_t row_C, size_t col_C);
// END PROTO
