#include <stddef.h>
#include <stdint.h>

#define RAND_CAP 2896

typedef struct {
    size_t dim;

    uint32_t* S1;
    uint32_t* S2;
    uint32_t* S3;
    uint32_t* S4;
    uint32_t* S5;
    uint32_t* S6;
    uint32_t* S7;
    uint32_t* S8;
    uint32_t* S9;
    uint32_t* S10;

    uint32_t* P1;
    uint32_t* P2;
    uint32_t* P3;
    uint32_t* P4;
    uint32_t* P5;
    uint32_t* P6;
    uint32_t* P7;
} StrassComp;

// BEGIN PROTO
void       fill_matrix(size_t dim, uint32_t M[dim][dim]);
uint32_t*  init_matrix(size_t dim);
void       clear_matrix(size_t dim, uint32_t M[dim][dim]);
void       mat_mul_rec(size_t dim, const uint32_t A[dim][dim], size_t row_A, size_t col_A,
                       const uint32_t B[dim][dim], size_t row_B, size_t col_B,
                       uint32_t C[dim][dim], size_t row_C, size_t col_C);
void strassen_rec(size_t dim, const uint32_t A[dim][dim], size_t row_A, size_t col_A,
                  const uint32_t B[dim][dim], size_t row_B, size_t col_B,
                  uint32_t C[dim][dim], size_t row_C, size_t col_C, StrassComp* SC);
void strassen(size_t dim, const uint32_t A[dim][dim], const uint32_t B[dim][dim],
              uint32_t C[dim][dim]);
// END PROTO
