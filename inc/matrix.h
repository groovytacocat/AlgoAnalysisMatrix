#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>

#define ROW_FLAG 1
#define COL_FLAG 0

void      create_matrix(int32_t** M, size_t dim);
int32_t** init_matrix(size_t dim);
void      free_matrix(int32_t** M, size_t dim);
void      print_matrix(const int32_t** M, size_t dim);
void      get_vec(int32_t** M, int32_t* vec, size_t len, int32_t vec_num, int vec_flag);
