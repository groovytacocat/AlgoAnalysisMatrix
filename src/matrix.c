#include <matrix.h>

void create_matrix(int32_t** M, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            M[i][j] = rand();
        }
    }
}

int32_t** init_matrix(size_t dim) {
    int32_t** M = (int32_t**)malloc(dim * sizeof(int32_t*));

    for (size_t i = 0; i < dim; i++) {
        M[i] = (int32_t*)malloc(dim * sizeof(int32_t));
    }

    return M;
}

void free_matrix(int32_t** M, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        free(M[i]);
    }

    free(M);
}

void print_matrix(const int32_t** M, size_t dim) {
    for (size_t i = 0; i < dim; i++) {
        for (size_t j = 0; j < dim; j++) {
            printf("%d ", M[i][j]);
        }

        printf("\n");
    }
}

int32_t dot_product(int32_t** A, int32_t** B, const size_t len, int32_t row_index,
                    int32_t col_index) {
    int32_t res = 0;
    int32_t row[len];
    int32_t col[len];

    get_vec(A, row, len, row_index, ROW_FLAG);
    get_vec(B, col, len, col_index, COL_FLAG);

    for (size_t i = 0; i < len; i++) {
        res += row[i] * col[i];
    }

    return res;
}

void get_vec(int32_t** M, int32_t* vec, size_t len, int32_t vec_num, int vec_flag) {
    if (vec_flag) {
        for (size_t i = 0; i < len; i++) {
            vec[i] = M[vec_num][i];
        }
    } else {
        for (size_t i = 0; i < len; i++) {
            vec[i] = M[i][vec_num];
        }
    }
}
