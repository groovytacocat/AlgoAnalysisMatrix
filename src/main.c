#include <stdlib.h>
#include <stdio.h>
#include <matrix.h>
#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <time.h>
#include <getopt.h>

void print_usage(char* prog) {
    fprintf(stderr, "Usage: %s [-h] -n <matrix dimension>\n", prog);
    exit(EXIT_FAILURE);
}

int main(int argc, char** argv) {

    if (argc != 3) {
        print_usage(argv[0]);
    }

    srand(time(NULL));

    int   opt;
    int   dim;
    char* endptr;

    while ((opt = getopt(argc, argv, ":hn:")) != -1) {
        switch (opt) {
            case 'h':
                print_usage(argv[0]);
                break;
            case 'n':
                dim = strtol(optarg, &endptr, 10);
                if (*endptr != '\0') {
                    print_usage(argv[0]);
                }
                break;
            case ':':
            case '?':
                print_usage(argv[0]);
                break;
        }
    }

    if (optind < argc) {
        print_usage(argv[0]);
    }

    int32_t** A = init_matrix(dim);
    if(A == NULL){
        fprintf(stderr, "Error calloc A\n");
        exit(EXIT_FAILURE);
    }

    int32_t** B = init_matrix(dim);
    if(B == NULL){
        fprintf(stderr, "Error calloc B\n");
        exit(EXIT_FAILURE);
    }
    
    int32_t** C = init_matrix(dim);
    if(C == NULL){
        fprintf(stderr, "Error calloc C\n");
        exit(EXIT_FAILURE);
    }

    fill_matrix(A, dim);
    fill_matrix(B, dim);

    printf("Printing Matrix A:\n");

    print_matrix(A, dim);

    printf("\nPrinting Matrix B:\n");

    print_matrix(B, dim);

    mat_mul_rec(A, 0, 0, B, 0, 0, C, 0, 0, dim);

    printf("\nPrinting Matrix C:\n");

    print_matrix(C, dim);

    free_matrix(A, dim);
    free_matrix(B, dim);
    free_matrix(C, dim);

    return 0;
}
