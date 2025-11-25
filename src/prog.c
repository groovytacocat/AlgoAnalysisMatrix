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

    if (argc == 1) {
        print_usage(argv[0]);
    }

    srand(time(NULL));

    int opt;
    int dim;

    while ((opt = getopt(argc, argv, ":hn:")) != -1) {
        switch (opt) {
            case 'h':
                print_usage(argv[0]);
                break;
            case 'n':
                dim = atoi(optarg);
                break;
            case ':':
            case '?':
                print_usage(argv[0]);
                break;
        }
    }

    return 0;
}
