#include <testing.h>
#include <time.h>

double timespec_secs(const struct timespec* start_t, const struct timespec* end_t) {
    return (double)(end_t->tv_sec - start_t->tv_sec) +
           (double)(end_t->tv_nsec - start_t->tv_nsec) * 1e-9;
}

double benchmark(FuncPtr f, const int32_t** A, const int32_t** B, int32_t** C, size_t dim,
                 int iter) {
    struct timespec start_t, end_t;

    double time_elapsed = 0.0;

    for (int i = 0; i < iter; i++) {
        clear_matrix(C, dim);

        clock_gettime(CLOCK_MONOTONIC, &start_t);
        f(A, B, C, dim);
        clock_gettime(CLOCK_MONOTONIC, &end_t);

        time_elapsed += timespec_secs(&start_t, &end_t);
    }

    return time_elapsed / (double)iter;
}
