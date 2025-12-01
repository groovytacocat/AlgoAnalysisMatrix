#include <time.h>
#include <matrix.h>

typedef void (*FuncPtr)(const int32_t**, const int32_t**, int32_t**, size_t);
double timespec_secs(const struct timespec* start_t, const struct timespec* end_t);
double benchmark(FuncPtr f, const int32_t** A, const int32_t** B, int32_t** C, size_t dim,
                 int iter);
