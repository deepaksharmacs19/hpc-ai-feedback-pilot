/* Row-major C = A * B. All arrays have n*n doubles; arrays do not overlap. */
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif
EXPORT void matmul(const double *a, const double *b, double *c, int n) {
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double sum = 0.0;
            for (int k = 0; k < n; ++k)
                sum += a[i*n+k] * b[k*n+j];
            c[i*n+j] = sum;
        }
}
