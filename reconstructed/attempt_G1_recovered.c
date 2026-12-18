#include <stddef.h>
#include <string.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#define BK 128   /* block over k */
#define BJ 256   /* block over j: 256 doubles = 2 KB per row segment */

EXPORT void matmul(const double *a, const double *b, double *c, int n) {
    if (n <= 0) return;

    const size_t N = (size_t)n;
    const double *restrict A = a;
    const double *restrict B = b;
    double *restrict C = c;

    memset(C, 0, N * N * sizeof(double));

    for (size_t jj = 0; jj < N; jj += BJ) {
        size_t jmax = jj + BJ < N ? jj + BJ : N;
        size_t jlen = jmax - jj;

        for (size_t kk = 0; kk < N; kk += BK) {
            size_t kmax = kk + BK < N ? kk + BK : N;

            size_t i = 0;
            /* Process two rows of C at once */
            for (; i + 1 < N; i += 2) {
                double *restrict c0 = C + i * N + jj;
                double *restrict c1 = c0 + N;
                const double *a0 = A + i * N;
                const double *a1 = a0 + N;

                for (size_t k = kk; k < kmax; ++k) {
                    const double x0 = a0[k];
                    const double x1 = a1[k];
                    const double *restrict bk = B + k * N + jj;
                    for (size_t j = 0; j < jlen; ++j) {
                        const double bv = bk[j];
                        c0[j] += x0 * bv;
                        c1[j] += x1 * bv;
                    }
                }
            }
            /* Leftover odd row */
            for (; i < N; ++i) {
                double *restrict c0 = C + i * N + jj;
                const double *a0 = A + i * N;
                for (size_t k = kk; k < kmax; ++k) {
                    const double x0 = a0[k];
                    const double *restrict bk = B + k * N + jj;
                    for (size_t j = 0; j < jlen; ++j)
                        c0[j] += x0 * bk[j];
                }
            }
        }
    }
}
