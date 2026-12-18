#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#include <stddef.h>
#include <string.h>

#define BK 128   /* k block: BK rows of B panel */
#define BJ 256   /* j block: BJ doubles per row segment (2 KB) */

EXPORT void matmul(const double *restrict a, const double *restrict b,
                   double *restrict c, int n) {
    if (n <= 0) return;
    const size_t N = (size_t)n;

    memset(c, 0, N * N * sizeof(double));

    for (size_t jj = 0; jj < N; jj += BJ) {
        const size_t jmax = (jj + BJ < N) ? jj + BJ : N;

        for (size_t kk = 0; kk < N; kk += BK) {
            const size_t kmax = (kk + BK < N) ? kk + BK : N;

            size_t i = 0;
            /* 4 rows of A/C at a time */
            for (; i + 4 <= N; i += 4) {
                double *restrict c0 = c + (i + 0) * N;
                double *restrict c1 = c + (i + 1) * N;
                double *restrict c2 = c + (i + 2) * N;
                double *restrict c3 = c + (i + 3) * N;
                const double *restrict a0 = a + (i + 0) * N;
                const double *restrict a1 = a + (i + 1) * N;
                const double *restrict a2 = a + (i + 2) * N;
                const double *restrict a3 = a + (i + 3) * N;

                for (size_t k = kk; k < kmax; ++k) {
                    const double x0 = a0[k];
                    const double x1 = a1[k];
                    const double x2 = a2[k];
                    const double x3 = a3[k];
                    const double *restrict bk = b + k * N;
                    for (size_t j = jj; j < jmax; ++j) {
                        const double bv = bk[j];
                        c0[j] += x0 * bv;
                        c1[j] += x1 * bv;
                        c2[j] += x2 * bv;
                        c3[j] += x3 * bv;
                    }
                }
            }

            /* remaining rows */
            for (; i < N; ++i) {
                double *restrict ci = c + i * N;
                const double *restrict ai = a + i * N;
                for (size_t k = kk; k < kmax; ++k) {
                    const double x = ai[k];
                    const double *restrict bk = b + k * N;
                    for (size_t j = jj; j < jmax; ++j)
                        ci[j] += x * bk[j];
                }
            }
        }
    }
}