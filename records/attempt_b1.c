#include <stddef.h>
#include <string.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#define BK 128   /* block size along k */
#define BJ 256   /* block size along j (256 doubles = 2KB row segment) */

EXPORT void matmul(const double *a, const double *b, double *c, int n) {
    if (n <= 0) return;

    const size_t N = (size_t)n;

    /* Zero the output; we accumulate into it. */
    memset(c, 0, N * N * sizeof(double));

    for (size_t jj = 0; jj < N; jj += BJ) {
        size_t jmax = (jj + BJ < N) ? jj + BJ : N;

        for (size_t kk = 0; kk < N; kk += BK) {
            size_t kmax = (kk + BK < N) ? kk + BK : N;

            size_t i = 0;

            /* Process 4 rows of A/C at a time. */
            for (; i + 4 <= N; i += 4) {
                const double *restrict a0 = a + (i + 0) * N;
                const double *restrict a1 = a + (i + 1) * N;
                const double *restrict a2 = a + (i + 2) * N;
                const double *restrict a3 = a + (i + 3) * N;
                double *restrict c0 = c + (i + 0) * N;
                double *restrict c1 = c + (i + 1) * N;
                double *restrict c2 = c + (i + 2) * N;
                double *restrict c3 = c + (i + 3) * N;

                for (size_t k = kk; k < kmax; ++k) {
                    const double *restrict bk = b + k * N;
                    const double a0k = a0[k];
                    const double a1k = a1[k];
                    const double a2k = a2[k];
                    const double a3k = a3[k];

                    for (size_t j = jj; j < jmax; ++j) {
                        const double bv = bk[j];
                        c0[j] += a0k * bv;
                        c1[j] += a1k * bv;
                        c2[j] += a2k * bv;
                        c3[j] += a3k * bv;
                    }
                }
            }

            /* Remaining rows (n not a multiple of 4). */
            for (; i < N; ++i) {
                const double *restrict ai = a + i * N;
                double *restrict ci = c + i * N;

                for (size_t k = kk; k < kmax; ++k) {
                    const double *restrict bk = b + k * N;
                    const double aik = ai[k];

                    for (size_t j = jj; j < jmax; ++j) {
                        ci[j] += aik * bk[j];
                    }
                }
            }
        }
    }
}