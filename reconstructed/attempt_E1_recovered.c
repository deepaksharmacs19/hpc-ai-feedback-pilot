#include <stddef.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#define BK 128   /* block size along k */
#define BJ 256   /* block size along j (256 doubles = 2 KB per row slice) */

EXPORT void matmul(const double *a, const double *b, double *c, int n) {
    if (n <= 0) return;
    const size_t N = (size_t)n;
    const double *restrict A = a;
    const double *restrict B = b;
    double *restrict C = c;

    /* Zero the output; accumulation happens block by block. */
    for (size_t i = 0; i < N * N; ++i)
        C[i] = 0.0;

    for (size_t jj = 0; jj < N; jj += BJ) {
        const size_t jend = (jj + BJ < N) ? jj + BJ : N;

        for (size_t kk = 0; kk < N; kk += BK) {
            const size_t kend = (kk + BK < N) ? kk + BK : N;

            size_t i = 0;

            /* Process 4 rows of A/C at a time. */
            for (; i + 4 <= N; i += 4) {
                double *restrict c0 = C + (i + 0) * N;
                double *restrict c1 = C + (i + 1) * N;
                double *restrict c2 = C + (i + 2) * N;
                double *restrict c3 = C + (i + 3) * N;
                const double *a0 = A + (i + 0) * N;
                const double *a1 = A + (i + 1) * N;
                const double *a2 = A + (i + 2) * N;
                const double *a3 = A + (i + 3) * N;

                for (size_t k = kk; k < kend; ++k) {
                    const double x0 = a0[k];
                    const double x1 = a1[k];
                    const double x2 = a2[k];
                    const double x3 = a3[k];
                    const double *restrict brow = B + k * N;

                    for (size_t j = jj; j < jend; ++j) {
                        const double bv = brow[j];
                        c0[j] += x0 * bv;
                        c1[j] += x1 * bv;
                        c2[j] += x2 * bv;
                        c3[j] += x3 * bv;
                    }
                }
            }

            /* Remaining rows (n not divisible by 4). */
            for (; i < N; ++i) {
                double *restrict ci = C + i * N;
                const double *ai = A + i * N;

                for (size_t k = kk; k < kend; ++k) {
                    const double x = ai[k];
                    const double *restrict brow = B + k * N;

                    for (size_t j = jj; j < jend; ++j)
                        ci[j] += x * brow[j];
                }
            }
        }
    }
}
