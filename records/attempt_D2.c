#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#include <stddef.h>
#include <string.h>

#define KC 256

EXPORT void matmul(const double *restrict a, const double *restrict b,
                   double *restrict c, int n) {
    if (n <= 0) return;
    const size_t N = (size_t)n;
    const size_t N4 = N & ~(size_t)3;   /* largest multiple of 4 <= N */

    memset(c, 0, N * N * sizeof(double));

    for (size_t kk = 0; kk < N; kk += KC) {
        const size_t kmax = (kk + KC < N) ? kk + KC : N;

        /* ---- main region: 4x4 micro-kernel ---- */
        for (size_t j = 0; j < N4; j += 4) {
            for (size_t i = 0; i < N4; i += 4) {
                const double *restrict a0 = a + (i + 0) * N;
                const double *restrict a1 = a + (i + 1) * N;
                const double *restrict a2 = a + (i + 2) * N;
                const double *restrict a3 = a + (i + 3) * N;
                double *restrict c0 = c + (i + 0) * N + j;
                double *restrict c1 = c + (i + 1) * N + j;
                double *restrict c2 = c + (i + 2) * N + j;
                double *restrict c3 = c + (i + 3) * N + j;

                double c00 = c0[0], c01 = c0[1], c02 = c0[2], c03 = c0[3];
                double c10 = c1[0], c11 = c1[1], c12 = c1[2], c13 = c1[3];
                double c20 = c2[0], c21 = c2[1], c22 = c2[2], c23 = c2[3];
                double c30 = c3[0], c31 = c3[1], c32 = c3[2], c33 = c3[3];

                const double *restrict bp = b + kk * N + j;
                for (size_t k = kk; k < kmax; ++k, bp += N) {
                    const double b0 = bp[0], b1 = bp[1], b2 = bp[2], b3 = bp[3];
                    const double x0 = a0[k], x1 = a1[k], x2 = a2[k], x3 = a3[k];

                    c00 += x0 * b0; c01 += x0 * b1; c02 += x0 * b2; c03 += x0 * b3;
                    c10 += x1 * b0; c11 += x1 * b1; c12 += x1 * b2; c13 += x1 * b3;
                    c20 += x2 * b0; c21 += x2 * b1; c22 += x2 * b2; c23 += x2 * b3;
                    c30 += x3 * b0; c31 += x3 * b1; c32 += x3 * b2; c33 += x3 * b3;
                }

                c0[0] = c00; c0[1] = c01; c0[2] = c02; c0[3] = c03;
                c1[0] = c10; c1[1] = c11; c1[2] = c12; c1[3] = c13;
                c2[0] = c20; c2[1] = c21; c2[2] = c22; c2[3] = c23;
                c3[0] = c30; c3[1] = c31; c3[2] = c32; c3[3] = c33;
            }
        }

        /* ---- right edge: columns N4..N-1 for rows 0..N4-1 ---- */
        for (size_t i = 0; i < N4; ++i) {
            double *restrict ci = c + i * N;
            const double *restrict ai = a + i * N;
            for (size_t j = N4; j < N; ++j) {
                double s = ci[j];
                for (size_t k = kk; k < kmax; ++k)
                    s += ai[k] * b[k * N + j];
                ci[j] = s;
            }
        }

        /* ---- bottom edge: rows N4..N-1, all columns (i-k-j, stride 1) ---- */
        for (size_t i = N4; i < N; ++i) {
            double *restrict ci = c + i * N;
            const double *restrict ai = a + i * N;
            for (size_t k = kk; k < kmax; ++k) {
                const double x = ai[k];
                const double *restrict bk = b + k * N;
                for (size_t j = 0; j < N; ++j)
                    ci[j] += x * bk[j];
            }
        }
    }
}