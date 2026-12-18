#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#define KC 256   /* k block: packed B segment = 2*KC*8 = 4 KB (L1) */
#define MC 64    /* row block: A block = MC*KC*8 = 128 KB (L2)     */

EXPORT void matmul(const double *restrict a, const double *restrict b,
                   double *restrict c, int n) {
    if (n <= 0) return;
    const size_t N = (size_t)n;
    const size_t P = (N + 1) / 2;               /* number of 2-column panels */

    double *packed = (double *)malloc(P * N * 2 * sizeof(double));
    if (!packed) {
        /* Fallback: plain algorithm, same summation order */
        for (size_t i = 0; i < N; ++i)
            for (size_t j = 0; j < N; ++j) {
                double sum = 0.0;
                for (size_t k = 0; k < N; ++k)
                    sum += a[i * N + k] * b[k * N + j];
                c[i * N + j] = sum;
            }
        return;
    }

    /* Pack B into panels: packed[(jp*N + k)*2 + t] = B[k][2*jp + t] (0 padded) */
    for (size_t k = 0; k < N; ++k) {
        const double *brow = b + k * N;
        for (size_t jp = 0; jp < P; ++jp) {
            const size_t j = jp * 2;
            double *dst = packed + (jp * N + k) * 2;
            dst[0] = brow[j];
            dst[1] = (j + 1 < N) ? brow[j + 1] : 0.0;
        }
    }

    memset(c, 0, N * N * sizeof(double));

    for (size_t kk = 0; kk < N; kk += KC) {
        const size_t klen = (kk + KC < N) ? KC : (N - kk);

        for (size_t ib = 0; ib < N; ib += MC) {
            const size_t imax = (ib + MC < N) ? ib + MC : N;

            for (size_t jp = 0; jp < P; ++jp) {
                const size_t j = jp * 2;
                const int two = (j + 1 < N);
                const double *bp = packed + (jp * N + kk) * 2;

                size_t i = ib;
                for (; i + 4 <= imax; i += 4) {
                    const double *a0 = a + (i + 0) * N + kk;
                    const double *a1 = a + (i + 1) * N + kk;
                    const double *a2 = a + (i + 2) * N + kk;
                    const double *a3 = a + (i + 3) * N + kk;
                    double *c0 = c + (i + 0) * N + j;
                    double *c1 = c + (i + 1) * N + j;
                    double *c2 = c + (i + 2) * N + j;
                    double *c3 = c + (i + 3) * N + j;

                    double s00 = c0[0], s10 = c1[0], s20 = c2[0], s30 = c3[0];
                    double s01 = two ? c0[1] : 0.0;
                    double s11 = two ? c1[1] : 0.0;
                    double s21 = two ? c2[1] : 0.0;
                    double s31 = two ? c3[1] : 0.0;

                    for (size_t k = 0; k < klen; ++k) {
                        const double b0 = bp[2 * k];
                        const double b1 = bp[2 * k + 1];
                        const double x0 = a0[k], x1 = a1[k];
                        const double x2 = a2[k], x3 = a3[k];
                        s00 += x0 * b0; s01 += x0 * b1;
                        s10 += x1 * b0; s11 += x1 * b1;
                        s20 += x2 * b0; s21 += x2 * b1;
                        s30 += x3 * b0; s31 += x3 * b1;
                    }

                    c0[0] = s00; c1[0] = s10; c2[0] = s20; c3[0] = s30;
                    if (two) {
                        c0[1] = s01; c1[1] = s11; c2[1] = s21; c3[1] = s31;
                    }
                }

                for (; i < imax; ++i) {
                    const double *a0 = a + i * N + kk;
                    double *c0 = c + i * N + j;
                    double s0 = c0[0];
                    double s1 = two ? c0[1] : 0.0;

                    for (size_t k = 0; k < klen; ++k) {
                        const double x = a0[k];
                        s0 += x * bp[2 * k];
                        s1 += x * bp[2 * k + 1];
                    }

                    c0[0] = s0;
                    if (two) c0[1] = s1;
                }
            }
        }
    }

    free(packed);
}