#include <stddef.h>
#include <stdlib.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

EXPORT void matmul(const double *a, const double *b, double *c, int n) {
    if (n <= 0) return;
    const size_t N = (size_t)n;

    double *bp = (double *)malloc(N * 4 * sizeof(double));
    if (!bp) {
        /* Fallback: simple correct version. */
        for (size_t i = 0; i < N; ++i)
            for (size_t j = 0; j < N; ++j) {
                double sum = 0.0;
                for (size_t k = 0; k < N; ++k)
                    sum += a[i * N + k] * b[k * N + j];
                c[i * N + j] = sum;
            }
        return;
    }

    const size_t N4 = N & ~(size_t)3;   /* columns/rows handled in blocks of 4 */

    for (size_t j0 = 0; j0 < N4; j0 += 4) {
        /* Pack 4 columns of B into a contiguous k-major panel. */
        for (size_t k = 0; k < N; ++k) {
            const double *src = b + k * N + j0;
            double *dst = bp + k * 4;
            dst[0] = src[0];
            dst[1] = src[1];
            dst[2] = src[2];
            dst[3] = src[3];
        }

        size_t i = 0;
        for (; i + 4 <= N; i += 4) {
            const double *restrict a0 = a + (i + 0) * N;
            const double *restrict a1 = a + (i + 1) * N;
            const double *restrict a2 = a + (i + 2) * N;
            const double *restrict a3 = a + (i + 3) * N;

            double s0[4] = {0.0, 0.0, 0.0, 0.0};
            double s1[4] = {0.0, 0.0, 0.0, 0.0};
            double s2[4] = {0.0, 0.0, 0.0, 0.0};
            double s3[4] = {0.0, 0.0, 0.0, 0.0};

            const double *restrict p = bp;
            for (size_t k = 0; k < N; ++k, p += 4) {
                const double x0 = a0[k], x1 = a1[k], x2 = a2[k], x3 = a3[k];
                for (int t = 0; t < 4; ++t) {
                    const double bv = p[t];
                    s0[t] += x0 * bv;
                    s1[t] += x1 * bv;
                    s2[t] += x2 * bv;
                    s3[t] += x3 * bv;
                }
            }

            double *c0 = c + (i + 0) * N + j0;
            double *c1 = c + (i + 1) * N + j0;
            double *c2 = c + (i + 2) * N + j0;
            double *c3 = c + (i + 3) * N + j0;
            for (int t = 0; t < 4; ++t) {
                c0[t] = s0[t];
                c1[t] = s1[t];
                c2[t] = s2[t];
                c3[t] = s3[t];
            }
        }

        /* Leftover rows (n % 4): 1x4 kernel. */
        for (; i < N; ++i) {
            const double *restrict ai = a + i * N;
            double s[4] = {0.0, 0.0, 0.0, 0.0};
            const double *restrict p = bp;
            for (size_t k = 0; k < N; ++k, p += 4) {
                const double x = ai[k];
                for (int t = 0; t < 4; ++t)
                    s[t] += x * p[t];
            }
            double *ci = c + i * N + j0;
            for (int t = 0; t < 4; ++t)
                ci[t] = s[t];
        }
    }

    /* Leftover columns (n % 4): plain dot products, same summation order. */
    for (size_t j = N4; j < N; ++j) {
        for (size_t i = 0; i < N; ++i) {
            const double *ai = a + i * N;
            double sum = 0.0;
            for (size_t k = 0; k < N; ++k)
                sum += ai[k] * b[k * N + j];
            c[i * N + j] = sum;
        }
    }

    free(bp);
}