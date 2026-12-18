#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#include <stddef.h>

EXPORT void matmul(const double *restrict a, const double *restrict b,
                   double *restrict c, int n) {
    if (n <= 0) return;
    const size_t N = (size_t)n;
    size_t j = 0;

    /* Column pairs */
    for (; j + 2 <= N; j += 2) {
        size_t i = 0;
        for (; i + 4 <= N; i += 4) {
            const double *a0 = a + i * N;
            const double *a1 = a0 + N;
            const double *a2 = a1 + N;
            const double *a3 = a2 + N;
            const double *bp = b + j;
            double s00 = 0.0, s01 = 0.0, s10 = 0.0, s11 = 0.0;
            double s20 = 0.0, s21 = 0.0, s30 = 0.0, s31 = 0.0;
            for (size_t k = 0; k < N; ++k) {
                const double b0 = bp[0], b1 = bp[1];
                const double x0 = a0[k], x1 = a1[k];
                const double x2 = a2[k], x3 = a3[k];
                s00 += x0 * b0; s01 += x0 * b1;
                s10 += x1 * b0; s11 += x1 * b1;
                s20 += x2 * b0; s21 += x2 * b1;
                s30 += x3 * b0; s31 += x3 * b1;
                bp += N;
            }
            double *c0 = c + i * N + j;
            c0[0] = s00;         c0[1] = s01;
            c0[N] = s10;         c0[N + 1] = s11;
            c0[2 * N] = s20;     c0[2 * N + 1] = s21;
            c0[3 * N] = s30;     c0[3 * N + 1] = s31;
        }
        for (; i < N; ++i) {
            const double *ai = a + i * N;
            const double *bp = b + j;
            double s0 = 0.0, s1 = 0.0;
            for (size_t k = 0; k < N; ++k) {
                const double x = ai[k];
                s0 += x * bp[0];
                s1 += x * bp[1];
                bp += N;
            }
            c[i * N + j] = s0;
            c[i * N + j + 1] = s1;
        }
    }

    /* Odd last column */
    if (j < N) {
        size_t i = 0;
        for (; i + 4 <= N; i += 4) {
            const double *a0 = a + i * N;
            const double *a1 = a0 + N;
            const double *a2 = a1 + N;
            const double *a3 = a2 + N;
            const double *bp = b + j;
            double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
            for (size_t k = 0; k < N; ++k) {
                const double bv = *bp;
                s0 += a0[k] * bv;
                s1 += a1[k] * bv;
                s2 += a2[k] * bv;
                s3 += a3[k] * bv;
                bp += N;
            }
            c[i * N + j] = s0;
            c[(i + 1) * N + j] = s1;
            c[(i + 2) * N + j] = s2;
            c[(i + 3) * N + j] = s3;
        }
        for (; i < N; ++i) {
            const double *ai = a + i * N;
            const double *bp = b + j;
            double s = 0.0;
            for (size_t k = 0; k < N; ++k) {
                s += ai[k] * *bp;
                bp += N;
            }
            c[i * N + j] = s;
        }
    }
}