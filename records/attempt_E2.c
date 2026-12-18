
#include <stddef.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#define BK 128   /* k block */
#define BJ 256   /* j block: B panel = 128*256*8 = 256 KB */

/* Update two rows of C over k in [kk,kend), j in [jj,jend).
   Per-element accumulation order is strictly ascending k. */
static void kernel2(double *restrict c0, double *restrict c1,
                    const double *restrict a0, const double *restrict a1,
                    const double *restrict B, size_t N,
                    size_t kk, size_t kend, size_t jj, size_t jend)
{
    size_t k = kk;
    for (; k + 4 <= kend; k += 4) {
        const double x00 = a0[k], x01 = a0[k + 1], x02 = a0[k + 2], x03 = a0[k + 3];
        const double x10 = a1[k], x11 = a1[k + 1], x12 = a1[k + 2], x13 = a1[k + 3];
        const double *restrict b0 = B + k * N;
        const double *restrict b1 = b0 + N;
        const double *restrict b2 = b1 + N;
        const double *restrict b3 = b2 + N;
        for (size_t j = jj; j < jend; ++j) {
            const double v0 = b0[j], v1 = b1[j], v2 = b2[j], v3 = b3[j];
            double t = c0[j];
            double u = c1[j];
            t += x00 * v0; u += x10 * v0;
            t += x01 * v1; u += x11 * v1;
            t += x02 * v2; u += x12 * v2;
            t += x03 * v3; u += x13 * v3;
            c0[j] = t;
            c1[j] = u;
        }
    }
    for (; k < kend; ++k) {
        const double x0 = a0[k], x1 = a1[k];
        const double *restrict b0 = B + k * N;
        for (size_t j = jj; j < jend; ++j) {
            const double v = b0[j];
            c0[j] += x0 * v;
            c1[j] += x1 * v;
        }
    }
}

/* Single-row version for an odd last row. */
static void kernel1(double *restrict c0, const double *restrict a0,
                    const double *restrict B, size_t N,
                    size_t kk, size_t kend, size_t jj, size_t jend)
{
    size_t k = kk;
    for (; k + 4 <= kend; k += 4) {
        const double x0 = a0[k], x1 = a0[k + 1], x2 = a0[k + 2], x3 = a0[k + 3];
        const double *restrict b0 = B + k * N;
        const double *restrict b1 = b0 + N;
        const double *restrict b2 = b1 + N;
        const double *restrict b3 = b2 + N;
        for (size_t j = jj; j < jend; ++j) {
            double t = c0[j];
            t += x0 * b0[j];
            t += x1 * b1[j];
            t += x2 * b2[j];
            t += x3 * b3[j];
            c0[j] = t;
        }
    }
    for (; k < kend; ++k) {
        const double x = a0[k];
        const double *restrict b0 = B + k * N;
        for (size_t j = jj; j < jend; ++j)
            c0[j] += x * b0[j];
    }
}

EXPORT void matmul(const double *a, const double *b, double *c, int n) {
    if (n <= 0) return;
    const size_t N = (size_t)n;

    for (size_t i = 0, total = N * N; i < total; ++i)
        c[i] = 0.0;

    for (size_t jj = 0; jj < N; jj += BJ) {
        const size_t jend = (jj + BJ < N) ? jj + BJ : N;
        for (size_t kk = 0; kk < N; kk += BK) {
            const size_t kend = (kk + BK < N) ? kk + BK : N;
            size_t i = 0;
            for (; i + 2 <= N; i += 2)
                kernel2(c + i * N, c + (i + 1) * N,
                        a + i * N, a + (i + 1) * N,
                        b, N, kk, kend, jj, jend);
            if (i < N)
                kernel1(c + i * N, a + i * N, b, N, kk, kend, jj, jend);
        }
    }
}
