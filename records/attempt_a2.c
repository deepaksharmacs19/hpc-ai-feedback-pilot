#include <stddef.h>
#include <string.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

/* B tile is KB x JB doubles = 64*256*8 = 128 KB (fits L2);
   the 6 active row segments (2 of C, 4 of B) are 12 KB (fits L1). */
#define KB 64   /* must be a multiple of 4 */
#define JB 256

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3")
#endif

EXPORT void matmul(const double *a, const double *b, double *c, int n)
{
    if (n <= 0) return;

    const size_t N = (size_t)n;

    /* Output is accumulated block by block, so zero it first. */
    memset(c, 0, N * N * sizeof(double));

    for (size_t jj = 0; jj < N; jj += JB) {
        const size_t jmax = (jj + JB < N) ? jj + JB : N;

        for (size_t kk = 0; kk < N; kk += KB) {
            const size_t kmax = (kk + KB < N) ? kk + KB : N;
            const size_t kmax4 = kk + ((kmax - kk) & ~(size_t)3);

            size_t i = 0;

            /* ---- two rows of C at a time ---- */
            for (; i + 2 <= N; i += 2) {
                double *restrict c0 = c + i * N;
                double *restrict c1 = c0 + N;
                const double *a0 = a + i * N;
                const double *a1 = a0 + N;

                size_t k = kk;
                for (; k < kmax4; k += 4) {
                    const double a00 = a0[k],   a01 = a0[k+1];
                    const double a02 = a0[k+2], a03 = a0[k+3];
                    const double a10 = a1[k],   a11 = a1[k+1];
                    const double a12 = a1[k+2], a13 = a1[k+3];
                    const double *restrict b0 = b + k * N;
                    const double *restrict b1 = b0 + N;
                    const double *restrict b2 = b1 + N;
                    const double *restrict b3 = b2 + N;

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC ivdep
#endif
                    for (size_t j = jj; j < jmax; ++j) {
                        const double v0 = b0[j], v1 = b1[j];
                        const double v2 = b2[j], v3 = b3[j];
                        c0[j] += a00 * v0 + a01 * v1 + a02 * v2 + a03 * v3;
                        c1[j] += a10 * v0 + a11 * v1 + a12 * v2 + a13 * v3;
                    }
                }

                /* leftover k (only in the last k-block) */
                for (; k < kmax; ++k) {
                    const double s0 = a0[k], s1 = a1[k];
                    const double *restrict bk = b + k * N;
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC ivdep
#endif
                    for (size_t j = jj; j < jmax; ++j) {
                        const double v = bk[j];
                        c0[j] += s0 * v;
                        c1[j] += s1 * v;
                    }
                }
            }

            /* ---- one leftover row if N is odd ---- */
            if (i < N) {
                double *restrict c0 = c + i * N;
                const double *a0 = a + i * N;

                size_t k = kk;
                for (; k < kmax4; k += 4) {
                    const double a00 = a0[k],   a01 = a0[k+1];
                    const double a02 = a0[k+2], a03 = a0[k+3];
                    const double *restrict b0 = b + k * N;
                    const double *restrict b1 = b0 + N;
                    const double *restrict b2 = b1 + N;
                    const double *restrict b3 = b2 + N;
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC ivdep
#endif
                    for (size_t j = jj; j < jmax; ++j)
                        c0[j] += a00 * b0[j] + a01 * b1[j]
                               + a02 * b2[j] + a03 * b3[j];
                }
                for (; k < kmax; ++k) {
                    const double s = a0[k];
                    const double *restrict bk = b + k * N;
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC ivdep
#endif
                    for (size_t j = jj; j < jmax; ++j)
                        c0[j] += s * bk[j];
                }
            }
        }
    }
}

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif