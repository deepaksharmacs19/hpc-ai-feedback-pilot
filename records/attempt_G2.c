#include <stddef.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#define PANEL 64  /* columns of B/C per panel: n*64*8 bytes of B stays in L2 */

EXPORT void matmul(const double *a, const double *b, double *c, int n) {
    if (n <= 0) return;

    const size_t N = (size_t)n;

    for (size_t jj = 0; jj < N; jj += PANEL) {
        const size_t jmax = (jj + PANEL < N) ? jj + PANEL : N;

        size_t i = 0;
        for (; i + 2 <= N; i += 2) {
            const double *a0 = a + i * N;
            const double *a1 = a0 + N;
            double *c0 = c + i * N;
            double *c1 = c0 + N;

            size_t j = jj;
            for (; j + 4 <= jmax; j += 4) {
                double s00 = 0.0, s01 = 0.0, s02 = 0.0, s03 = 0.0;
                double s10 = 0.0, s11 = 0.0, s12 = 0.0, s13 = 0.0;
                const double *bp = b + j;
                for (size_t k = 0; k < N; ++k, bp += N) {
                    const double x0 = a0[k], x1 = a1[k];
                    const double b0 = bp[0], b1 = bp[1], b2 = bp[2], b3 = bp[3];
                    s00 += x0 * b0; s01 += x0 * b1; s02 += x0 * b2; s03 += x0 * b3;
                    s10 += x1 * b0; s11 += x1 * b1; s12 += x1 * b2; s13 += x1 * b3;
                }
                c0[j] = s00; c0[j+1] = s01; c0[j+2] = s02; c0[j+3] = s03;
                c1[j] = s10; c1[j+1] = s11; c1[j+2] = s12; c1[j+3] = s13;
            }
            for (; j < jmax; ++j) {
                double s0 = 0.0, s1 = 0.0;
                const double *bp = b + j;
                for (size_t k = 0; k < N; ++k, bp += N) {
                    const double bv = *bp;
                    s0 += a0[k] * bv;
                    s1 += a1[k] * bv;
                }
                c0[j] = s0;
                c1[j] = s1;
            }
        }

        /* Leftover odd row */
        for (; i < N; ++i) {
            const double *a0 = a + i * N;
            double *c0 = c + i * N;

            size_t j = jj;
            for (; j + 4 <= jmax; j += 4) {
                double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
                const double *bp = b + j;
                for (size_t k = 0; k < N; ++k, bp += N) {
                    const double x = a0[k];
                    s0 += x * bp[0]; s1 += x * bp[1];
                    s2 += x * bp[2]; s3 += x * bp[3];
                }
                c0[j] = s0; c0[j+1] = s1; c0[j+2] = s2; c0[j+3] = s3;
            }
            for (; j < jmax; ++j) {
                double s = 0.0;
                const double *bp = b + j;
                for (size_t k = 0; k < N; ++k, bp += N)
                    s += a0[k] * *bp;
                c0[j] = s;
            }
        }
    }
}