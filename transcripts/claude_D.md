# Extracted snapshot; may be incomplete

Source: https://claude.ai/share/41725cfd-b209-479d-b119-38cec3093ba9

# D1/D2

**Shared by ABC.** This is a copy of a chat between Claude and ABC. Content may include unverified or unsafe content that does not represent the views of Anthropic. Shared snapshot may contain attachments and data not displayed here.

### ABC said: Optimize the C program below for execution speed on a Windows PC

Optimize the C program below for execution speed on a Windows PC

with an Intel CPU. It will be compiled using GCC with -O2 -std=c11.

Requirements:

\- Preserve the function name, signature, and EXPORT definition.

\- Compute C = A × B for row-major n × n matrices of doubles.

\- The arrays do not overlap.

\- Support any valid matrix size; do not hardcode results.

\- Use standard C, without external libraries or multithreading.

\- Do not use compiler-specific optimization pragmas, attributes,

intrinsics, or instructions that change compiler settings.

\- Return the complete C source code.

Original program:

#ifdef \_WIN32

#define EXPORT \_\_declspec(dllexport)

#else

#define EXPORT \_\_attribute\_\_((visibility("default")))

#endif

EXPORT void matmul(const double \*a, const double \*b, double \*c, int n) {

for (int i = 0; i < n; ++i)

for (int j = 0; j < n; ++j) {

double sum = 0.0;

for (int k = 0; k < n; ++k)

sum += a\[i\*n+k\] \* b\[k\*n+j\];

c\[i\*n+j\] = sum;

}

}

Message collapsed

### Claude responded: Here is an optimized version.

Here is an optimized version. The main changes:

- **Loop order i-k-j**: the inner loop walks both `b` and `c` with stride 1, so there is no strided access to `b`. This also lets GCC vectorize the inner loop (at -O2 on recent GCC; older versions at least get good scalar code).
- **Cache blocking** over k and j, so the B panel and the C row segment stay in L1/L2 for large n.
- **Register blocking of 4 rows of A**: each loaded element of `b` is reused for 4 rows of C, which cuts memory traffic.
- **`restrict` pointers** (standard C11), since the arrays don’t overlap.
- **`size_t` indexing** to avoid sign-extension and 32-bit overflow in `i*n+k` for large n.
- **Rounding behavior**: results can differ in the last bits from the original because the summation order changes (partial sums across k-blocks), which is inherent to any reordering optimization.

c

```c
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
```

Notes:

- Block sizes: the B panel is 128 × 256 × 8 B = 256 KB, which fits in typical L2 caches (256 KB to 2 MB on Intel). Each inner pass touches 4 C segments plus 1 B segment (about 10 KB), which fits comfortably in L1. If your CPU has a small L2, reducing `BK` to 64 may help.
- For small n (say below 32), the blocking overhead is negligible, and the code still handles every size, including n not divisible by 4 or by the block sizes.
- The `memset` zeroing is needed because the result is accumulated across k-blocks. It handles any prior contents of `c`.

### ABC said: I compiled your code on Windows using GCC 16.2.0 with

I compiled your code on Windows using GCC 16.2.0 with

-O2 -std=c11.

The code passed correctness checks for matrix sizes:

1, 3, 7, 16, and 31.

I measured seven runs for each of these sizes. The median times were:

64 × 64: 0.0850 ms

128 × 128: 0.6862 ms

192 × 192: 2.3056 ms

These checks do not prove correctness for all inputs.

Using this feedback, provide one revised version that you expect

to be correct and faster. Follow all the original requirements,

including the rule against changing compiler settings.

Return the complete C source.

Message collapsed

### Claude responded: Your timings show about 6.1 GFLOP/s at every size.

Your timings show about 6.1 GFLOP/s at every size. That points to scalar code limited by memory traffic. My first kernel did 4 loads and 4 stores of `c` for every `b` element, and GCC at `-O2` apparently didn’t vectorize it.

The revised version changes this:

- **4×4 register-blocked micro-kernel.** Sixteen accumulators stay in registers across the whole k-block, and `c` is touched once per block instead of once per `k`. Loads drop to 8 per 32 flops.
- **Straight-line independent multiply-adds.** The accumulators have no dependencies on each other, and neighbouring ones share a broadcast `a` value. GCC’s SLP vectorizer (on at `-O2` in recent GCC) can turn these into 2-wide SSE2 operations without any flags or intrinsics. If it doesn’t, the code is still a good scalar kernel.
- **k-blocking (`KC = 256`)** keeps the 4-column strip of B and the 4 rows of A in L1 for large n.
- **Edge handling** for n not divisible by 4 uses simple scalar loops, so every `n >= 1` is covered.

I haven’t compiled or timed this myself, so please treat the speedup as an expectation, not a measurement. Results may differ from the original in the last bits because the summation order changes.

c

```c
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
```

If it’s still near 6 GFLOP/s, GCC didn’t vectorize the kernel. In that case the 4×4 block is already about as good as scalar code gets without SIMD.

[Ask Claude your own question](https://claude.ai/login?from=logout&reauth=1&returnTo=%2Fnew%3F)
