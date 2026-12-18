# Extracted snapshot; may be incomplete

Source: https://claude.ai/share/c49d8bff-ac97-449f-b88d-6096857e2acb

# C1/C2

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

- **Loop order i-k-j**: the inner loop walks both `b` and `c` contiguously, which removes the stride-n access to `b` that dominates the original’s cache misses.
- **Register blocking**: 4 rows of A are processed at once, so each loaded element of `b` is used 4 times.
- **Cache blocking** over k and j: a tile of B stays in L1/L2 while it is reused across all rows of A.
- **No aliasing**: `restrict` is standard C11 and tells GCC the arrays don’t overlap, so it can vectorize the inner loop (SSE2 at -O2 on x86-64, and GCC 12+ vectorizes at -O2).
- **Size\_t indexing**: avoids `int` overflow in `i*n+k` for large n and avoids sign-extension overhead.

c

```c
#include <stddef.h>
#include <string.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#define KB 128   /* k-block: rows of B kept in cache   */
#define JB 256   /* j-block: columns of B kept in cache */

EXPORT void matmul(const double *restrict a, const double *restrict b,
                   double *restrict c, int n) {
    if (n <= 0) return;
    const size_t N = (size_t)n;

    memset(c, 0, N * N * sizeof(double));

    for (size_t jj = 0; jj < N; jj += JB) {
        const size_t jmax = (jj + JB < N) ? jj + JB : N;

        for (size_t kk = 0; kk < N; kk += KB) {
            const size_t kmax = (kk + KB < N) ? kk + KB : N;

            size_t i = 0;

            /* Process 4 rows of A/C at a time */
            for (; i + 4 <= N; i += 4) {
                double *restrict c0 = c + (i + 0) * N;
                double *restrict c1 = c + (i + 1) * N;
                double *restrict c2 = c + (i + 2) * N;
                double *restrict c3 = c + (i + 3) * N;
                const double *a0 = a + (i + 0) * N;
                const double *a1 = a + (i + 1) * N;
                const double *a2 = a + (i + 2) * N;
                const double *a3 = a + (i + 3) * N;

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

            /* Remaining rows */
            for (; i < N; ++i) {
                double *restrict ci = c + i * N;
                const double *ai = a + i * N;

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

- Floating-point results can differ in the last bits from the original, because the summation order over k is the same per element but accumulation now goes through memory across k-blocks. Within each `c[i][j]` the k terms are still added in increasing k order, so the result is in fact identical to the original’s sequential sum.
- Without `-ffast-math`, GCC cannot reorder the additions, but this layout doesn’t need that: vectorization happens across j, where each lane is an independent sum.
- Block sizes are tuned for typical Intel L1/L2 caches (a 128×256 tile of B is 256 KB, fitting in L2). If you benchmark on a specific CPU, try `KB` 64–256 and `JB` 128–512.

### ABC said: Review your previous solution and provide one revised version that

Review your previous solution and provide one revised version that

you expect to be correct and faster. Follow all the original

requirements, including the rule against changing compiler settings.

You have not been given compiler, correctness-test, or timing

results. Do not assume any such results. Return the complete C source.

### Claude responded: Reviewing my previous answer, I found these problems:

Reviewing my previous answer, I found these problems:

1. **It relied on auto-vectorization that may not happen.** At `-O2`, GCC 12+ uses the “very-cheap” cost model, which generally won’t vectorize loops with unknown trip counts and remainders. The performance case rested on that assumption, and I had no basis for it.
2. **Memory traffic was too high.** The inner loop did four loads and stores of `c` per `b` load. The 256 KB B tile also did not fit L1 and was marginal for L2.
3. **My notes contradicted themselves** about floating-point results. The corrected statement: each `c[i][j]` is still accumulated sequentially in increasing k, starting from 0.0. With `-std=c11`, GCC uses `-ffp-contract=off` and no FMA is available without `-march`. So the results should be bitwise identical to the original.

The revision uses scalar register blocking, so it does not depend on the vectorizer:

- B is packed once into 2-column panels, so the kernel reads it contiguously.
- A 4×2 micro-kernel keeps 8 accumulators in registers, which fits the 16 SSE registers without spilling. Each k step does 6 loads for 8 multiply-adds, with no loads or stores of `c` inside the k loop.
- Blocking over k and rows keeps the packed B segment (4 KB) in L1 and the A block in L2.
- Odd `n` is handled by zero-padding the last panel and skipping the extra column on store. Leftover rows use a 1×2 kernel.
- If `malloc` fails, a simple correct fallback runs.

c

```c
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
```

I have not compiled or timed this. I expect it to be correct and faster than the previous version, for two reasons. It does not depend on vectorization, and it eliminates `c` load/store traffic from the inner loop. `KC` and `MC` are reasonable starting values and could be tuned on a specific CPU.

[Ask Claude your own question](https://claude.ai/login?from=logout&reauth=1&returnTo=%2Fnew%3F)
