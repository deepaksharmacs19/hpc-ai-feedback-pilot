# Extracted snapshot; may be incomplete

Source: https://claude.ai/share/14b455b9-809d-42b7-bf5a-17ead56317a7

# G1/G2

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

Here is an optimized version. The key changes:

- **Loop order i-k-j**: the inner loop walks `b` and `c` with stride 1, eliminating the cache-hostile column access of `b`.
- **Cache blocking**: tiles keep the working set of `b` and `c` in L1/L2.
- **Register blocking (2 rows of A at a time)**: each loaded `b[k][j]` is reused for two rows of `c`.
- **`restrict` pointers** (standard C11): tells GCC the arrays do not overlap, so it can vectorize without alias checks.
- **`size_t` indexing**: avoids `int` overflow in `i*n+k` for large n and lets GCC use simple pointer arithmetic.
- **Accumulation order**: with i-k-j, each `c[i][j]` still accumulates over k in increasing order, so results match the original bit-for-bit (no reassociation of the sum).

c

```c
#include <stddef.h>
#include <string.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#define BK 128   /* block over k */
#define BJ 256   /* block over j: 256 doubles = 2 KB per row segment */

EXPORT void matmul(const double *a, const double *b, double *c, int n) {
    if (n <= 0) return;

    const size_t N = (size_t)n;
    const double *restrict A = a;
    const double *restrict B = b;
    double *restrict C = c;

    memset(C, 0, N * N * sizeof(double));

    for (size_t jj = 0; jj < N; jj += BJ) {
        size_t jmax = jj + BJ < N ? jj + BJ : N;
        size_t jlen = jmax - jj;

        for (size_t kk = 0; kk < N; kk += BK) {
            size_t kmax = kk + BK < N ? kk + BK : N;

            size_t i = 0;
            /* Process two rows of C at once */
            for (; i + 1 < N; i += 2) {
                double *restrict c0 = C + i * N + jj;
                double *restrict c1 = c0 + N;
                const double *a0 = A + i * N;
                const double *a1 = a0 + N;

                for (size_t k = kk; k < kmax; ++k) {
                    const double x0 = a0[k];
                    const double x1 = a1[k];
                    const double *restrict bk = B + k * N + jj;
                    for (size_t j = 0; j < jlen; ++j) {
                        const double bv = bk[j];
                        c0[j] += x0 * bv;
                        c1[j] += x1 * bv;
                    }
                }
            }
            /* Leftover odd row */
            for (; i < N; ++i) {
                double *restrict c0 = C + i * N + jj;
                const double *a0 = A + i * N;
                for (size_t k = kk; k < kmax; ++k) {
                    const double x0 = a0[k];
                    const double *restrict bk = B + k * N + jj;
                    for (size_t j = 0; j < jlen; ++j)
                        c0[j] += x0 * bk[j];
                }
            }
        }
    }
}
```

Notes:

- At `-O2` with recent GCC (12+), the inner `j` loops are auto-vectorized; on older GCC they still run as efficient scalar code with the improved memory access pattern. I deliberately avoided intrinsics, pragmas, and `-ffast-math`-dependent tricks, as required.
- Floating-point addition order per output element is unchanged (k ascending), so results are identical to the naive version, apart from the possibility of FMA contraction, which GCC may apply under its default `-ffp-contract=fast` only if the target supports FMA (not the case with default x86-64 flags).
- For tiny matrices the blocking overhead is negligible because the loops degenerate to a single block.

### ABC said: Review your previous solution and provide one revised version that

Review your previous solution and provide one revised version that

you expect to be correct and faster. Follow all the original

requirements. Return the complete C source.

### Claude responded: Reviewing my first version, I found three problems:

Reviewing my first version, I found three problems:

1. **My vectorization claim was wrong.** At `-O2` GCC 12+ uses the “very-cheap” cost model, which refuses to vectorize loops with an unknown trip count (`jlen`) that need an epilogue. The inner loops were therefore most likely scalar, and each element cost 3 loads and 2 stores for only 4 flops. That made the kernel load/store-bound, with `C` re-read and re-written for every `k`.
2. **The k-blocking added traffic.** It forced `C` to be reloaded and stored once per k-block.
3. **Strided `B` rows** were reused only weakly.

The revision keeps accumulators in registers. Each 2×4 tile of `C` is held in 8 scalar locals and summed over the full k range, so there are no `C` loads or stores in the hot loop. That is 6 loads for 8 multiplies and 8 adds, and it fits the 16 XMM registers without spilling. `B` is processed in column panels so the panel stays in L2 and is reused by every row pair. Each element still accumulates `0.0 + a*b` in ascending k, so results are bit-identical to the original.

c

```c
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
```

Notes:

- **Correctness:** every output element is computed exactly once as `((0.0 + a0*b0) + a1*b1) + …`, the same order as the original. This holds for all n, including odd n and n not divisible by 4 or 64. The `n <= 0` guard avoids undefined behavior.
- **Aliasing:** the arrays are guaranteed not to overlap, and because the accumulators live in locals, the compiler does not need `restrict` to keep them in registers. I dropped the redundant `restrict` locals and the `memset` pass over `C`, which saves one full write of `C`.
- **FMA:** the baseline x86-64 target has no FMA, so no contraction changes results.
- **Limitation:** for very large n (panel of `B` larger than L2), speed falls off. Adding row blocking over `i` would help, but I kept the loop structure simple to preserve exact summation order and avoid `C` reloads.

[Ask Claude your own question](https://claude.ai/login?from=logout&reauth=1&returnTo=%2Fnew%3F)
