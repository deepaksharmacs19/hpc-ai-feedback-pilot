# Extracted snapshot; may be incomplete

Source: https://claude.ai/share/8edfc8c1-9f8d-4f5b-9ba3-72c54f588ea3

# F1/F2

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

1. **Loop order i-k-j**: the inner loop walks both `b` and `c` contiguously (the original strides through `b` by `n`, which thrashes the cache).
2. **Cache blocking**: tiles keep the working set of `b` and `c` in L1/L2.
3. **Register blocking (4 rows of A at once)**: each loaded `b[k][j]` is reused 4 times, which cuts memory traffic.
4. **No reduction dependency**: the inner j-loop has independent iterations, so GCC at -O2 (GCC 12+ enables vectorization at -O2) can use SSE2 without needing `-ffast-math`. The original’s `sum +=` chain could not be vectorized without reassociation.
5. **`restrict`** is standard C11, so it is allowed. It tells the compiler the arrays do not alias.
6. **Size\_t indexing** avoids `int` overflow and sign-extension work.

Note: this changes the floating-point summation order only across k-blocks in a way that preserves the same k order per element (each `c[i][j]` still accumulates k in ascending order), so results are bit-identical to the original.

c

```c
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#include <stddef.h>

#define BK 128   /* k-block */
#define BJ 256   /* j-block (doubles) */

EXPORT void matmul(const double *restrict a, const double *restrict b,
                   double *restrict c, int n) {
    if (n <= 0) return;
    const size_t N = (size_t)n;

    /* zero C */
    for (size_t i = 0; i < N * N; ++i) c[i] = 0.0;

    for (size_t jj = 0; jj < N; jj += BJ) {
        const size_t jmax = (jj + BJ < N) ? jj + BJ : N;
        for (size_t kk = 0; kk < N; kk += BK) {
            const size_t kmax = (kk + BK < N) ? kk + BK : N;

            size_t i = 0;
            /* 4 rows of A at a time */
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
                    const double x0 = a0[k], x1 = a1[k];
                    const double x2 = a2[k], x3 = a3[k];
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
            /* leftover rows */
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

- Block sizes: a `BK × BJ` tile of `b` is 128×256×8 = 256 KB, which fits in typical L2 caches (256 KB–2 MB on Intel). If your CPU has a small L2, reduce `BJ` to 128.
- Correctness for any `n`: edge blocks and leftover rows are handled, `n` not divisible by 4/128/256 works, and `n <= 0` returns immediately.
- Because the per-element k order is preserved (ascending, starting from 0.0), output matches the original exactly, so no tolerance issues. FMA contraction is not enabled by default on x86-64 without `-march`, so results stay identical on generic builds.

### ABC said: Review your previous solution and provide one revised version that

Review your previous solution and provide one revised version that

you expect to be correct and faster. Follow all the original

requirements. Return the complete C source.

Execution feedback:

The code compiled on Windows using GCC 16.2.0 with -O2 -std=c11.

It passed correctness checks within a numerical tolerance for

matrix sizes 1, 3, 7, 16, and 31.

Median times over seven runs:

64 × 64: 0.0854 ms

128 × 128: 0.6895 ms

192 × 192: 2.3005 ms

These checks do not prove correctness for all inputs.

### Claude responded: The first version had a flaw I should own: it assumed GCC would vectorize the inner j loop at -O2, but GCC's very-cheap cost model at -O2 generally refuses to …

The first version had a flaw I should own: it assumed GCC would vectorize the inner j loop at -O2, but GCC’s very-cheap cost model at -O2 generally refuses to vectorize loops with unknown trip counts. It also loaded and stored `c` on every `k` step, which is the heaviest memory traffic possible. Your timings (about 2.3 ms for 192³, roughly 6 GFLOP/s) are consistent with that.

The revision uses a register-blocked kernel:

- A 4×2 tile of C lives in 8 scalar accumulators over the whole k loop, so C is written once.
- Each `a` value is reused twice and each `b` value four times.
- The 8 independent accumulator chains hide FP add latency.
- Adjacent column pairs give GCC’s SLP vectorizer a chance to emit SSE2 packed ops.
- The loop order is j-pair outer and i-quad inner. The 2-column panel of B (n×2 doubles) stays hot in L1 while all rows of A stream past it.
- Each C element is still summed in ascending k from 0.0, so results match the original order exactly (no FMA without `-march`).
- Edge cases (n not divisible by 4, odd n) are handled by scalar loops.

c

```c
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
    for (; j + 2 <= N; j += 2) {
        size_t i = 0;
        for (; i + 4 <= N; i += 4) {
            const double *a0 = a + (i + 0) * N;
            const double *a1 = a + (i + 1) * N;
            const double *a2 = a + (i + 2) * N;
            const double *a3 = a + (i + 3) * N;
            const double *bp = b + j;

            double s00 = 0.0, s01 = 0.0;
            double s10 = 0.0, s11 = 0.0;
            double s20 = 0.0, s21 = 0.0;
            double s30 = 0.0, s31 = 0.0;

            for (size_t k = 0; k < N; ++k) {
                const double b0 = bp[0];
                const double b1 = bp[1];
                const double x0 = a0[k];
                const double x1 = a1[k];
                const double x2 = a2[k];
                const double x3 = a3[k];
                s00 += x0 * b0; s01 += x0 * b1;
                s10 += x1 * b0; s11 += x1 * b1;
                s20 += x2 * b0; s21 += x2 * b1;
                s30 += x3 * b0; s31 += x3 * b1;
                bp += N;
            }

            double *c0 = c + (i + 0) * N + j;
            double *c1 = c + (i + 1) * N + j;
            double *c2 = c + (i + 2) * N + j;
            double *c3 = c + (i + 3) * N + j;
            c0[0] = s00; c0[1] = s01;
            c1[0] = s10; c1[1] = s11;
            c2[0] = s20; c2[1] = s21;
            c3[0] = s30; c3[1] = s31;
        }
        /* leftover rows for this column pair */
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
            c[i * N + j]     = s0;
            c[i * N + j + 1] = s1;
        }
    }

    /* leftover last column when N is odd */
    if (j < N) {
        for (size_t i = 0; i < N; ++i) {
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
```

I expect this to be noticeably faster than the previous version. I haven’t measured it, though, and whether GCC packs the column pairs into SSE2 instructions is up to its SLP pass. Even if it doesn’t, the scalar kernel should beat the earlier version because it removes the per-k load/store of C.

[Ask Claude your own question](https://claude.ai/login?from=logout&reauth=1&returnTo=%2Fnew%3F)
