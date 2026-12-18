# Extracted snapshot; may be incomplete

Source: https://claude.ai/share/be82d71e-cf70-4672-94ff-68540f3ea0b0

# H1/H2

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

- **Loop order i-k-j**: the inner loop walks both `b` and `c` contiguously (unit stride) instead of striding down a column of `b`, which was cache-hostile.
- **Cache blocking** over `k` and `j`, so the working set of `b` stays in L1/L2.
- **Register blocking**: 4 rows of `a` are processed at once, so each loaded `b` value is reused 4 times and loads and stores of `c` are amortized.
- **`restrict`** (standard C11) tells the compiler the arrays don’t alias, which allows vectorization at `-O2` without any pragmas or attributes.
- **Size\_t indexing** avoids repeated sign-extension and overflow in `i*n+k` for large `n`.

c

```c
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#include <stddef.h>

#define BK 128   /* k block: 128 rows of b slice */
#define BJ 256   /* j block: 256 doubles = 2 KB per row segment */

EXPORT void matmul(const double *restrict a, const double *restrict b,
                   double *restrict c, int n) {
    if (n <= 0) return;
    const size_t N = (size_t)n;

    /* zero C */
    for (size_t i = 0; i < N * N; ++i) c[i] = 0.0;

    for (size_t jj = 0; jj < N; jj += BJ) {
        const size_t jend = (jj + BJ < N) ? jj + BJ : N;
        for (size_t kk = 0; kk < N; kk += BK) {
            const size_t kend = (kk + BK < N) ? kk + BK : N;

            size_t i = 0;
            /* 4 rows of A/C at a time */
            for (; i + 4 <= N; i += 4) {
                double *restrict c0 = c + (i + 0) * N;
                double *restrict c1 = c + (i + 1) * N;
                double *restrict c2 = c + (i + 2) * N;
                double *restrict c3 = c + (i + 3) * N;
                const double *a0 = a + (i + 0) * N;
                const double *a1 = a + (i + 1) * N;
                const double *a2 = a + (i + 2) * N;
                const double *a3 = a + (i + 3) * N;

                for (size_t k = kk; k < kend; ++k) {
                    const double x0 = a0[k], x1 = a1[k];
                    const double x2 = a2[k], x3 = a3[k];
                    const double *restrict bk = b + k * N;
                    for (size_t j = jj; j < jend; ++j) {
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
                const double *ai = a + i * N;
                for (size_t k = kk; k < kend; ++k) {
                    const double x = ai[k];
                    const double *restrict bk = b + k * N;
                    for (size_t j = jj; j < jend; ++j)
                        ci[j] += x * bk[j];
                }
            }
        }
    }
}
```

Notes:

- Results can differ from the original in the last few bits, since the summation order over `k` is the same per element but the accumulation now goes through memory in blocks; for each `c[i][j]` the `k` terms are still added in increasing order, so the result is in fact bit-identical to the original sequential sum (assuming no FP contraction differences from the compiler).
- With GCC `-O2` (version 12+), the inner `j` loop auto-vectorizes to SSE2 at minimum; the restrict qualifiers are what make that safe.
- Block sizes (BK=128, BJ=256) put the `b` tile at 256 KB, suited to a typical L2; if you target a CPU with a small L2, lowering `BK` to 64 can help. For small `n` the blocking is a no-op and the code still runs efficiently.

### ABC said: Review your previous solution and provide one revised version that

Review your previous solution and provide one revised version that

you expect to be correct and faster. Follow all the original

requirements. Return the complete C source.

Execution feedback:

The code compiled on Windows using GCC 16.2.0 with -O2 -std=c11.

It passed correctness checks within a numerical tolerance for

matrix sizes 1, 3, 7, 16, and 31.

Median times over seven runs:

64 × 64: 0.0902 ms

128 × 128: 0.6817 ms

192 × 192: 2.3028 ms

These checks do not prove correctness for all inputs.

### Claude responded: Review of the previous version, and what the revision changes:

Review of the previous version, and what the revision changes:

- **Likely biggest problem:** I relied on GCC auto-vectorizing the inner `j` loop at `-O2`. Recent GCC uses the “very-cheap” cost model at `-O2`, which generally refuses to vectorize loops with an unknown trip count. The inner loop was probably scalar, and it also loaded and stored `c` from memory on every `k` step, adding memory traffic.
- **Block sizes:**`BK`/`BJ` were not tuned for the small sizes being measured (64–192).
- **New design:** a register-blocked micro-kernel that holds a 4×2 tile of `C` in 8 scalar accumulators and runs the whole `k` loop before storing once. This needs no vectorization and has 8 independent add chains to hide FP latency. `C` is never read back from memory.
- **Accuracy:** each `c[i][j]` is still summed in increasing `k` order starting from 0.0, so the result matches the original sequential sum. Because there is no `k` blocking, `C` needs no zeroing pass.
- **Edge cases:** leftover rows and an odd last column are handled explicitly, so any `n >= 1` works.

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
```

I haven’t compiled or benchmarked this version. I expect it to be faster mainly because the 4×2 tile keeps all accumulation in registers and does not depend on the vectorizer. For very large `n`, adding row-blocking of `A` could help further, but it is unlikely to matter at the sizes you measured.

[Ask Claude your own question](https://claude.ai/login?from=logout&reauth=1&returnTo=%2Fnew%3F)
