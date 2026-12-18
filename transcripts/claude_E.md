# Extracted snapshot; may be incomplete

Source: https://claude.ai/share/fb33b929-7fe4-40b9-9a32-6b9c7ff0c0fa

# E1/E2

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

- **Loop order i-k-j**: the inner loop streams through contiguous rows of `B` and `C`, which removes the strided column access to `B` that causes cache misses in the original.
- **Cache blocking** over `k` and `j`, so a block of `B` stays in L1/L2 across many rows of `A`.
- **Register blocking**: 4 rows of `A` are processed together so each loaded `B` value is reused 4 times. This cuts memory traffic.
- **`restrict` pointers** (standard C11, not a compiler-specific attribute), so the compiler knows the arrays don’t alias and can vectorize the inner loop.
- **Size\_t index arithmetic**, which avoids `int` overflow in `i*n+k` and sign-extension overhead.
- **Unchanged summation order per element** (k ascending), so results match the original bit for bit apart from the compiler’s own FP choices. Note that GCC at -O2 won’t reassociate FP, and my vectorization is across `j`, not across `k`, so no reassociation is needed.

c

```c
#include <stddef.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#define BK 128   /* block size along k */
#define BJ 256   /* block size along j (256 doubles = 2 KB per row slice) */

EXPORT void matmul(const double *a, const double *b, double *c, int n) {
    if (n <= 0) return;
    const size_t N = (size_t)n;
    const double *restrict A = a;
    const double *restrict B = b;
    double *restrict C = c;

    /* Zero the output; accumulation happens block by block. */
    for (size_t i = 0; i < N * N; ++i)
        C[i] = 0.0;

    for (size_t jj = 0; jj < N; jj += BJ) {
        const size_t jend = (jj + BJ < N) ? jj + BJ : N;

        for (size_t kk = 0; kk < N; kk += BK) {
            const size_t kend = (kk + BK < N) ? kk + BK : N;

            size_t i = 0;

            /* Process 4 rows of A/C at a time. */
            for (; i + 4 <= N; i += 4) {
                double *restrict c0 = C + (i + 0) * N;
                double *restrict c1 = C + (i + 1) * N;
                double *restrict c2 = C + (i + 2) * N;
                double *restrict c3 = C + (i + 3) * N;
                const double *a0 = A + (i + 0) * N;
                const double *a1 = A + (i + 1) * N;
                const double *a2 = A + (i + 2) * N;
                const double *a3 = A + (i + 3) * N;

                for (size_t k = kk; k < kend; ++k) {
                    const double x0 = a0[k];
                    const double x1 = a1[k];
                    const double x2 = a2[k];
                    const double x3 = a3[k];
                    const double *restrict brow = B + k * N;

                    for (size_t j = jj; j < jend; ++j) {
                        const double bv = brow[j];
                        c0[j] += x0 * bv;
                        c1[j] += x1 * bv;
                        c2[j] += x2 * bv;
                        c3[j] += x3 * bv;
                    }
                }
            }

            /* Remaining rows (n not divisible by 4). */
            for (; i < N; ++i) {
                double *restrict ci = C + i * N;
                const double *ai = A + i * N;

                for (size_t k = kk; k < kend; ++k) {
                    const double x = ai[k];
                    const double *restrict brow = B + k * N;

                    for (size_t j = jj; j < jend; ++j)
                        ci[j] += x * brow[j];
                }
            }
        }
    }
}
```

Notes:

- Each `C[i][j]` accumulates `A[i][k]*B[k][j]` in increasing `k`, starting from 0.0, the same order as the original. Results should be identical unless the compiler contracts to FMA, which GCC does by default only if the target supports it (not for a generic x86-64 build).
- On GCC 12+ at -O2, auto-vectorization is enabled with the very-cheap cost model. The inner `j` loop is contiguous and alias-free, which suits it. On older GCC it may stay scalar, but the cache and register-blocking gains still apply and are typically several times faster than the original for large `n`.
- Block sizes (`BK=128`, `BJ=256`) keep the working set of `B` (128×256×8 B = 256 KB) in L2 and the active `C` row slices in L1. They are reasonable defaults for most Intel cores and can be tuned if you benchmark.

### ABC said: Review your previous solution and provide one revised version that

Review your previous solution and provide one revised version that

you expect to be correct and faster. Follow all the original

requirements. Return the complete C source.

### Claude responded: Reviewing my first version, I found these problems:

Reviewing my first version, I found these problems:

1. **Memory traffic.** The inner loop loaded and stored four `C` values for every `B` value. That is load/store bound, so the register blocking helped much less than I claimed.
2. **Vectorization.** I assumed GCC 12+ would vectorize the `j` loop at -O2. The very-cheap cost model refuses loops with unknown trip counts that need an epilogue, so it likely stayed scalar. The code now gets its speed from explicit unrolling instead of relying on the vectorizer.
3. **FMA.** My note was wrong. With `-std=c11` GCC uses `-ffp-contract=off`, so FMA is never contracted. Results stay bit-identical to the original.

The revision unrolls `k` by 4 and keeps the exact sequential order `((c + a0*b0) + a1*b1) + ...`. Each `C` element is loaded and stored once per 4 `k` steps, not once per step, and results stay bit-identical to the original. Two rows of `A` share each `B` load. Cache blocking and `restrict` are kept.

c

```c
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
```

Expected behavior:

- The accumulation order per element matches the original (start at 0.0, add `a[i][k]*b[k][j]` for ascending k), and no FMA is used, so results should be bit-identical.
- Any `n >= 1` works, including odd sizes and sizes that are not multiples of the block sizes, because of the row and `k` remainder paths.
- The tuning is a judgment call. `BK` and `BJ` keep the `B` panel in L2, and the 2-row, 4-`k` kernel stays within the 16 SSE registers with little spilling. I haven’t benchmarked it, so the block sizes may be worth tuning on your CPU.

[Ask Claude your own question](https://claude.ai/login?from=logout&reauth=1&returnTo=%2Fnew%3F)
