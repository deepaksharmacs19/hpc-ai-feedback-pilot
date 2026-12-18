# Extracted snapshot; may be incomplete

Source: https://claude.ai/share/1e92b2f9-ff32-45a1-b8b1-f9919f4165bc

# Claude

B1/B2

**Shared by ABC.** This is a copy of a chat between Claude and ABC. Content may include unverified or unsafe content that does not represent the views of Anthropic. Shared snapshot may contain attachments and data not displayed here.

### ABC said: You are helping with a programming experiment.

You are helping with a programming experiment.

Optimize the following C function for execution speed on a Windows

computer with an Intel CPU. The code will be compiled using GCC with

-O2 and -std=c11.

Requirements:

\- Preserve the function name and signature.

\- Preserve the EXPORT definition so the function can be loaded from

a Windows DLL.

\- Compute C = A × B for row-major n × n matrices of doubles.

\- The arrays do not overlap.

\- Correctness matters; do not hardcode results or assume a specific

matrix size.

\- Use standard C. Do not use external libraries or multithreading.

\- Return the complete C source code.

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

Here is an optimized version. The main changes are:

1. **Loop reordering (i-k-j):** the inner loop now walks `b` and `c` contiguously instead of striding down a column of `b`, which removes the cache-miss problem of the naive version.
2. **Cache blocking:** tiling over `k` and `j` keeps the working set of `b` and `c` in L1/L2 cache for large matrices.
3. **Register blocking (4 rows of A at a time):** each loaded element of `b` is reused for four rows of `c`, cutting memory traffic per flop.
4. **`restrict` pointers and hoisted indices:** lets GCC auto-vectorize and avoid redundant loads. At `-O2` newer GCC versions vectorize simple loops, and the unrolled structure helps either way.
5. **Same summation semantics:** results may differ from the naive version in the last bits, since the order of floating-point additions differs, but each `c[i][j]` is still the sum of the same n products.

c

```c
#include <stddef.h>
#include <string.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

#define BK 128   /* block size along k */
#define BJ 256   /* block size along j (256 doubles = 2KB row segment) */

EXPORT void matmul(const double *a, const double *b, double *c, int n) {
    if (n <= 0) return;

    const size_t N = (size_t)n;

    /* Zero the output; we accumulate into it. */
    memset(c, 0, N * N * sizeof(double));

    for (size_t jj = 0; jj < N; jj += BJ) {
        size_t jmax = (jj + BJ < N) ? jj + BJ : N;

        for (size_t kk = 0; kk < N; kk += BK) {
            size_t kmax = (kk + BK < N) ? kk + BK : N;

            size_t i = 0;

            /* Process 4 rows of A/C at a time. */
            for (; i + 4 <= N; i += 4) {
                const double *restrict a0 = a + (i + 0) * N;
                const double *restrict a1 = a + (i + 1) * N;
                const double *restrict a2 = a + (i + 2) * N;
                const double *restrict a3 = a + (i + 3) * N;
                double *restrict c0 = c + (i + 0) * N;
                double *restrict c1 = c + (i + 1) * N;
                double *restrict c2 = c + (i + 2) * N;
                double *restrict c3 = c + (i + 3) * N;

                for (size_t k = kk; k < kmax; ++k) {
                    const double *restrict bk = b + k * N;
                    const double a0k = a0[k];
                    const double a1k = a1[k];
                    const double a2k = a2[k];
                    const double a3k = a3[k];

                    for (size_t j = jj; j < jmax; ++j) {
                        const double bv = bk[j];
                        c0[j] += a0k * bv;
                        c1[j] += a1k * bv;
                        c2[j] += a2k * bv;
                        c3[j] += a3k * bv;
                    }
                }
            }

            /* Remaining rows (n not a multiple of 4). */
            for (; i < N; ++i) {
                const double *restrict ai = a + i * N;
                double *restrict ci = c + i * N;

                for (size_t k = kk; k < kmax; ++k) {
                    const double *restrict bk = b + k * N;
                    const double aik = ai[k];

                    for (size_t j = jj; j < jmax; ++j) {
                        ci[j] += aik * bk[j];
                    }
                }
            }
        }
    }
}
```

Notes:

- **Why it’s faster:** the original strides through `b` with step `n` in the inner loop, which touches a new cache line on nearly every iteration. The new version streams through contiguous memory, and the 4-row blocking gives 4 FMAs-worth of work per `b` load.
- **Block sizes:**`BK=128`, `BJ=256` gives a `b` tile of about 256 KB (fits in L2 on most Intel CPUs), while the active `c` row segments (4 × 2 KB) stay in L1. If you can benchmark on the target machine, try `BJ` of 128 to 512 and `BK` of 64 to 256.
- **Flags:** you are limited to `-O2 -std=c11`, so I did not use intrinsics or `-march=native`. If you are later allowed `-O3 -march=native` (or `-mavx2 -mfma`), the inner `j` loop will vectorize much more aggressively with no code changes.
- **Edge cases:**`n <= 0` returns immediately, and sizes that are not multiples of the block sizes are handled by the `jmax`/`kmax` clamps and the remainder-row loop.
- **Rounding:** because the accumulation order across `k` blocks differs from the original, results can differ by tiny floating-point rounding amounts. If you need bit-identical output to the naive version, say so and I can provide a variant that preserves the exact per-element summation order.

### ABC said: I compiled your code on Windows using GCC 16.2.0 with

I compiled your code on Windows using GCC 16.2.0 with

-O2 -std=c11.

The code passed correctness checks for matrix sizes:

1, 3, 7, 16, and 31.

I measured seven runs for each of these sizes. The median times were:

64 × 64: 0.0661 ms

128 × 128: 0.4963 ms

192 × 192: 1.6421 ms

These checks do not prove correctness for all inputs.

Using this feedback, provide one revised version that you expect

to be correct and faster. Follow all the original requirements.

Return the complete C source.

### Claude responded: This revision targets the likely bottleneck in the first version.

This revision targets the likely bottleneck in the first version. Your timings work out to about 8 to 8.6 GFLOP/s at every size, which is flat and consistent with scalar code. At `-O2`, GCC’s “very-cheap” vectorizer cost model usually refuses to vectorize loops with an unknown trip count, like my `j` loop. The previous version also reloaded and re-stored `c` on every `k` step.

Changes in this version:

1. **Register-blocked 4×4 micro-kernel.** Sixteen accumulators live in registers across the whole `k` loop, so `c` is written once per element. The inner loop does 8 loads for 32 flops instead of load/store traffic on `c`.
2. **Fixed-size inner loops (4 columns).** The compile-time trip count lets GCC’s SLP vectorizer turn them into SSE2 2-wide operations even at `-O2`.
3. **Packed B panels.** Four columns of `b` are copied into a contiguous buffer, so the `k` loop reads sequentially. This also avoids the cache-set conflicts that power-of-two sizes like 64 and 128 cause with strided access.
4. **Same summation order as the original.** Each `c[i][j]` is accumulated from 0.0 over `k` in ascending order, so the results should be bit-identical to the naive version. Without `-mfma`, GCC will not fuse the multiply-add.
5. **Edge handling.** Leftover rows (`n % 4`) use a 1×4 kernel and leftover columns use a plain dot product. If `malloc` fails, the function falls back to the naive loop.

c

```c
#include <stddef.h>
#include <stdlib.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

EXPORT void matmul(const double *a, const double *b, double *c, int n) {
    if (n <= 0) return;
    const size_t N = (size_t)n;

    double *bp = (double *)malloc(N * 4 * sizeof(double));
    if (!bp) {
        /* Fallback: simple correct version. */
        for (size_t i = 0; i < N; ++i)
            for (size_t j = 0; j < N; ++j) {
                double sum = 0.0;
                for (size_t k = 0; k < N; ++k)
                    sum += a[i * N + k] * b[k * N + j];
                c[i * N + j] = sum;
            }
        return;
    }

    const size_t N4 = N & ~(size_t)3;   /* columns/rows handled in blocks of 4 */

    for (size_t j0 = 0; j0 < N4; j0 += 4) {
        /* Pack 4 columns of B into a contiguous k-major panel. */
        for (size_t k = 0; k < N; ++k) {
            const double *src = b + k * N + j0;
            double *dst = bp + k * 4;
            dst[0] = src[0];
            dst[1] = src[1];
            dst[2] = src[2];
            dst[3] = src[3];
        }

        size_t i = 0;
        for (; i + 4 <= N; i += 4) {
            const double *restrict a0 = a + (i + 0) * N;
            const double *restrict a1 = a + (i + 1) * N;
            const double *restrict a2 = a + (i + 2) * N;
            const double *restrict a3 = a + (i + 3) * N;

            double s0[4] = {0.0, 0.0, 0.0, 0.0};
            double s1[4] = {0.0, 0.0, 0.0, 0.0};
            double s2[4] = {0.0, 0.0, 0.0, 0.0};
            double s3[4] = {0.0, 0.0, 0.0, 0.0};

            const double *restrict p = bp;
            for (size_t k = 0; k < N; ++k, p += 4) {
                const double x0 = a0[k], x1 = a1[k], x2 = a2[k], x3 = a3[k];
                for (int t = 0; t < 4; ++t) {
                    const double bv = p[t];
                    s0[t] += x0 * bv;
                    s1[t] += x1 * bv;
                    s2[t] += x2 * bv;
                    s3[t] += x3 * bv;
                }
            }

            double *c0 = c + (i + 0) * N + j0;
            double *c1 = c + (i + 1) * N + j0;
            double *c2 = c + (i + 2) * N + j0;
            double *c3 = c + (i + 3) * N + j0;
            for (int t = 0; t < 4; ++t) {
                c0[t] = s0[t];
                c1[t] = s1[t];
                c2[t] = s2[t];
                c3[t] = s3[t];
            }
        }

        /* Leftover rows (n % 4): 1x4 kernel. */
        for (; i < N; ++i) {
            const double *restrict ai = a + i * N;
            double s[4] = {0.0, 0.0, 0.0, 0.0};
            const double *restrict p = bp;
            for (size_t k = 0; k < N; ++k, p += 4) {
                const double x = ai[k];
                for (int t = 0; t < 4; ++t)
                    s[t] += x * p[t];
            }
            double *ci = c + i * N + j0;
            for (int t = 0; t < 4; ++t)
                ci[t] = s[t];
        }
    }

    /* Leftover columns (n % 4): plain dot products, same summation order. */
    for (size_t j = N4; j < N; ++j) {
        for (size_t i = 0; i < N; ++i) {
            const double *ai = a + i * N;
            double sum = 0.0;
            for (size_t k = 0; k < N; ++k)
                sum += ai[k] * b[k * N + j];
            c[i * N + j] = sum;
        }
    }

    free(bp);
}
```

Notes:

- **Correctness:** this version doesn’t depend on block sizes, and sizes that aren’t multiples of 4 go through the remainder paths. Your test sizes 1, 3, 7, 31 exercise those, and 16 exercises the pure 4×4 path.
- **Expected gain:** if the SLP vectorizer fires, I’d expect a clear improvement over the ~8.5 GFLOP/s you measured. If GCC 16 keeps the kernel scalar, I’d still expect a modest gain from removing the `c` read-modify-write and from the packed, sequential `b` access.
- **Next steps if allowed:**`-O3 -march=native` (or `-mavx2 -mfma`) would let the same kernel use wider vectors. Note that FMA would change rounding slightly, so results would no longer match the naive version bit for bit.

[Ask Claude your own question](https://claude.ai/login?from=logout&reauth=1&returnTo=%2Fnew%3F)
