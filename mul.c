/*
 * mul.c - Matrix multiply C = A * B
 *
 * Each multiply function must have a prototype of the form:
 * void mul(int M, int N, int A[N][M], int B[M][N], int C[N][N]);
 *
 * A multiply function is evaluated by counting the number of misses
 * on a 1KB direct mapped cache with a block size of 32 bytes.
 */
#include <stdio.h>
#include "cachelab.h"

int is_mul(int M, int N, int A[N][M], int B[M][N], int C[N][N]);

/*
 * mul_submit - This is the solution multiply function that you will be
 *     graded on for Part C of the assignment. Do not change the
 *     description string "Multiply submission", as the driver searches
 *     for that string to identify the multiply function to be graded.
 *     C starts out holding garbage, so every element of C must be written.
 *
 * Strategy (cache: 32 sets x 32-byte lines; A, B, C are 32x32 int row-major):
 *   - One 32-byte line of A (8 ints) is staged into 8 registers (a[8]).
 *     It costs 1 miss and is then reused by all four column blocks, so
 *     every A line is fetched exactly once (128 misses total).
 *   - One 32-byte line of C (8 ints) is accumulated in the other 8
 *     registers (s[8]).  C is therefore touched only once per
 *     (column block, k block) pass, i.e. with the minimum number of
 *     read-modify-write passes.
 *   - Rows are visited in the order r + 8*m (r = 0..7, m = 0..3).  Rows
 *     with the same r map to the same 4 cache sets, so the compulsory
 *     fetch of the next A line evicts an already dead C line instead of
 *     a still-needed B line.
 *   - k is processed in blocks of 8 (exactly one line of A / one row of
 *     B), so the 8 B lines used by a pass sit in 8 different sets and
 *     every B line is reused by many rows before being evicted.
 *
 * Local int variables: a[8] + s[8] = 16 (loop variables are not counted).
 */
char mul_submit_desc[] = "Multiply submission";
void mul_submit(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int a[8];   /* one staged 32-byte line of A */
    int s[8];   /* one output line of C, accumulated in registers */
    int bk, r, m, jb, k, dj;

    for (bk = 0; bk < M / 8; bk++) {           /* k blocks of 8 */
        for (r = 0; r < 8; r++) {              /* row set group */
            for (m = 0; m < N / 8; m++) {      /* rows r, r+8, r+16, ... */
                /* stage A[r+8m][8bk..8bk+7]: one line, one miss, reused 4x */
                for (k = 0; k < 8; k++)
                    a[k] = A[r + 8 * m][bk * 8 + k];
                for (jb = 0; jb < N / 8; jb++) {   /* column blocks of 8 */
                    for (k = 0; k < 8; k++)
                        s[k] = 0;
                    for (k = 0; k < 8; k++)
                        for (dj = 0; dj < 8; dj++)
                            s[dj] += a[k] * B[bk * 8 + k][jb * 8 + dj];
                    for (dj = 0; dj < 8; dj++) {
                        if (bk == 0)   /* first k block: C holds garbage */
                            C[r + 8 * m][jb * 8 + dj] = s[dj];
                        else
                            C[r + 8 * m][jb * 8 + dj] += s[dj];
                    }
                }
            }
        }
    }
}

/*
 * mul - A simple baseline multiply function, not optimized for the cache.
 */
char mul_desc[] = "Simple i-j-k multiply";
void mul(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int i, j, k, tmp;

    for (i = 0; i < N; i++) {
        for (j = 0; j < N; j++) {
            tmp = 0;
            for (k = 0; k < M; k++)
                tmp += A[i][k] * B[k][j];
            C[i][j] = tmp;
        }
    }
}

/*
 * registerFunctions - This function registers your multiply functions
 *     with the driver. At runtime, the driver will evaluate each of the
 *     registered functions and summarize their performance. This is a
 *     handy way to experiment with different multiply strategies.
 */
void registerFunctions()
{
    /* Register your solution function */
    registerMulFunction(mul_submit, mul_submit_desc);

    /* Register any additional multiply functions */
    registerMulFunction(mul, mul_desc);
}

/*
 * is_mul - This helper function checks if C is the product of A and B.
 *     You can check the correctness of your multiply by calling it
 *     before returning from the multiply function.
 */
int is_mul(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int i, j, k, num;

    for (i = 0; i < N; i++) {
        for (j = 0; j < N; j++) {
            num = 0;
            for (k = 0; k < M; k++)
                num += A[i][k] * B[k][j];
            if (num != C[i][j])
                return 0;
        }
    }
    return 1;
}
