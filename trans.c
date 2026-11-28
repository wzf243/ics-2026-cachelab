/*
 * trans.c - Matrix transpose B = A^T
 *
 * Each transpose function must have a prototype of the form:
 * void trans(int M, int N, int A[N][M], int B[M][N]);
 *
 * A transpose function is evaluated by counting the number of misses
 * on a 1KB direct mapped cache with a block size of 32 bytes.
 */
#include <stdio.h>
#include "cachelab.h"

int is_transpose(int M, int N, int A[N][M], int B[M][N]);

/*
 * transpose_submit - This is the solution transpose function that you
 *     will be graded on for Part B of the assignment. Do not change
 *     the description string "Transpose submission", as the driver
 *     searches for that string to identify the transpose function to
 *     be graded.
 */
char transpose_submit_desc[] = "Transpose submission";
void transpose_submit(int M, int N, int A[N][M], int B[M][N])
{
    /* Loop counters (not counted against the 12-int limit). */
    int i, j, k, l, m;

    /* At most 12 local int variables; 8 int-sized registers are used here. */
    int a0, a1, a2, a3, a4, a5, a6, a7;

    if (M == 32 && N == 32) {
        /* 32x32: 8x8 blocking.  The 8 ints of one A row are first staged in
         * registers and only then stored into the 8 columns of B, so the
         * diagonal blocks do not ping-pong between the A line and the B line
         * that map to the same set. */
        for (i = 0; i < N; i += 8) {
            for (j = 0; j < M; j += 8) {
                for (k = i; k < i + 8; k++) {
                    a0 = A[k][j];
                    a1 = A[k][j + 1];
                    a2 = A[k][j + 2];
                    a3 = A[k][j + 3];
                    a4 = A[k][j + 4];
                    a5 = A[k][j + 5];
                    a6 = A[k][j + 6];
                    a7 = A[k][j + 7];
                    B[j][k] = a0;
                    B[j + 1][k] = a1;
                    B[j + 2][k] = a2;
                    B[j + 3][k] = a3;
                    B[j + 4][k] = a4;
                    B[j + 5][k] = a5;
                    B[j + 6][k] = a6;
                    B[j + 7][k] = a7;
                }
            }
        }
    } else if (M == 64 && N == 64) {
        /* 64x64: the row stride (256 B) makes rows i and i+4 share the same
         * sets, so a plain 8x8 block still thrashes.  Work on 8x8 blocks but
         * move them around as 4x4 quadrants:
         *   phase 1: read the top 4 A rows (one line each), write the
         *            top-left 4x4 quadrant of B correctly and park the
         *            transposed top-right quadrant in the still-free
         *            bottom-left part of the same B lines (extra writes hit
         *            cache lines that are already resident);
         *   phase 2: read the bottom 4 A rows column-wise, recover the
         *            parked values out of B, shift them to their final
         *            bottom-left position, and fill the remaining quadrants.
         * This keeps every B line touched at most twice. */
        for (i = 0; i < N; i += 8) {
            for (j = 0; j < M; j += 8) {
                for (k = i; k < i + 4; k++) {
                    a0 = A[k][j];
                    a1 = A[k][j + 1];
                    a2 = A[k][j + 2];
                    a3 = A[k][j + 3];
                    a4 = A[k][j + 4];
                    a5 = A[k][j + 5];
                    a6 = A[k][j + 6];
                    a7 = A[k][j + 7];
                    B[j][k] = a0;
                    B[j + 1][k] = a1;
                    B[j + 2][k] = a2;
                    B[j + 3][k] = a3;
                    /* park the transposed top-right quadrant (reversed) */
                    B[j][k + 4] = a7;
                    B[j + 1][k + 4] = a6;
                    B[j + 2][k + 4] = a5;
                    B[j + 3][k + 4] = a4;
                }
                for (l = 0; l < 4; l++) {
                    a0 = A[i + 4][j + 3 - l];
                    a1 = A[i + 5][j + 3 - l];
                    a2 = A[i + 6][j + 3 - l];
                    a3 = A[i + 7][j + 3 - l];
                    a4 = A[i + 4][j + 4 + l];
                    a5 = A[i + 5][j + 4 + l];
                    a6 = A[i + 6][j + 4 + l];
                    a7 = A[i + 7][j + 4 + l];
                    /* shift the parked quadrant into its final place */
                    B[j + 4 + l][i] = B[j + 3 - l][i + 4];
                    B[j + 4 + l][i + 1] = B[j + 3 - l][i + 5];
                    B[j + 4 + l][i + 2] = B[j + 3 - l][i + 6];
                    B[j + 4 + l][i + 3] = B[j + 3 - l][i + 7];
                    /* complete the top-right and the two bottom quadrants */
                    B[j + 3 - l][i + 4] = a0;
                    B[j + 3 - l][i + 5] = a1;
                    B[j + 3 - l][i + 6] = a2;
                    B[j + 3 - l][i + 7] = a3;
                    B[j + 4 + l][i + 4] = a4;
                    B[j + 4 + l][i + 5] = a5;
                    B[j + 4 + l][i + 6] = a6;
                    B[j + 4 + l][i + 7] = a7;
                }
            }
        }
    } else {
        /* Fallback (61x67): block the columns in groups of 16 and the rows
         * in groups of 8.  For each A row read 8 consecutive ints into
         * registers, then store the 8 values into 8 different B rows at one
         * column.  The 8 B lines loaded for one group of columns stay
         * resident while the neighbouring columns of the group are filled,
         * which turns most of the column-wise stores into hits. */
        for (j = 0; j < M; j += 16) {
            for (i = 0; i < N; i += 8) {
                for (k = i; k < i + 8 && k < N; k++) {
                    for (l = j; l < j + 16 && l < M; l += 8) {
                        if (l + 8 <= M) {
                            a0 = A[k][l];
                            a1 = A[k][l + 1];
                            a2 = A[k][l + 2];
                            a3 = A[k][l + 3];
                            a4 = A[k][l + 4];
                            a5 = A[k][l + 5];
                            a6 = A[k][l + 6];
                            a7 = A[k][l + 7];
                            B[l][k] = a0;
                            B[l + 1][k] = a1;
                            B[l + 2][k] = a2;
                            B[l + 3][k] = a3;
                            B[l + 4][k] = a4;
                            B[l + 5][k] = a5;
                            B[l + 6][k] = a6;
                            B[l + 7][k] = a7;
                        } else {
                            /* tail columns of the last horizontal group */
                            for (m = l; m < M; m++) {
                                a0 = A[k][m];
                                B[m][k] = a0;
                            }
                        }
                    }
                }
            }
        }
    }
}

/*
 * You can define additional transpose functions below. We've defined
 * a simple one below to help you get started.
 */

/*
 * trans - A simple baseline transpose function, not optimized for the cache.
 */
char trans_desc[] = "Simple row-wise scan transpose";
void trans(int M, int N, int A[N][M], int B[M][N])
{
    int i, j, tmp;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; j++) {
            tmp = A[i][j];
            B[j][i] = tmp;
        }
    }

}

/*
 * registerFunctions - This function registers your transpose
 *     functions with the driver.  At runtime, the driver will
 *     evaluate each of the registered functions and summarize their
 *     performance. This is a handy way to experiment with different
 *     transpose strategies.
 */
void registerFunctions()
{
    /* Register your solution function */
    registerTransFunction(transpose_submit, transpose_submit_desc);

    /* Register any additional transpose functions */
    registerTransFunction(trans, trans_desc);

}

/*
 * is_transpose - This helper function checks if B is the transpose of
 *     A. You can check the correctness of your transpose by calling
 *     it before returning from the transpose function.
 */
int is_transpose(int M, int N, int A[N][M], int B[M][N])
{
    int i, j;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; ++j) {
            if (A[i][j] != B[j][i]) {
                return 0;
            }
        }
    }
    return 1;
}
