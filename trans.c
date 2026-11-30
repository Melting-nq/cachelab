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
    int i, j, k, c, bi, bj;
    int t0, t1, t2, t3, t4, t5, t6, t7;

    if (N == 32 && M == 32) {
        for (i = 0; i < 32; i += 8)
            for (j = 0; j < 32; j += 8)
                for (k = i; k < i + 8; k++) {
                    t0 = A[k][j + 0];
                    t1 = A[k][j + 1];
                    t2 = A[k][j + 2];
                    t3 = A[k][j + 3];
                    t4 = A[k][j + 4];
                    t5 = A[k][j + 5];
                    t6 = A[k][j + 6];
                    t7 = A[k][j + 7];
                    B[j + 0][k] = t0;
                    B[j + 1][k] = t1;
                    B[j + 2][k] = t2;
                    B[j + 3][k] = t3;
                    B[j + 4][k] = t4;
                    B[j + 5][k] = t5;
                    B[j + 6][k] = t6;
                    B[j + 7][k] = t7;
                }
    } else if (N == 64 && M == 64) {
        for (i = 0; i < 64; i += 8) {
            /* 1. Handle the diagonal block (i, i) first. Its upper/lower
             * halves share the same four cache sets as the target, so we
             * stage the lower half in a neighbouring block of B. */
            j = (i == 0) ? 8 : 0;

            /* Stage the lower 4x8 half of A into B[i..i+3][j..j+7]. */
            for (bi = i; bi < i + 4; bi++) {
                t0 = A[bi + 4][i + 0];
                t1 = A[bi + 4][i + 1];
                t2 = A[bi + 4][i + 2];
                t3 = A[bi + 4][i + 3];
                t4 = A[bi + 4][i + 4];
                t5 = A[bi + 4][i + 5];
                t6 = A[bi + 4][i + 6];
                t7 = A[bi + 4][i + 7];
                B[bi][j + 0] = t0;
                B[bi][j + 1] = t1;
                B[bi][j + 2] = t2;
                B[bi][j + 3] = t3;
                B[bi][j + 4] = t4;
                B[bi][j + 5] = t5;
                B[bi][j + 6] = t6;
                B[bi][j + 7] = t7;
            }
            /* Transpose the two 4x4 halves staged in B[i..i+3][j..j+7]. */
            for (bi = 0; bi < 4; bi++)
                for (bj = bi + 1; bj < 4; bj++) {
                    t0 = B[i + bi][j + bj];
                    B[i + bi][j + bj] = B[i + bj][j + bi];
                    B[i + bj][j + bi] = t0;
                    t0 = B[i + bi][j + bj + 4];
                    B[i + bi][j + bj + 4] = B[i + bj][j + bi + 4];
                    B[i + bj][j + bi + 4] = t0;
                }
            /* Copy the upper 4x8 half of A into B[i..i+3][i..i+7]. */
            for (bi = i; bi < i + 4; bi++) {
                t0 = A[bi][i + 0];
                t1 = A[bi][i + 1];
                t2 = A[bi][i + 2];
                t3 = A[bi][i + 3];
                t4 = A[bi][i + 4];
                t5 = A[bi][i + 5];
                t6 = A[bi][i + 6];
                t7 = A[bi][i + 7];
                B[bi][i + 0] = t0;
                B[bi][i + 1] = t1;
                B[bi][i + 2] = t2;
                B[bi][i + 3] = t3;
                B[bi][i + 4] = t4;
                B[bi][i + 5] = t5;
                B[bi][i + 6] = t6;
                B[bi][i + 7] = t7;
            }
            /* Transpose the two 4x4 halves in B[i..i+3][i..i+7]. */
            for (bi = i; bi < i + 4; bi++)
                for (bj = bi + 1; bj < i + 4; bj++) {
                    t0 = B[bi][bj];
                    B[bi][bj] = B[bj][bi];
                    B[bj][bi] = t0;
                    t0 = B[bi][bj + 4];
                    B[bi][bj + 4] = B[bj][bi + 4];
                    B[bj][bi + 4] = t0;
                }
            /* Swap the staged lower-left into the upper-right corner. */
            for (bi = 0; bi < 4; bi++) {
                t0 = B[i + bi][i + 4];
                t1 = B[i + bi][i + 5];
                t2 = B[i + bi][i + 6];
                t3 = B[i + bi][i + 7];
                B[i + bi][i + 4] = B[i + bi][j + 0];
                B[i + bi][i + 5] = B[i + bi][j + 1];
                B[i + bi][i + 6] = B[i + bi][j + 2];
                B[i + bi][i + 7] = B[i + bi][j + 3];
                B[i + bi][j + 0] = t0;
                B[i + bi][j + 1] = t1;
                B[i + bi][j + 2] = t2;
                B[i + bi][j + 3] = t3;
            }
            /* Move the staged lower half into B[i+4..i+7][i..i+7]. */
            for (bi = 0; bi < 4; bi++) {
                B[i + bi + 4][i + 0] = B[i + bi][j + 0];
                B[i + bi + 4][i + 1] = B[i + bi][j + 1];
                B[i + bi + 4][i + 2] = B[i + bi][j + 2];
                B[i + bi + 4][i + 3] = B[i + bi][j + 3];
                B[i + bi + 4][i + 4] = B[i + bi][j + 4];
                B[i + bi + 4][i + 5] = B[i + bi][j + 5];
                B[i + bi + 4][i + 6] = B[i + bi][j + 6];
                B[i + bi + 4][i + 7] = B[i + bi][j + 7];
            }

            /* 2. All non-diagonal blocks (i, j) with j != i. */
            for (j = 0; j < 64; j += 8) {
                if (i == j)
                    continue;

                /* Upper 4x8: A[j..j+3][i..i+7] -> B[i..i+3][j..j+7]. */
                for (bi = j; bi < j + 4; bi++) {
                    t0 = A[bi][i + 0];
                    t1 = A[bi][i + 1];
                    t2 = A[bi][i + 2];
                    t3 = A[bi][i + 3];
                    t4 = A[bi][i + 4];
                    t5 = A[bi][i + 5];
                    t6 = A[bi][i + 6];
                    t7 = A[bi][i + 7];
                    B[i + 0][bi] = t0;
                    B[i + 1][bi] = t1;
                    B[i + 2][bi] = t2;
                    B[i + 3][bi] = t3;
                    B[i + 0][bi + 4] = t4;
                    B[i + 1][bi + 4] = t5;
                    B[i + 2][bi + 4] = t6;
                    B[i + 3][bi + 4] = t7;
                }
                /* Lower-left -> upper-right, and upper-right -> lower-left. */
                for (bj = i; bj < i + 4; bj++) {
                    t0 = A[j + 4][bj];
                    t1 = A[j + 5][bj];
                    t2 = A[j + 6][bj];
                    t3 = A[j + 7][bj];
                    t4 = B[bj][j + 4];
                    t5 = B[bj][j + 5];
                    t6 = B[bj][j + 6];
                    t7 = B[bj][j + 7];
                    B[bj][j + 4] = t0;
                    B[bj][j + 5] = t1;
                    B[bj][j + 6] = t2;
                    B[bj][j + 7] = t3;
                    B[bj + 4][j + 0] = t4;
                    B[bj + 4][j + 1] = t5;
                    B[bj + 4][j + 2] = t6;
                    B[bj + 4][j + 3] = t7;
                }
                /* Lower-right 4x4: A[j+4..j+7][i+4..i+7] -> B[i+4..i+7][j+4..j+7]. */
                for (bi = j + 4; bi < j + 8; bi++) {
                    t4 = A[bi][i + 4];
                    t5 = A[bi][i + 5];
                    t6 = A[bi][i + 6];
                    t7 = A[bi][i + 7];
                    B[i + 4][bi] = t4;
                    B[i + 5][bi] = t5;
                    B[i + 6][bi] = t6;
                    B[i + 7][bi] = t7;
                }
            }
        }
    } else {
        for (i = 0; i < N; i += 8)
            for (j = 0; j < M; j += 23)
                for (c = j; c < j + 23 && c < M; c++) {
                    if (i + 8 <= N) {
                        t0 = A[i + 0][c];
                        t1 = A[i + 1][c];
                        t2 = A[i + 2][c];
                        t3 = A[i + 3][c];
                        t4 = A[i + 4][c];
                        t5 = A[i + 5][c];
                        t6 = A[i + 6][c];
                        t7 = A[i + 7][c];
                        B[c][i + 0] = t0;
                        B[c][i + 1] = t1;
                        B[c][i + 2] = t2;
                        B[c][i + 3] = t3;
                        B[c][i + 4] = t4;
                        B[c][i + 5] = t5;
                        B[c][i + 6] = t6;
                        B[c][i + 7] = t7;
                    } else {
                        for (k = i; k < N; k++)
                            B[c][k] = A[k][c];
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
