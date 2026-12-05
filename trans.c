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
    int i, j, k, l;                     /* loop variables */
    int a0, a1, a2, a3, a4, a5, a6, a7; /* 8 locals: one cache block of ints */

    if (M == 32 && N == 32) {
        /*
         * 8x8 blocks. Copy each row of the A block into the matching row of
         * the B block, then transpose the 8x8 B block in place. The B block
         * stays in the cache during the in-place step, so diagonal blocks
         * (where A and B rows map to the same set) cost no extra misses.
         */
        for (i = 0; i < N; i += 8) {
            for (j = 0; j < M; j += 8) {
                for (k = 0; k < 8; k++) {
                    a0 = A[i + k][j];     a1 = A[i + k][j + 1];
                    a2 = A[i + k][j + 2]; a3 = A[i + k][j + 3];
                    a4 = A[i + k][j + 4]; a5 = A[i + k][j + 5];
                    a6 = A[i + k][j + 6]; a7 = A[i + k][j + 7];
                    B[j + k][i] = a0;     B[j + k][i + 1] = a1;
                    B[j + k][i + 2] = a2; B[j + k][i + 3] = a3;
                    B[j + k][i + 4] = a4; B[j + k][i + 5] = a5;
                    B[j + k][i + 6] = a6; B[j + k][i + 7] = a7;
                }
                for (k = 0; k < 8; k++) {
                    for (l = k + 1; l < 8; l++) {
                        a0 = B[j + k][i + l];
                        B[j + k][i + l] = B[j + l][i + k];
                        B[j + l][i + k] = a0;
                    }
                }
            }
        }
    } else if (M == 64 && N == 64) {
        /*
         * 8x8 blocks split into four 4x4 quadrants. Rows of a 64x64 matrix
         * are 256 bytes apart, so rows 4 apart map to the same set: only 4
         * rows of a B block fit at the same time.
         */
        for (i = 0; i < N; i += 8) {
            for (j = 0; j < M; j += 8) {
                /* Step 1: top half of A. Its left 4x4 goes to B's top-left
                   (transposed); its right 4x4 is parked, transposed, in B's
                   top-right, which will later be moved to B's bottom-left. */
                for (k = 0; k < 4; k++) {
                    a0 = A[i + k][j];     a1 = A[i + k][j + 1];
                    a2 = A[i + k][j + 2]; a3 = A[i + k][j + 3];
                    a4 = A[i + k][j + 4]; a5 = A[i + k][j + 5];
                    a6 = A[i + k][j + 6]; a7 = A[i + k][j + 7];
                    B[j][i + k] = a0;         B[j + 1][i + k] = a1;
                    B[j + 2][i + k] = a2;     B[j + 3][i + k] = a3;
                    B[j][i + k + 4] = a4;     B[j + 1][i + k + 4] = a5;
                    B[j + 2][i + k + 4] = a6; B[j + 3][i + k + 4] = a7;
                }
                /* Step 2: row by row, take the parked values out of B's
                   top-right, fill that row with A's bottom-left column, and
                   write the parked values to B's bottom-left. */
                for (k = 0; k < 4; k++) {
                    a0 = B[j + k][i + 4]; a1 = B[j + k][i + 5];
                    a2 = B[j + k][i + 6]; a3 = B[j + k][i + 7];
                    a4 = A[i + 4][j + k]; a5 = A[i + 5][j + k];
                    a6 = A[i + 6][j + k]; a7 = A[i + 7][j + k];
                    B[j + k][i + 4] = a4; B[j + k][i + 5] = a5;
                    B[j + k][i + 6] = a6; B[j + k][i + 7] = a7;
                    B[j + k + 4][i] = a0;     B[j + k + 4][i + 1] = a1;
                    B[j + k + 4][i + 2] = a2; B[j + k + 4][i + 3] = a3;
                }
                /* Step 3: A's bottom-right 4x4 goes to B's bottom-right. */
                for (k = 4; k < 8; k++) {
                    a0 = A[i + k][j + 4]; a1 = A[i + k][j + 5];
                    a2 = A[i + k][j + 6]; a3 = A[i + k][j + 7];
                    B[j + 4][i + k] = a0; B[j + 5][i + k] = a1;
                    B[j + 6][i + k] = a2; B[j + 7][i + k] = a3;
                }
            }
        }
    } else {
        /*
         * Irregular sizes such as 61x67: row length is not a multiple of the
         * cache size, so conflicts are spread out. Plain blocking works;
         * see the report for how the block size was chosen.
         */
        for (j = 0; j < M; j += 17) {
            for (i = 0; i < N; i += 17) {
                for (k = i; k < i + 17 && k < N; k++) {
                    for (l = j; l < j + 17 && l < M; l++) {
                        B[l][k] = A[k][l];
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
 * Blocked transposes with different block sizes, used to choose the block
 * size for irregular matrices (see the report). Only transpose_submit is
 * graded.
 */
#define BLOCKED(name, BR, BC)                                           \
    char name##_desc[] = "Blocked " #BR "x" #BC;                        \
    void name(int M, int N, int A[N][M], int B[M][N])                   \
    {                                                                   \
        int i, j, k, l;                                                 \
        for (j = 0; j < M; j += BC)                                     \
            for (i = 0; i < N; i += BR)                                 \
                for (k = i; k < i + BR && k < N; k++)                   \
                    for (l = j; l < j + BC && l < M; l++)               \
                        B[l][k] = A[k][l];                              \
    }

BLOCKED(blocked_8x8, 8, 8)
BLOCKED(blocked_16x16, 16, 16)
BLOCKED(blocked_17x17, 17, 17)
BLOCKED(blocked_4x4, 4, 4)
BLOCKED(blocked_18x18, 18, 18)
BLOCKED(blocked_20x20, 20, 20)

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
    registerTransFunction(blocked_8x8, blocked_8x8_desc);
    registerTransFunction(blocked_16x16, blocked_16x16_desc);
    registerTransFunction(blocked_17x17, blocked_17x17_desc);
    registerTransFunction(blocked_4x4, blocked_4x4_desc);
    registerTransFunction(blocked_18x18, blocked_18x18_desc);
    registerTransFunction(blocked_20x20, blocked_20x20_desc);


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

