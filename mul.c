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
 */
char mul_submit_desc[] = "Multiply submission";
void mul_submit(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int jj, kk, i, k, j;                    /* loop variables */
    int a;                                  /* A[i][k] */
    int c0, c1, c2, c3, c4, c5, c6, c7;     /* partial sums of C[i][jj..jj+7] */

    /*
     * Block on the columns of C (jj) and on k (kk), 8 at a time.
     * For a fixed (jj, kk) the 8x8 tile B[kk..kk+7][jj..jj+7] is exactly
     * 8 cache blocks in 8 different sets, so it stays in the cache while
     * every row i of A uses it. The 8 partial sums of one C row segment
     * live in local variables; C is read and written once per (i, jj, kk).
     * The general loops below also handle sizes that are not multiples of 8.
     */
    if (M % 8 == 0 && N % 8 == 0) {
        for (jj = 0; jj < N; jj += 8) {
            for (kk = 0; kk < M; kk += 8) {
                for (i = 0; i < N; i++) {
                    if (kk == 0) {
                        /* C starts as garbage: first pass starts from 0 */
                        c0 = c1 = c2 = c3 = c4 = c5 = c6 = c7 = 0;
                    } else {
                        c0 = C[i][jj];     c1 = C[i][jj + 1];
                        c2 = C[i][jj + 2]; c3 = C[i][jj + 3];
                        c4 = C[i][jj + 4]; c5 = C[i][jj + 5];
                        c6 = C[i][jj + 6]; c7 = C[i][jj + 7];
                    }
                    for (k = kk; k < kk + 8; k++) {
                        a = A[i][k];
                        c0 += a * B[k][jj];     c1 += a * B[k][jj + 1];
                        c2 += a * B[k][jj + 2]; c3 += a * B[k][jj + 3];
                        c4 += a * B[k][jj + 4]; c5 += a * B[k][jj + 5];
                        c6 += a * B[k][jj + 6]; c7 += a * B[k][jj + 7];
                    }
                    C[i][jj] = c0;     C[i][jj + 1] = c1;
                    C[i][jj + 2] = c2; C[i][jj + 3] = c3;
                    C[i][jj + 4] = c4; C[i][jj + 5] = c5;
                    C[i][jj + 6] = c6; C[i][jj + 7] = c7;
                }
            }
        }
    } else {
        for (i = 0; i < N; i++) {
            for (j = 0; j < N; j++) {
                c0 = 0;
                for (k = 0; k < M; k++)
                    c0 += A[i][k] * B[k][j];
                C[i][j] = c0;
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
 * mul_ikj - Loop interchange only: the inner loop walks B and C by rows.
 */
char mul_ikj_desc[] = "i-k-j multiply";
void mul_ikj(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int i, j, k, a;
    for (i = 0; i < N; i++)
        for (j = 0; j < N; j++)
            C[i][j] = 0;
    for (i = 0; i < N; i++)
        for (k = 0; k < M; k++) {
            a = A[i][k];
            for (j = 0; j < N; j++)
                C[i][j] += a * B[k][j];
        }
}

/*
 * mul_block8 - Plain 8x8x8 blocking that accumulates directly in C.
 * B and C tiles with the same column block map to the same sets.
 */
char mul_block8_desc[] = "8x8 blocked multiply, sums kept in C";
void mul_block8(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int ii, jj, kk, i, j, k;
    for (i = 0; i < N; i++)
        for (j = 0; j < N; j++)
            C[i][j] = 0;
    for (ii = 0; ii < N; ii += 8)
        for (jj = 0; jj < N; jj += 8)
            for (kk = 0; kk < M; kk += 8)
                for (i = ii; i < ii + 8; i++)
                    for (k = kk; k < kk + 8; k++)
                        for (j = jj; j < jj + 8; j++)
                            C[i][j] += A[i][k] * B[k][j];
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
    registerMulFunction(mul_ikj, mul_ikj_desc);
    registerMulFunction(mul_block8, mul_block8_desc);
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
