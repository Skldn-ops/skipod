#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <omp.h>
#define Max(a,b) ((a)>(b)?(a):(b))
// N = 66, 1026, 2050, 3074
#ifndef N
#define N (2*2*2*2*2*2+2)
#endif
#ifndef ITMAX
#define ITMAX 100
#endif
int itmax = ITMAX;
double maxeps = 1e-8, eps;
double A[N][N], F[N][N], Omega[N][N];
#ifndef BLOCK
#define BLOCK 16
#endif
#define K ((N + BLOCK - 1) / BLOCK)
static double tile(int br, int bc, int initializing)
{
    int size = initializing ? N : N-2;
    int r_end = (br+1)*BLOCK < size ? (br+1)*BLOCK : size;
    int c_end = (bc+1)*BLOCK < size ? (bc+1)*BLOCK : size;
    double local = 0.;
    for (int r = br*BLOCK; r < r_end; ++r)
    for (int c = bc*BLOCK; c < c_end; ++c) {
        int i = (initializing ? N-1 : N-2) - r;
        int j = initializing ? c : c+1;
        if (initializing) {
        double x = (double)i / (N - 1), y = (double)j / (N - 1);

        if (i > 0 && j < N-1) {
            double f = 0.35 + 0.15 * cos(x + y) * cos(x + y) + 0.1 * exp(-2.0 * x);
            F[i][j] = 0.85 * f;
            if (i < N-1) F[i][j] += 0.08 * F[i+1][j];
            if (j > 0) F[i][j] += 0.07 * F[i][j-1];
        }
        if (i > 0 && i < N-1 && j > 0 && j < N-1)
            Omega[i][j] = 0.40 + 0.40 * exp(-3.0 * (x-y) * (x-y));
        if (i == 0 || j == 0 || i == N - 1 || j == N - 1)
            A[i][j] = 0.12 + 0.07 * sin(x + 2.0 * y) * sin(x + 2.0 * y);
        else
            A[i][j] = 0.15 * A[i+1][j] + 0.10 * A[i][j-1]
                    + 0.75 * (0.75 + 0.25 * cos(2.0 * x + y));
        } else {
        double old = A[i][j];
        double b = 0.21 * A[i-1][j] + 0.20 * A[i+1][j]
                 + 0.17 * A[i][j-1] + 0.15 * A[i][j+1]
                 + 0.025 * (1.0 + sin(A[i+1][j]))
                 + 0.020 * exp(-A[i][j-1] * A[i][j-1])
                 + 0.015 * exp(-A[i-1][j] * A[i-1][j]) + 0.21 * F[i][j];
        A[i][j] = (1.0 - Omega[i][j]) * old + Omega[i][j] * b;
        local = Max(local, fabs(old - A[i][j]));
        }
    }
    return local;
}
static double sweep(int initializing)
{
    int size = initializing ? N : N - 2;
    int nb = (size + BLOCK - 1) / BLOCK;
    double maxima[K][K];

    #pragma omp parallel
    {
        #pragma omp single
        {
            for (int d = 0; d <= 2 * (nb - 1); ++d) {
                int lo = d < nb ? 0 : d - nb + 1;
                int hi = d < nb ? d : nb - 1;

                for (int br = lo; br <= hi; ++br) {
                    int bc = d - br;

                    #pragma omp task \
                        firstprivate(br, bc, initializing) \
                        shared(maxima)
                    {
                        maxima[br][bc] = tile(br, bc, initializing);
                    }
                }

                #pragma omp taskwait
            }
        }
    }
    double result = 0.;
    for (int br = 0; br < nb; ++br) {
        for (int bc = 0; bc < nb; ++bc) {
            result = Max(result, maxima[br][bc]);
        }
    }
    return result;
}
void init(void) { (void)sweep(1); }
void relax(void) { eps = sweep(0); }
void verify(void)
{
    double s = 0.;
    for (int j = 0; j < N; j++)
    for (int i = 0; i < N; i++)
        s += A[i][j] * (i + 1.0) * (j + 1.0) / ((double)N * N);
    printf("S=%.12e\n", s);
}
int main(void)
{
    int it;
    double start = omp_get_wtime();
    int iterations = 0;
    init();
    for (it = 1; it <= itmax; it++) {
        eps = 0.;
        relax();
        iterations = it;
        // printf("it=%4i eps=%.12e\n", it, eps);
        if (eps < maxeps) break;
    }
    double seconds = omp_get_wtime() - start;
    printf("iterations=%d eps=%.12e\n", iterations, eps);
    verify();
    printf("\n\ntime=%.9f s\n", seconds);
    return 0;
}
