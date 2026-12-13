#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#define Max(a,b) ((a)>(b)?(a):(b))

#ifndef N
#define N (2*2*2*2*2*2+2)
#endif
#ifndef ITMAX
#define ITMAX 100
#endif

int itmax = ITMAX;
int i, j;
double maxeps = 1e-8, eps;
double A[N][N], F[N][N], Omega[N][N];
volatile double T[N][N];

void init(void);
void relax(void);
void verify(void);

int main(void)
{
    int it;
    init();
    for (it = 1; it <= itmax; it++) {
        eps = 0.;
        relax();
        printf("it=%4i eps=%.12e\n", it, eps);
        if (eps < maxeps) break;
    }
    verify();
    return 0;
}

void init(void)
{
    for (j = 0; j < N; j++)
    for (i = N - 1; i >= 0; i--) {
        double x = (double)i / (N - 1), y = (double)j / (N - 1);
        double f = 0.35 + 0.15 * cos(x + y) * cos(x + y) + 0.1 * exp(-2.0 * x);
        F[i][j] = 0.85 * f;
        if (i < N - 1) F[i][j] += 0.08 * F[i+1][j];
        if (j > 0) F[i][j] += 0.07 * F[i][j-1];
        Omega[i][j] = 0.40 + 0.40 * exp(-3.0 * (x - y) * (x - y));
        T[i][j] = 0.;
        if (i == 0 || j == 0 || i == N - 1 || j == N - 1)
            A[i][j] = 0.12 + 0.07 * sin(x + 2.0 * y) * sin(x + 2.0 * y);
        else
            A[i][j] = 0.15 * A[i+1][j] + 0.10 * A[i][j-1]
                    + 0.75 * (0.75 + 0.25 * cos(2.0 * x + y));
    }
}

void relax(void)
{
    for (j = 1; j < N - 1; j++)
    for (i = N - 2; i >= 1; i--) {
        double old = A[i][j];
        double b = 0.21 * A[i-1][j] + 0.20 * A[i+1][j]
                 + 0.17 * A[i][j-1] + 0.15 * A[i][j+1]
                 + 0.025 * (1.0 + sin(A[i+1][j]))
                 + 0.020 * exp(-A[i][j-1] * A[i][j-1])
                 + 0.015 * exp(-A[i-1][j] * A[i-1][j]) + 0.21 * F[i][j];
        A[i][j] = (1.0 - Omega[i][j]) * old + Omega[i][j] * b;
        T[i][j] = 0.23 * T[i+1][j] + 0.18 * T[i][j-1] + 0.06 * cos(A[i][j]);
        eps = Max(eps, fabs(old - A[i][j]));
    }
}

void verify(void)
{
    double s = 0.;
    for (j = 0; j < N; j++)
    for (i = 0; i < N; i++)
        s += A[i][j] * (i + 1.0) * (j + 1.0) / ((double)N * N);
    printf("S=%.12e\n", s);
}
