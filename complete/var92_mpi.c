#include <mpi.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <limits.h>

// N = 66, 1026, 2050, 3074
#ifndef N
#define N (2*2*2*2*2*2+2)
#endif

#ifndef ITMAX
#define ITMAX 100
#endif

#ifndef CHUNK
#define CHUNK 16
#endif

#define MAX(a,b) ((a)>(b)?(a):(b))

static int rank_id, processes, lo, rows, prev, next;
static double (*A)[N], (*F)[N], (*Omega)[N];

static void *allocate(size_t count, size_t size)
{
    void *p = calloc(count, size);
    if (!p) { fprintf(stderr, "rank %d: allocation failed\n", rank_id); MPI_Abort(MPI_COMM_WORLD, 2); }
    return p;
}

static void initialize(void)
{
    for (int first=0; first<N; first+=CHUNK) {
        int count = N-first < CHUNK ? N-first : CHUNK;
        if (prev != MPI_PROC_NULL) {
            MPI_Recv(&A[rows+1][first], count, MPI_DOUBLE, prev, 10, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Recv(&F[rows+1][first], count, MPI_DOUBLE, prev, 11, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        }
        for (int l=rows; l>=1; --l)
        for (int j=first; j<first+count; ++j) {
            int i=lo+l-1;
            double x=(double)i/(N-1), y=(double)j/(N-1);
            if (i>0 && j<N-1) {
                double f=0.35+0.15*cos(x+y)*cos(x+y)+0.1*exp(-2.0*x);
                F[l][j]=0.85*f;
                if (i<N-1) F[l][j]+=0.08*F[l+1][j];
                if (j>0) F[l][j]+=0.07*F[l][j-1];
            }
            if (i>0 && i<N-1 && j>0 && j<N-1)
                Omega[l][j]=0.40+0.40*exp(-3.0*(x-y)*(x-y));
            if (i==0 || j==0 || i==N-1 || j==N-1)
                A[l][j]=0.12+0.07*sin(x+2.0*y)*sin(x+2.0*y);
            else
                A[l][j]=0.15*A[l+1][j]+0.10*A[l][j-1]
                       +0.75*(0.75+0.25*cos(2.0*x+y));
        }
        if (next != MPI_PROC_NULL) {
            MPI_Send(&A[1][first], count, MPI_DOUBLE, next, 10, MPI_COMM_WORLD);
            MPI_Send(&F[1][first], count, MPI_DOUBLE, next, 11, MPI_COMM_WORLD);
        }
    }
}
static double relax(void)
{
    MPI_Sendrecv(A[rows], N, MPI_DOUBLE, prev, 20,
                 A[0], N, MPI_DOUBLE, next, 20,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    double local=0.;
    for (int first=1; first<N-1; first+=CHUNK) {
        int count=N-1-first < CHUNK ? N-1-first : CHUNK;
        if (prev != MPI_PROC_NULL)
            MPI_Recv(&A[rows+1][first], count, MPI_DOUBLE, prev, 21, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        for (int l=rows; l>=1; --l)
        for (int j=first; j<first+count; ++j) {
            int i=lo+l-1;
            if (i==0 || i==N-1) continue;
            double old=A[l][j];
            double b=0.21*A[l-1][j]+0.20*A[l+1][j]
                    +0.17*A[l][j-1]+0.15*A[l][j+1]
                    +0.025*(1.0+sin(A[l+1][j]))
                    +0.020*exp(-A[l][j-1]*A[l][j-1])
                    +0.015*exp(-A[l-1][j]*A[l-1][j])+0.21*F[l][j];
            A[l][j]=(1.0-Omega[l][j])*old+Omega[l][j]*b;
            local=MAX(local,fabs(old-A[l][j]));
        }
        if (next != MPI_PROC_NULL)
            MPI_Send(&A[1][first], count, MPI_DOUBLE, next, 21, MPI_COMM_WORLD);
    }
    double eps;
    MPI_Allreduce(&local, &eps, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    return eps;
}
int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank_id);
    MPI_Comm_size(MPI_COMM_WORLD, &processes);
    if (processes>N || (size_t)N*N>INT_MAX) {
        if (!rank_id) fprintf(stderr, "Require processes<=N and N*N<=INT_MAX (Gatherv int counts).\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    int begin=(int)((long long)rank_id*N/processes);
    int end=(int)((long long)(rank_id+1)*N/processes);
    rows=end-begin;
    lo=N-end;
    prev=rank_id ? rank_id-1 : MPI_PROC_NULL;
    next=rank_id+1<processes ? rank_id+1 : MPI_PROC_NULL;
    A=allocate((size_t)rows+2, sizeof(*A));
    F=allocate((size_t)rows+2, sizeof(*F));
    Omega=allocate((size_t)rows+2, sizeof(*Omega));
    MPI_Barrier(MPI_COMM_WORLD);
    double start=MPI_Wtime();
    initialize();

    double eps = 0;
    int iterations = 0;
    for (int it=1; it<=ITMAX; ++it) {
        eps=relax();
        iterations = it;
        // if (!rank_id) printf("it=%4i eps=%.12e\n", it, eps);

        if (eps<1e-8) break;
    }
    double elapsed=MPI_Wtime()-start, seconds;
    MPI_Reduce(&elapsed, &seconds, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

    if (rank_id == 0) {
    printf("iterations=%d eps=%.12e\n", iterations, eps);
}

    double (*full)[N]=NULL;
    int *counts=NULL, *offsets=NULL;
    if (!rank_id) {
        full=allocate(N,sizeof(*full));
        counts=allocate(processes,sizeof(int));
        offsets=allocate(processes,sizeof(int));
        for (int p=0; p<processes; ++p) {
            int b=(int)((long long)p*N/processes);
            int e=(int)((long long)(p+1)*N/processes);
            counts[p]=(e-b)*N;
            offsets[p]=(N-e)*N;
        }
    }
    MPI_Gatherv(A[1], rows*N, MPI_DOUBLE, full, counts, offsets, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    if (!rank_id) {
        double s=0.;
        for (int j=0; j<N; ++j)
        for (int i=0; i<N; ++i)
            s+=full[i][j]*(i+1.0)*(j+1.0)/((double)N*N);
        printf("S=%.12e\n", s);
        printf("\n\ntime=%.9f s\n", seconds);

    }
    free(full); free(counts); free(offsets);
    free(A); free(F); free(Omega);
    MPI_Finalize();
    return 0;
}
