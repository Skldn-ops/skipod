#!/bin/bash

module load SpectrumMPI

mkdir -p bin

for n in 66 1026 2050 3074; do
    mpicc -O3 -std=c99 -DN="$n" var92_mpi.c -lm -o "bin/var92_mpi_N${n}"
done
