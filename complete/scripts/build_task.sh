#!/bin/bash
set -e
cd "$(dirname "$0")"
mkdir -p bin
for n in 66 1026 2050 3074; do
    gcc -O3 -std=c99 -fopenmp -DN="$n" var92_task.c -lm -o "bin/var92_task_N${n}"
done
