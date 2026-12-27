#!/bin/bash
# usage: bash run.sh JOBS.txt OUTDIR SECONDS   (16 single-thread chains at a time)
# job line: KIND START SEED KT CORE
set -e
jobs=$1; out=$2; sec=$3
mkdir -p "$out"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
[ -x rivals ] || g++ -O3 -march=native -ffast-math -std=c++17 -pthread -o rivals rivals.cpp
grep -m1 "model name" /proc/cpuinfo > "$out/cpu.txt"
awk -v o="$out" -v s="$sec" '{tag=$1"-"$3; printf "./rivals --start %s --n 90 --seconds %s --seed %s --kT %s --threads 1 --core %s --out %s/%s > %s/%s.log 2>&1\n", $2, s, $3, $4, $5, o, tag, o, tag}' "$jobs" \
  | xargs -P 16 -I{} bash -c "{}"
echo done > "$out/DONE"
