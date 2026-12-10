#!/bin/bash
set -euo pipefail

# Load GNU programming environment + CMake + PAPI on NERSC Perlmutter
module load PrgEnv-gnu
module load cmake
module load papi || echo "[WARN] papi module not loaded; building without PAPI if unavailable."

mkdir -p build results

# Configure with -O3 -march=native, OpenMP, PAPI, and GCC AVX2 vectorization report
cmake -S . -B build \
    -DCMAKE_C_COMPILER=cc \
    -DCMAKE_CXX_COMPILER=CC \
    -DUSE_PAPI=ON \
    -DVEC_REPORT=ON

# Capture compiler vectorization diagnostics for the AVX2 SIMD analysis
cmake --build build -j 8 2>&1 | tee results/vec_report.txt

echo "=== Build complete: ./build/fdtd_bench ==="
echo "=== Vectorization report saved to results/vec_report.txt ==="
