#!/bin/bash
#SBATCH --job-name=fdtd_sanity
#SBATCH --qos=debug
#SBATCH --constraint=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=00:05:00
#SBATCH --output=results/sanity_%j.out
#SBATCH --error=results/sanity_%j.err
# Note: Add your NERSC allocation account below if not set as default:
# #SBATCH --account=mXXXX

module load PrgEnv-gnu
module load papi || true

export OMP_PROC_BIND=spread
export OMP_PLACES=cores

echo "=== Node Info ==="
lscpu | grep -E "Model name|Socket|Core|L3"

echo "=== Checking PAPI L3 Counter Availability ==="
srun --cpu-bind=cores papi_avail | grep -E "PAPI_L3_TCA|PAPI_L3_TCM" || echo "PAPI L3 counters not found via papi_avail"

echo "=== Running Numerical Equivalence Verification (64^3, 10 steps, 8 threads) ==="
export OMP_NUM_THREADS=8
srun --cpu-bind=cores ./build/fdtd_bench --n 64 --steps 10 --threads 8 --verify --header

echo "=== Quick 128^3 Timing Sanity Check (16 threads) ==="
export OMP_NUM_THREADS=16
srun --cpu-bind=cores ./build/fdtd_bench --layout both --n 128 --steps 20 --threads 16
