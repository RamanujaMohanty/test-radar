#!/bin/bash
#SBATCH --job-name=fdtd_zorder_sweep
#SBATCH --qos=regular
#SBATCH --constraint=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=01:00:00
#SBATCH --output=results/bench_%j.out
#SBATCH --error=results/bench_%j.err
# Note: Uncomment and set your NERSC allocation account if needed:
# #SBATCH --account=mXXXX

set -euo pipefail

module load PrgEnv-gnu
module load papi || true

export OMP_PROC_BIND=spread
export OMP_PLACES=cores

OUT_CSV="results/benchmarks_${SLURM_JOB_ID}.csv"
echo "layout,grid_n,steps,threads,wall_sec,gflops,l3_tca,l3_tcm,l3_miss_rate,energy_checksum" > "${OUT_CSV}"

# -----------------------------------------------------------------------------
# PART 1: Grid-Size Crossover & L3 Cache Sweep (128^3 -> 1024^3) at 64 cores
#         and 1 core (answers Research Questions 1 & 2)
# -----------------------------------------------------------------------------
for T in 1 64; do
    export OMP_NUM_THREADS=$T
    for PAIR in "128:20" "256:15" "512:8" "1024:3"; do
        N="${PAIR%%:*}"
        STEPS="${PAIR##*:}"
        for LAYOUT in aorder zorder; do
            echo "[RUN] layout=${LAYOUT} N=${N} steps=${STEPS} threads=${T}"
            srun --cpu-bind=cores ./build/fdtd_bench \
                --layout "${LAYOUT}" --n "${N}" --steps "${STEPS}" --threads "${T}" \
                >> "${OUT_CSV}"
        done
    done
done

# -----------------------------------------------------------------------------
# PART 2: 64-Core Strong Scaling Sweep (1, 2, 4, 8, 16, 32, 64 threads)
#         on 256^3 and 512^3 (answers Research Question 3)
# -----------------------------------------------------------------------------
for PAIR in "256:15" "512:8"; do
    N="${PAIR%%:*}"
    STEPS="${PAIR##*:}"
    for T in 2 4 8 16 32; do
        export OMP_NUM_THREADS=$T
        for LAYOUT in aorder zorder; do
            echo "[SCALING] layout=${LAYOUT} N=${N} steps=${STEPS} threads=${T}"
            srun --cpu-bind=cores ./build/fdtd_bench \
                --layout "${LAYOUT}" --n "${N}" --steps "${STEPS}" --threads "${T}" \
                >> "${OUT_CSV}"
        done
    done
done

# Copy latest run to canonical results/benchmarks.csv
cp "${OUT_CSV}" results/benchmarks.csv
echo "=== Sweep complete! Results saved to ${OUT_CSV} and results/benchmarks.csv ==="

# Optional perf fallback if PAPI L3 counters reported -1:
# srun --cpu-bind=cores perf stat -e LLC-loads,LLC-load-misses ./build/fdtd_bench --layout aorder --n 512 --steps 5 --threads 64
# srun --cpu-bind=cores perf stat -e LLC-loads,LLC-load-misses ./build/fdtd_bench --layout zorder --n 512 --steps 5 --threads 64
