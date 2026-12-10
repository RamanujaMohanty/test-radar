# CSC 746: Performance Analysis of Z-Order 3D FDTD for Weather RCS Calculation

Perlmutter CPU benchmark harness comparing standard Row-Major (`aorder`) vs. Morton Z-Order (`zorder-lib`) memory layouts for a 3D Yee-cell FDTD atmospheric RCS solver with OpenMP concurrency and PAPI L3 cache counters.

## Quick Start on NERSC Perlmutter

```bash
# 1. Upload & unzip on Perlmutter ($SCRATCH recommended for fast I/O)
unzip csc746_fdtd_zorder_perlmutter.zip
cd csc746_fdtd_zorder

# 2. Build (captures GCC AVX2 auto-vectorization report in results/vec_report.txt)
chmod +x scripts/build_perlmutter.sh
./scripts/build_perlmutter.sh

# 3. Run 5-minute debug sanity check (PAPI availability + numerical equivalence)
sbatch scripts/run_sanity.slurm

# 4. Run full Perlmutter sweep (128^3 -> 1024^3, 1 -> 64 threads)
sbatch scripts/run_benchmarks.slurm

# 5. Generate presentation plots from CSV
module load python
python3 scripts/plot_results.py results/benchmarks.csv
```

## Notes
- Edit `#SBATCH --account=mXXXX` in `scripts/run_sanity.slurm` and `scripts/run_benchmarks.slurm` if your NERSC user profile does not have a default allocation set.
- `external/zorder-lib/zorder.c` includes a fix for the `zoSetLayoutMethod` boolean check (`||` -> `&&`) while preserving the full `zorder-lib` API.
