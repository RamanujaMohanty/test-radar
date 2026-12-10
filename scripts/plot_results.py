#!/usr/bin/env python3
"""
Parse Perlmutter benchmark CSV (results/benchmarks.csv) and generate
publication-ready figures for CSC 746 report and slides:
  1. results/plot1_crossover.png      (Grid size 128^3 -> 1024^3 throughput & time)
  2. results/plot2_l3_cache.png       (PAPI L3 cache miss rate comparison)
  3. results/plot3_strong_scaling.png (1-64 core speedup & parallel efficiency)
"""
import sys
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

CSV_PATH = sys.argv[1] if len(sys.argv) > 1 else "results/benchmarks.csv"
df = pd.read_csv(CSV_PATH)
df = df.drop_duplicates(subset=["layout", "grid_n", "threads"], keep="last")

COLORS = {"aorder": "#2563eb", "zorder": "#ea580c"}
LABELS = {"aorder": "Row-Major (A-Order)", "zorder": "Z-Order (Morton)"}

plt.rcParams.update({
    "font.size": 11,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "figure.dpi": 200,
})

# --- Plot 1: Grid-Size Crossover (64 threads) ---
sub64 = df[df["threads"] == 64].sort_values("grid_n")
if not sub64.empty:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
    for lay in ["aorder", "zorder"]:
        d = sub64[sub64["layout"] == lay]
        ax1.plot(d["grid_n"].astype(str) + "^3", d["gflops"], marker="o", lw=2.2,
                 color=COLORS[lay], label=LABELS[lay])
        ax2.plot(d["grid_n"].astype(str) + "^3", d["wall_sec"] / d["steps"], marker="s", lw=2.2,
                 color=COLORS[lay], label=LABELS[lay])
    ax1.set_title("Throughput vs. Grid Size (64 Cores)")
    ax1.set_xlabel("3D Grid Dimensions")
    ax1.set_ylabel("Throughput (GFLOP/s)")
    ax1.legend()

    ax2.set_title("Time per Timestep vs. Grid Size (64 Cores)")
    ax2.set_xlabel("3D Grid Dimensions")
    ax2.set_ylabel("Seconds / Timestep (log scale)")
    ax2.set_yscale("log")
    ax2.legend()

    plt.tight_layout()
    plt.savefig("results/plot1_crossover.png", bbox_inches="tight")
    plt.close()
    print("Saved results/plot1_crossover.png")

# --- Plot 2: PAPI L3 Cache Miss Rate (if available) ---
sub_papi = sub64[sub64["l3_miss_rate"] >= 0]
if not sub_papi.empty:
    fig, ax = plt.subplots(figsize=(7, 4.5))
    grids = sorted(sub_papi["grid_n"].unique())
    x = np.arange(len(grids))
    w = 0.35
    for idx, lay in enumerate(["aorder", "zorder"]):
        vals = [sub_papi[(sub_papi["layout"] == lay) & (sub_papi["grid_n"] == g)]["l3_miss_rate"].values[0] * 100.0
                for g in grids]
        ax.bar(x + (idx - 0.5) * w, vals, width=w, color=COLORS[lay], label=LABELS[lay])
    ax.set_xticks(x)
    ax.set_xticklabels([f"{g}^3" for g in grids])
    ax.set_ylabel("L3 Cache Miss Rate (%)")
    ax.set_xlabel("3D Grid Dimensions")
    ax.set_title("PAPI L3 Cache Miss Rate: Row-Major vs. Z-Order (64 Cores)")
    ax.legend()
    plt.tight_layout()
    plt.savefig("results/plot2_l3_cache.png", bbox_inches="tight")
    plt.close()
    print("Saved results/plot2_l3_cache.png")
else:
    print("Note: No valid PAPI L3 miss rates found in CSV; skipping plot2_l3_cache.png")

# --- Plot 3: Strong Scaling (512^3, fallback to 256^3) ---
target_n = 512 if 512 in df["grid_n"].values else df["grid_n"].max()
sub_sc = df[df["grid_n"] == target_n].sort_values("threads")
if not sub_sc.empty:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
    threads_all = sorted(sub_sc["threads"].unique())
    ax1.plot(threads_all, threads_all, "--", color="#94a3b8", label="Ideal Linear")
    for lay in ["aorder", "zorder"]:
        d = sub_sc[sub_sc["layout"] == lay].sort_values("threads")
        if 1 in d["threads"].values:
            t1 = d[d["threads"] == 1]["wall_sec"].values[0]
            speedup = t1 / d["wall_sec"]
            eff = (speedup / d["threads"]) * 100.0
            ax1.plot(d["threads"], speedup, marker="o", lw=2.2, color=COLORS[lay], label=LABELS[lay])
            ax2.plot(d["threads"], eff, marker="s", lw=2.2, color=COLORS[lay], label=LABELS[lay])
    ax1.set_title(f"Strong Scaling Speedup ({target_n}^3)")
    ax1.set_xlabel("OpenMP Threads")
    ax1.set_ylabel("Speedup S(p)")
    ax1.legend()

    ax2.set_title(f"Parallel Efficiency ({target_n}^3)")
    ax2.set_xlabel("OpenMP Threads")
    ax2.set_ylabel("Efficiency E(p) (%)")
    ax2.set_ylim(0, 110)
    ax2.legend()

    plt.tight_layout()
    plt.savefig("results/plot3_strong_scaling.png", bbox_inches="tight")
    plt.close()
    print("Saved results/plot3_strong_scaling.png")

print("\n=== Summary Table (64 Threads) ===")
print(sub64[["layout", "grid_n", "steps", "wall_sec", "gflops", "l3_miss_rate"]].to_string(index=False))
