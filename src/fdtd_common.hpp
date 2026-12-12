#pragma once

#include <cstddef>
#include <cstdlib>
#include <string>

struct SimParams {
    std::string layout = "aorder";
    size_t grid_n = 128;
    int steps = 10;
    int threads = 1;
    bool print_header = false;
};

struct BenchResult {
    double wall_sec = 0.0;
    double gflops = 0.0;
    long long l3_tca = -1;
    long long l3_tcm = -1;
    double l3_miss_rate = -1.0;
    double energy_checksum = 0.0;
};

// Allocates a 64-byte aligned float buffer of the requested element count.
inline float* alloc_aligned_floats(size_t count) {
    size_t bytes = count * sizeof(float);
    size_t padded = ((bytes + 63) / 64) * 64;
    return static_cast<float*>(std::aligned_alloc(64, padded));
}

// Computes total floating-point operations executed across all FDTD timesteps.
inline double compute_total_flops(size_t n, int steps) {
    double n1 = static_cast<double>(n - 1);
    double n2 = static_cast<double>(n - 2);
    return static_cast<double>(steps) * (15.0 * n1 * n1 * n1 + 18.0 * n2 * n2 * n2);
}
