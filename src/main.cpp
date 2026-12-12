#include "fdtd_common.hpp"
#include "fdtd_solver.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>

// Parses command-line arguments into simulation parameters.
static SimParams parse_args(int argc, char** argv) {
    SimParams params;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--layout") == 0 && i + 1 < argc) {
            params.layout = argv[++i];
        } else if (std::strcmp(argv[i], "--n") == 0 && i + 1 < argc) {
            params.grid_n = static_cast<size_t>(std::strtoull(argv[++i], nullptr, 10));
        } else if (std::strcmp(argv[i], "--steps") == 0 && i + 1 < argc) {
            params.steps = std::atoi(argv[++i]);
        } else if (std::strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            params.threads = std::atoi(argv[++i]);
        } else if (std::strcmp(argv[i], "--header") == 0) {
            params.print_header = true;
        }
    }
    return params;
}

// Prints a single benchmark result row in CSV format.
static void print_csv_row(const SimParams& params, const BenchResult& res) {
    if (params.print_header) {
        std::printf("layout,grid_n,steps,threads,wall_sec,gflops,l3_tca,l3_tcm,l3_miss_rate,energy_checksum\n");
    }
    std::printf("%s,%zu,%d,%d,%.6f,%.4f,%lld,%lld,%.6f,%.8e\n",
                params.layout.c_str(),
                params.grid_n,
                params.steps,
                params.threads,
                res.wall_sec,
                res.gflops,
                res.l3_tca,
                res.l3_tcm,
                res.l3_miss_rate,
                res.energy_checksum);
}

// Entry point that dispatches the selected FDTD layout solver and prints CSV metrics.
int main(int argc, char** argv) {
    SimParams params = parse_args(argc, argv);
    BenchResult res;

    if (params.layout == "aorder") {
        res = run_aorder_solver(params);
    } else if (params.layout == "zorder") {
        res = run_zorder_solver(params);
    } else {
        std::fprintf(stderr, "Unknown layout: %s\n", params.layout.c_str());
        return 1;
    }

    print_csv_row(params, res);
    return 0;
}
