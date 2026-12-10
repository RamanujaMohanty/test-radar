#include "fdtd_solver.hpp"
#include <iomanip>

void print_usage(const char *prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "  --layout <aorder|zorder|both>  Memory layout (default: both)\n"
              << "  --n <int>                      Cubic grid size N (e.g., 128, 256, 512, 1024)\n"
              << "  --steps <int>                  Number of FDTD timesteps (default: 10)\n"
              << "  --threads <int>                OpenMP thread count (default: omp_get_max_threads)\n"
              << "  --verify                       Verify A-order vs Z-order numerical equivalence\n"
              << "  --header                       Print CSV header line before data\n";
}

void print_csv(const BenchResult &r) {
    std::cout << r.layout << ","
              << r.grid_n << ","
              << r.steps << ","
              << r.threads << ","
              << std::fixed << std::setprecision(6) << r.wall_sec << ","
              << std::fixed << std::setprecision(4) << r.gflops << ","
              << r.l3_tca << ","
              << r.l3_tcm << ","
              << std::fixed << std::setprecision(6) << r.l3_miss_rate << ","
              << std::scientific << std::setprecision(8) << r.energy_checksum << "\n";
}

int main(int argc, char **argv) {
    std::string layout = "both";
    size_t N = 64;
    int steps = 10;
    int threads = omp_get_max_threads();
    bool verify = false;
    bool print_hdr = false;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--layout" && i + 1 < argc) {
            layout = argv[++i];
        } else if (arg == "--n" && i + 1 < argc) {
            N = static_cast<size_t>(std::stoul(argv[++i]));
        } else if (arg == "--steps" && i + 1 < argc) {
            steps = std::stoi(argv[++i]);
        } else if (arg == "--threads" && i + 1 < argc) {
            threads = std::stoi(argv[++i]);
        } else if (arg == "--verify") {
            verify = true;
        } else if (arg == "--header") {
            print_hdr = true;
        } else if (arg == "-h" || arg == "--help") {
            print_usage(argv[0]);
            return 0;
        } else {
            std::cerr << "Unknown argument: " << arg << "\n";
            print_usage(argv[0]);
            return 1;
        }
    }

    if (print_hdr) {
        std::cout << "layout,grid_n,steps,threads,wall_sec,gflops,l3_tca,l3_tcm,l3_miss_rate,energy_checksum\n";
    }

    if (verify) {
        BenchResult r_a = run_fdtd_aorder(N, steps, threads);
        BenchResult r_z = run_fdtd_zorder(N, steps, threads);
        print_csv(r_a);
        print_csv(r_z);
        double rel_err = std::abs(r_a.energy_checksum - r_z.energy_checksum) /
                         (std::abs(r_a.energy_checksum) + 1e-12);
        std::cerr << "[VERIFY] N=" << N << " steps=" << steps << " threads=" << threads
                  << " | A-order energy=" << r_a.energy_checksum
                  << " | Z-order energy=" << r_z.energy_checksum
                  << " | rel_err=" << rel_err << "\n";
        if (rel_err > 1e-5) {
            std::cerr << "[VERIFY] FAILED! Relative error exceeds 1e-5.\n";
            return 2;
        }
        std::cerr << "[VERIFY] PASSED!\n";
        return 0;
    }

    if (layout == "aorder" || layout == "both") {
        BenchResult r_a = run_fdtd_aorder(N, steps, threads);
        print_csv(r_a);
    }
    if (layout == "zorder" || layout == "both") {
        BenchResult r_z = run_fdtd_zorder(N, steps, threads);
        print_csv(r_z);
    }

    return 0;
}
