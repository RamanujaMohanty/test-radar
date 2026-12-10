#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>
#include <omp.h>

extern "C" {
#include "zorder.h"
}

#ifdef USE_PAPI
#include <papi.h>
#endif

struct BenchResult {
    std::string layout;
    size_t grid_n;
    int steps;
    int threads;
    double wall_sec;
    double gflops;
    long long l3_tca;
    long long l3_tcm;
    double l3_miss_rate;
    double energy_checksum;
    double rcs_proxy;
};

/*
 * Synthetic 3D atmospheric weather volume:
 *   - Background: Dry air (eps_r = 1.0, sigma = 0.0)
 *   - Outer shell (radius <= 0.28 * N): Rain/water cloud (eps_r = 4.5, sigma = 0.005)
 *   - Inner core  (radius <= 0.12 * N): Ice/hail core    (eps_r = 3.17, sigma = 0.0005)
 *
 * Precomputed Yee-cell update coefficients:
 *   Ca = (1 - sigma*dt/(2*eps)) / (1 + sigma*dt/(2*eps))
 *   Cb = (dt / (eps * dx)) / (1 + sigma*dt/(2*eps))
 *   Db = dt / (mu0 * dx)  (non-magnetic atmosphere: mu_r = 1.0)
 */
struct FDTDConstants {
    static constexpr float c0  = 2.99792458e8f;
    static constexpr float mu0 = 1.25663706e-6f;
    static constexpr float eps0 = 8.85418782e-12f;
    // Normalized units (dx = 1.0, Courant number S = 0.5 < 1/sqrt(3) = 0.577)
    static constexpr float S   = 0.5f;
    static constexpr float Db  = S; // normalized H-field update factor
};

inline void init_weather_material(size_t i, size_t j, size_t k, size_t N,
                                  float &ca_out, float &cb_out) {
    const float cx = 0.5f * static_cast<float>(N);
    const float dx = static_cast<float>(i) - cx;
    const float dy = static_cast<float>(j) - cx;
    const float dz = static_cast<float>(k) - cx;
    const float r2 = dx * dx + dy * dy + dz * dz;

    const float r_rain = 0.28f * static_cast<float>(N);
    const float r_ice  = 0.12f * static_cast<float>(N);

    float eps_r = 1.0f;
    float loss  = 0.0f; // normalized sigma*dt/(2*eps)

    if (r2 <= r_ice * r_ice) {
        eps_r = 3.17f;  // atmospheric ice / hail
        loss  = 0.0005f;
    } else if (r2 <= r_rain * r_rain) {
        eps_r = 4.50f;  // liquid water / rain droplets
        loss  = 0.005f;
    }

    ca_out = (1.0f - loss) / (1.0f + loss);
    cb_out = (FDTDConstants::S / eps_r) / (1.0f + loss);
}

inline void free_zorder_struct(ZOrderStruct *zo) {
    if (!zo) return;
    free(zo->jOffsets);
    free(zo->kOffsets);
    free(zo->zIbits);
    free(zo->zJbits);
    free(zo->zKbits);
    free(zo);
}

/*
 * Helper class for optional PAPI L3 cache counter collection (PAPI_L3_TCA & PAPI_L3_TCM).
 * Gracefully degrades if PAPI is not compiled in or if an event is unsupported on the node.
 */
struct PapiL3Monitor {
    bool active = false;
    bool has_tca = false;
    bool has_tcm = false;
    int event_set = -1;
    long long values[2] = {0, 0};

    void start() {
#ifdef USE_PAPI
        static bool papi_inited = false;
        if (!papi_inited) {
            int rev = PAPI_library_init(PAPI_VER_CURRENT);
            if (rev != PAPI_VER_CURRENT) {
                std::cerr << "[PAPI] Init failed (ret=" << rev << "), continuing without PAPI.\n";
                return;
            }
            if (PAPI_thread_init((unsigned long (*)(void))omp_get_thread_num) != PAPI_OK) {
                std::cerr << "[PAPI] Thread init warning.\n";
            }
            papi_inited = true;
        }
        event_set = PAPI_NULL;
        if (PAPI_create_eventset(&event_set) != PAPI_OK) return;

        if (PAPI_query_event(PAPI_L3_TCA) == PAPI_OK &&
            PAPI_add_event(event_set, PAPI_L3_TCA) == PAPI_OK) {
            has_tca = true;
        }
        if (PAPI_query_event(PAPI_L3_TCM) == PAPI_OK &&
            PAPI_add_event(event_set, PAPI_L3_TCM) == PAPI_OK) {
            has_tcm = true;
        }
        if (has_tca || has_tcm) {
            if (PAPI_start(event_set) == PAPI_OK) {
                active = true;
            }
        }
#endif
    }

    void stop(long long &tca_out, long long &tcm_out) {
        tca_out = -1;
        tcm_out = -1;
#ifdef USE_PAPI
        if (!active) return;
        if (PAPI_stop(event_set, values) == PAPI_OK) {
            int idx = 0;
            if (has_tca) tca_out = values[idx++];
            if (has_tcm) tcm_out = values[idx++];
        }
        PAPI_cleanup_eventset(event_set);
        PAPI_destroy_eventset(&event_set);
        active = false;
#endif
    }
};

/*
 * ============================================================================
 * 1. ROW-MAJOR (A-ORDER) 3D FDTD SOLVER (CONTROL BASELINE)
 *    Uses zoGetIndexArrayOrder directly (no branching zoGetIndex in hot loops).
 * ============================================================================
 */
inline BenchResult run_fdtd_aorder(size_t N, int steps, int num_threads) {
    omp_set_num_threads(num_threads);
    ZOrderStruct *zo = zoInitZOrderIndexing(N, N, N, AORDER_LAYOUT);
    const size_t total = N * N * N;

    float *Ex = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Ey = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Ez = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Hx = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Hy = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Hz = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Ca = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Cb = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));

    if (!Ex || !Ey || !Ez || !Hx || !Hy || !Hz || !Ca || !Cb) {
        std::cerr << "ERROR: Allocation failed for N=" << N << "\n";
        std::exit(1);
    }

    // First-touch NUMA-aware initialization
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < N; ++k) {
        for (size_t j = 0; j < N; ++j) {
            for (size_t i = 0; i < N; ++i) {
                off_t idx = zoGetIndexArrayOrder(zo, i, j, k);
                Ex[idx] = 0.0f; Ey[idx] = 0.0f; Ez[idx] = 0.0f;
                Hx[idx] = 0.0f; Hy[idx] = 0.0f; Hz[idx] = 0.0f;
                init_weather_material(i, j, k, N, Ca[idx], Cb[idx]);
            }
        }
    }

    const size_t src_i = N / 4, src_j = N / 2, src_k = N / 2;
    const size_t rx_i  = N / 4 - 2, rx_j = N / 2, rx_k = N / 2;
    const off_t src_idx = zoGetIndexArrayOrder(zo, src_i, src_j, src_k);
    const off_t rx_idx  = zoGetIndexArrayOrder(zo, rx_i, rx_j, rx_k);
    const float Db = FDTDConstants::Db;

    PapiL3Monitor papi;
    double rcs_acc = 0.0;

    double t0 = omp_get_wtime();
    papi.start();

    for (int t = 0; t < steps; ++t) {
        // 1. Update Magnetic Fields (Hx, Hy, Hz)
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < N - 1; ++k) {
            for (size_t j = 0; j < N - 1; ++j) {
                for (size_t i = 0; i < N - 1; ++i) {
                    off_t idx   = zoGetIndexArrayOrder(zo, i,     j,     k);
                    off_t idx_i = zoGetIndexArrayOrder(zo, i + 1, j,     k);
                    off_t idx_j = zoGetIndexArrayOrder(zo, i,     j + 1, k);
                    off_t idx_k = zoGetIndexArrayOrder(zo, i,     j,     k + 1);

                    Hx[idx] -= Db * ((Ez[idx_j] - Ez[idx]) - (Ey[idx_k] - Ey[idx]));
                    Hy[idx] -= Db * ((Ex[idx_k] - Ex[idx]) - (Ez[idx_i] - Ez[idx]));
                    Hz[idx] -= Db * ((Ey[idx_i] - Ey[idx]) - (Ex[idx_j] - Ex[idx]));
                }
            }
        }

        // 2. Update Electric Fields (Ex, Ey, Ez)
        #pragma omp parallel for schedule(static)
        for (size_t k = 1; k < N - 1; ++k) {
            for (size_t j = 1; j < N - 1; ++j) {
                for (size_t i = 1; i < N - 1; ++i) {
                    off_t idx   = zoGetIndexArrayOrder(zo, i,     j,     k);
                    off_t idx_i = zoGetIndexArrayOrder(zo, i - 1, j,     k);
                    off_t idx_j = zoGetIndexArrayOrder(zo, i,     j - 1, k);
                    off_t idx_k = zoGetIndexArrayOrder(zo, i,     j,     k - 1);

                    float ca = Ca[idx];
                    float cb = Cb[idx];

                    Ex[idx] = ca * Ex[idx] + cb * ((Hz[idx] - Hz[idx_j]) - (Hy[idx] - Hy[idx_k]));
                    Ey[idx] = ca * Ey[idx] + cb * ((Hx[idx] - Hx[idx_k]) - (Hz[idx] - Hz[idx_i]));
                    Ez[idx] = ca * Ez[idx] + cb * ((Hy[idx] - Hy[idx_i]) - (Hx[idx] - Hx[idx_j]));
                }
            }
        }

        // 3. Soft Gaussian radar pulse excitation + backscatter RCS receiver sample
        float arg = (static_cast<float>(t) - 6.0f) / 2.5f;
        Ez[src_idx] += std::exp(-arg * arg);
        double ez_rx = static_cast<double>(Ez[rx_idx]);
        rcs_acc += ez_rx * ez_rx;
    }

    long long l3_tca = -1, l3_tcm = -1;
    papi.stop(l3_tca, l3_tcm);
    double t1 = omp_get_wtime();

    // Compute L2 energy checksum for numerical verification
    double energy = 0.0;
    #pragma omp parallel for reduction(+:energy) schedule(static)
    for (size_t idx = 0; idx < total; ++idx) {
        double e = static_cast<double>(Ex[idx]) * Ex[idx] +
                   static_cast<double>(Ey[idx]) * Ey[idx] +
                   static_cast<double>(Ez[idx]) * Ez[idx];
        energy += e;
    }

    free(Ex); free(Ey); free(Ez);
    free(Hx); free(Hy); free(Hz);
    free(Ca); free(Cb);
    free_zorder_struct(zo);

    double elapsed = t1 - t0;
    // Exact FLOP count: 15 FLOPs/cell (H update on (N-1)^3) + 18 FLOPs/cell (E update on (N-2)^3)
    double n1 = static_cast<double>(N - 1);
    double n2 = static_cast<double>(N - 2);
    double total_flops = static_cast<double>(steps) * (15.0 * n1 * n1 * n1 + 18.0 * n2 * n2 * n2);
    double gflops = (elapsed > 0.0) ? (total_flops / (elapsed * 1e9)) : 0.0;
    double miss_rate = (l3_tca > 0 && l3_tcm >= 0) ? (static_cast<double>(l3_tcm) / static_cast<double>(l3_tca)) : -1.0;

    return BenchResult{"aorder", N, steps, num_threads, elapsed, gflops, l3_tca, l3_tcm, miss_rate, std::sqrt(energy), rcs_acc};
}

/*
 * ============================================================================
 * 2. Z-ORDER (MORTON) 3D FDTD SOLVER
 *    Uses zoGetIndexZOrder directly via professor's zorder-lib bit-interleaving
 *    lookup tables (zIbits | zJbits | zKbits).
 * ============================================================================
 */
inline BenchResult run_fdtd_zorder(size_t N, int steps, int num_threads) {
    omp_set_num_threads(num_threads);
    ZOrderStruct *zo = zoInitZOrderIndexing(N, N, N, ZORDER_LAYOUT);
    const size_t total = zo->zo_totalSize;

    float *Ex = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Ey = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Ez = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Hx = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Hy = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Hz = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Ca = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));
    float *Cb = static_cast<float *>(std::aligned_alloc(64, total * sizeof(float)));

    if (!Ex || !Ey || !Ez || !Hx || !Hy || !Hz || !Ca || !Cb) {
        std::cerr << "ERROR: Allocation failed for Z-order N=" << N << "\n";
        std::exit(1);
    }

    // First-touch NUMA-aware initialization along Z-order indices
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < N; ++k) {
        for (size_t j = 0; j < N; ++j) {
            for (size_t i = 0; i < N; ++i) {
                off_t idx = zoGetIndexZOrder(zo, i, j, k);
                Ex[idx] = 0.0f; Ey[idx] = 0.0f; Ez[idx] = 0.0f;
                Hx[idx] = 0.0f; Hy[idx] = 0.0f; Hz[idx] = 0.0f;
                init_weather_material(i, j, k, N, Ca[idx], Cb[idx]);
            }
        }
    }

    const size_t src_i = N / 4, src_j = N / 2, src_k = N / 2;
    const size_t rx_i  = N / 4 - 2, rx_j = N / 2, rx_k = N / 2;
    const off_t src_idx = zoGetIndexZOrder(zo, src_i, src_j, src_k);
    const off_t rx_idx  = zoGetIndexZOrder(zo, rx_i, rx_j, rx_k);
    const float Db = FDTDConstants::Db;

    PapiL3Monitor papi;
    double rcs_acc = 0.0;

    double t0 = omp_get_wtime();
    papi.start();

    for (int t = 0; t < steps; ++t) {
        // 1. Update Magnetic Fields (Hx, Hy, Hz)
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < N - 1; ++k) {
            for (size_t j = 0; j < N - 1; ++j) {
                for (size_t i = 0; i < N - 1; ++i) {
                    off_t idx   = zoGetIndexZOrder(zo, i,     j,     k);
                    off_t idx_i = zoGetIndexZOrder(zo, i + 1, j,     k);
                    off_t idx_j = zoGetIndexZOrder(zo, i,     j + 1, k);
                    off_t idx_k = zoGetIndexZOrder(zo, i,     j,     k + 1);

                    Hx[idx] -= Db * ((Ez[idx_j] - Ez[idx]) - (Ey[idx_k] - Ey[idx]));
                    Hy[idx] -= Db * ((Ex[idx_k] - Ex[idx]) - (Ez[idx_i] - Ez[idx]));
                    Hz[idx] -= Db * ((Ey[idx_i] - Ey[idx]) - (Ex[idx_j] - Ex[idx]));
                }
            }
        }

        // 2. Update Electric Fields (Ex, Ey, Ez)
        #pragma omp parallel for schedule(static)
        for (size_t k = 1; k < N - 1; ++k) {
            for (size_t j = 1; j < N - 1; ++j) {
                for (size_t i = 1; i < N - 1; ++i) {
                    off_t idx   = zoGetIndexZOrder(zo, i,     j,     k);
                    off_t idx_i = zoGetIndexZOrder(zo, i - 1, j,     k);
                    off_t idx_j = zoGetIndexZOrder(zo, i,     j - 1, k);
                    off_t idx_k = zoGetIndexZOrder(zo, i,     j,     k - 1);

                    float ca = Ca[idx];
                    float cb = Cb[idx];

                    Ex[idx] = ca * Ex[idx] + cb * ((Hz[idx] - Hz[idx_j]) - (Hy[idx] - Hy[idx_k]));
                    Ey[idx] = ca * Ey[idx] + cb * ((Hx[idx] - Hx[idx_k]) - (Hz[idx] - Hz[idx_i]));
                    Ez[idx] = ca * Ez[idx] + cb * ((Hy[idx] - Hy[idx_i]) - (Hx[idx] - Hx[idx_j]));
                }
            }
        }

        // 3. Soft Gaussian radar pulse excitation + backscatter RCS receiver sample
        float arg = (static_cast<float>(t) - 6.0f) / 2.5f;
        Ez[src_idx] += std::exp(-arg * arg);
        double ez_rx = static_cast<double>(Ez[rx_idx]);
        rcs_acc += ez_rx * ez_rx;
    }

    long long l3_tca = -1, l3_tcm = -1;
    papi.stop(l3_tca, l3_tcm);
    double t1 = omp_get_wtime();

    // Compute L2 energy checksum for numerical verification
    double energy = 0.0;
    #pragma omp parallel for reduction(+:energy) schedule(static)
    for (size_t idx = 0; idx < total; ++idx) {
        double e = static_cast<double>(Ex[idx]) * Ex[idx] +
                   static_cast<double>(Ey[idx]) * Ey[idx] +
                   static_cast<double>(Ez[idx]) * Ez[idx];
        energy += e;
    }

    free(Ex); free(Ey); free(Ez);
    free(Hx); free(Hy); free(Hz);
    free(Ca); free(Cb);
    free_zorder_struct(zo);

    double elapsed = t1 - t0;
    double n1 = static_cast<double>(N - 1);
    double n2 = static_cast<double>(N - 2);
    double total_flops = static_cast<double>(steps) * (15.0 * n1 * n1 * n1 + 18.0 * n2 * n2 * n2);
    double gflops = (elapsed > 0.0) ? (total_flops / (elapsed * 1e9)) : 0.0;
    double miss_rate = (l3_tca > 0 && l3_tcm >= 0) ? (static_cast<double>(l3_tcm) / static_cast<double>(l3_tca)) : -1.0;

    return BenchResult{"zorder", N, steps, num_threads, elapsed, gflops, l3_tca, l3_tcm, miss_rate, std::sqrt(energy), rcs_acc};
}
