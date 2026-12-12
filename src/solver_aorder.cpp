#include "fdtd_solver.hpp"
#include "papi_utils.hpp"

#include <cmath>
#include <cstdlib>
#include <omp.h>

extern "C" {
#include "zorder.h"
}

// Initializes field arrays and atmospheric dielectric coefficients in row-major order.
static void init_aorder_fields(ZOrder* zo, size_t n, float* Ex, float* Ey, float* Ez,
                               float* Hx, float* Hy, float* Hz, float* Ca, float* Cb) {
    const float center = static_cast<float>(n) * 0.5f;
    const float r_rain = static_cast<float>(n) * 0.25f;
    const float r_ice = static_cast<float>(n) * 0.12f;
    const float dt_dx = 0.5f;

    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < n; ++k) {
        for (size_t j = 0; j < n; ++j) {
            for (size_t i = 0; i < n; ++i) {
                off_t idx = zoGetIndexArrayOrder(zo, i, j, k);
                Ex[idx] = 0.0f;
                Ey[idx] = 0.0f;
                Ez[idx] = 0.0f;
                Hx[idx] = 0.0f;
                Hy[idx] = 0.0f;
                Hz[idx] = 0.0f;

                float dx = static_cast<float>(i) - center;
                float dy = static_cast<float>(j) - center;
                float dz = static_cast<float>(k) - center;
                float dist = std::sqrt(dx * dx + dy * dy + dz * dz);

                float eps_r = 1.0f;
                float sigma = 0.0f;
                if (dist <= r_ice) {
                    eps_r = 3.17f;
                    sigma = 0.001f;
                } else if (dist <= r_rain) {
                    eps_r = 4.50f;
                    sigma = 0.005f;
                }

                float loss = sigma * dt_dx / (2.0f * eps_r);
                Ca[idx] = (1.0f - loss) / (1.0f + loss);
                Cb[idx] = (dt_dx / eps_r) / (1.0f + loss);
            }
        }
    }
}

// Computes the L2 electric-field energy checksum across the row-major grid.
static double compute_aorder_checksum(ZOrder* zo, size_t n, const float* Ex, const float* Ey, const float* Ez) {
    double sum = 0.0;
    #pragma omp parallel for schedule(static) reduction(+:sum)
    for (size_t k = 0; k < n; ++k) {
        for (size_t j = 0; j < n; ++j) {
            for (size_t i = 0; i < n; ++i) {
                off_t idx = zoGetIndexArrayOrder(zo, i, j, k);
                double ex = static_cast<double>(Ex[idx]);
                double ey = static_cast<double>(Ey[idx]);
                double ez = static_cast<double>(Ez[idx]);
                sum += ex * ex + ey * ey + ez * ez;
            }
        }
    }
    return std::sqrt(sum);
}

// Executes the 3D Yee-cell FDTD benchmark using row-major array ordering.
BenchResult run_aorder_solver(const SimParams& params) {
    omp_set_num_threads(params.threads);
    const size_t n = params.grid_n;

    ZOrder* zo = zoInit(n, n, n, ZO_ARRAY_ORDER);
    const size_t total = static_cast<size_t>(zoGetTotalSize(zo));

    float* Ex = alloc_aligned_floats(total);
    float* Ey = alloc_aligned_floats(total);
    float* Ez = alloc_aligned_floats(total);
    float* Hx = alloc_aligned_floats(total);
    float* Hy = alloc_aligned_floats(total);
    float* Hz = alloc_aligned_floats(total);
    float* Ca = alloc_aligned_floats(total);
    float* Cb = alloc_aligned_floats(total);

    init_aorder_fields(zo, n, Ex, Ey, Ez, Hx, Hy, Hz, Ca, Cb);

    const float Db = 0.5f;
    const size_t src_i = n / 2;
    const size_t src_j = n / 2;
    const size_t src_k = n / 4;
    const off_t src_idx = zoGetIndexArrayOrder(zo, src_i, src_j, src_k);

    PapiHandle papi = papi_start_l3();
    double t0 = omp_get_wtime();

    for (int t = 0; t < params.steps; ++t) {
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < n - 1; ++k) {
            for (size_t j = 0; j < n - 1; ++j) {
                for (size_t i = 0; i < n - 1; ++i) {
                    off_t idx = zoGetIndexArrayOrder(zo, i, j, k);
                    off_t idx_i = zoGetIndexArrayOrder(zo, i + 1, j, k);
                    off_t idx_j = zoGetIndexArrayOrder(zo, i, j + 1, k);
                    off_t idx_k = zoGetIndexArrayOrder(zo, i, j, k + 1);

                    Hx[idx] -= Db * ((Ez[idx_j] - Ez[idx]) - (Ey[idx_k] - Ey[idx]));
                    Hy[idx] -= Db * ((Ex[idx_k] - Ex[idx]) - (Ez[idx_i] - Ez[idx]));
                    Hz[idx] -= Db * ((Ey[idx_i] - Ey[idx]) - (Ex[idx_j] - Ex[idx]));
                }
            }
        }

        #pragma omp parallel for schedule(static)
        for (size_t k = 1; k < n - 1; ++k) {
            for (size_t j = 1; j < n - 1; ++j) {
                for (size_t i = 1; i < n - 1; ++i) {
                    off_t idx = zoGetIndexArrayOrder(zo, i, j, k);
                    off_t idx_im = zoGetIndexArrayOrder(zo, i - 1, j, k);
                    off_t idx_jm = zoGetIndexArrayOrder(zo, i, j - 1, k);
                    off_t idx_km = zoGetIndexArrayOrder(zo, i, j, k - 1);

                    Ex[idx] = Ca[idx] * Ex[idx] + Cb[idx] * ((Hz[idx] - Hz[idx_jm]) - (Hy[idx] - Hy[idx_km]));
                    Ey[idx] = Ca[idx] * Ey[idx] + Cb[idx] * ((Hx[idx] - Hx[idx_km]) - (Hz[idx] - Hz[idx_im]));
                    Ez[idx] = Ca[idx] * Ez[idx] + Cb[idx] * ((Hy[idx] - Hy[idx_im]) - (Hx[idx] - Hx[idx_jm]));
                }
            }
        }

        float pulse = std::exp(-0.5f * std::pow((static_cast<float>(t) - 10.0f) / 3.0f, 2.0f));
        Ez[src_idx] += pulse;
    }

    double t1 = omp_get_wtime();

    BenchResult res;
    papi_stop_l3(papi, res.l3_tca, res.l3_tcm, res.l3_miss_rate);
    res.wall_sec = t1 - t0;
    res.gflops = compute_total_flops(n, params.steps) / (res.wall_sec * 1e9);
    res.energy_checksum = compute_aorder_checksum(zo, n, Ex, Ey, Ez);

    std::free(Ex);
    std::free(Ey);
    std::free(Ez);
    std::free(Hx);
    std::free(Hy);
    std::free(Hz);
    std::free(Ca);
    std::free(Cb);
    zoDestroy(zo);

    return res;
}
