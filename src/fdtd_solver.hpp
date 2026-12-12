#pragma once

#include "fdtd_common.hpp"

// Executes the 3D Yee-cell FDTD benchmark using row-major array ordering.
BenchResult run_aorder_solver(const SimParams& params);

// Executes the 3D Yee-cell FDTD benchmark using Morton Z-order indexing.
BenchResult run_zorder_solver(const SimParams& params);
