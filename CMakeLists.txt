cmake_minimum_required(VERSION 3.16)
project(csc746_fdtd_zorder LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_C_STANDARD 11)

option(USE_PAPI "Enable PAPI hardware performance counters (PAPI_L3_TCA / PAPI_L3_TCM)" OFF)
option(VEC_REPORT "Emit compiler AVX2/SIMD auto-vectorization diagnostics" OFF)

find_package(OpenMP REQUIRED)

add_subdirectory(external/zorder-lib)

add_executable(fdtd_bench src/main.cpp)
target_link_libraries(fdtd_bench PRIVATE zorder-lib OpenMP::OpenMP_CXX)

# Optimization flags targeting Perlmutter AMD EPYC 7763 (AVX2)
target_compile_options(fdtd_bench PRIVATE -O3 -march=native -Wall -Wextra)

if(VEC_REPORT)
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        target_compile_options(fdtd_bench PRIVATE -fopt-info-vec-all)
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        target_compile_options(fdtd_bench PRIVATE -Rpass=loop-vectorize -Rpass-missed=loop-vectorize)
    endif()
endif()

if(USE_PAPI)
    find_path(PAPI_INCLUDE_DIR papi.h
        HINTS $ENV{PAPI_ROOT}/include $ENV{CRAY_PAPI_PREFIX}/include /opt/cray/pe/papi/default/include /usr/include)
    find_library(PAPI_LIBRARY papi
        HINTS $ENV{PAPI_ROOT}/lib $ENV{PAPI_ROOT}/lib64 $ENV{CRAY_PAPI_PREFIX}/lib $ENV{CRAY_PAPI_PREFIX}/lib64 /opt/cray/pe/papi/default/lib64 /usr/lib64)

    if(PAPI_INCLUDE_DIR AND PAPI_LIBRARY)
        message(STATUS "PAPI found: ${PAPI_LIBRARY} (headers: ${PAPI_INCLUDE_DIR})")
        target_compile_definitions(fdtd_bench PRIVATE USE_PAPI=1)
        target_include_directories(fdtd_bench PRIVATE ${PAPI_INCLUDE_DIR})
        target_link_libraries(fdtd_bench PRIVATE ${PAPI_LIBRARY})
    else()
        message(WARNING "USE_PAPI=ON requested, but libpapi / papi.h not found. Building without PAPI.")
    endif()
endif()
