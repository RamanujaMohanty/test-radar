cmake_minimum_required(VERSION 3.16)
project(fdtd_zorder_bench LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(OpenMP REQUIRED)

add_library(zorder STATIC
    external/zorder-lib/zorder.c
)
target_include_directories(zorder PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/external/zorder-lib
)

add_executable(fdtd_bench
    src/main.cpp
    src/papi_utils.cpp
    src/solver_aorder.cpp
    src/solver_zorder.cpp
)

target_include_directories(fdtd_bench PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
)

target_compile_options(fdtd_bench PRIVATE
    -O3
    -march=native
    -fopt-info-vec-all
)

target_link_libraries(fdtd_bench PRIVATE
    zorder
    OpenMP::OpenMP_CXX
    m
)

find_path(PAPI_INCLUDE_DIR papi.h)
find_library(PAPI_LIBRARY papi)
if(PAPI_INCLUDE_DIR AND PAPI_LIBRARY)
    target_compile_definitions(fdtd_bench PRIVATE USE_PAPI)
    target_include_directories(fdtd_bench PRIVATE ${PAPI_INCLUDE_DIR})
    target_link_libraries(fdtd_bench PRIVATE ${PAPI_LIBRARY})
endif()
