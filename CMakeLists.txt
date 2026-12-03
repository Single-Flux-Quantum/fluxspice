cmake_minimum_required(VERSION 3.20)
project(fluxspice VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Optimization and warning flags
if(MSVC)
    add_compile_options(/W4 /EHsc /O2 /permissive-)
else()
    add_compile_options(-Wall -Wextra -Wpedantic -O3)
    if(MINGW)
        add_link_options(-static)
    endif()
endif()

# Include directories
include_directories(include)

# Core FluxSPICE Library
add_library(fluxspice_core STATIC
    src/simulator.cpp
)

target_include_directories(fluxspice_core PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    target_link_libraries(fluxspice_core PUBLIC OpenMP::OpenMP_CXX)
else()
    if(NOT MSVC)
        target_compile_options(fluxspice_core PUBLIC -fopenmp)
        target_link_options(fluxspice_core PUBLIC -fopenmp)
    endif()
endif()

# Optional accelerated Sparse Cholesky backends (falls back to built-in Native-Sparse-LDLT)
find_package(CHOLMOD QUIET)
if(CHOLMOD_FOUND)
    target_compile_definitions(fluxspice_core PUBLIC FLUXSPICE_HAS_CHOLMOD)
    if(TARGET SuiteSparse::CHOLMOD)
        target_link_libraries(fluxspice_core PUBLIC SuiteSparse::CHOLMOD)
    elseif(TARGET SuiteSparse::CHOLMOD_static)
        target_link_libraries(fluxspice_core PUBLIC SuiteSparse::CHOLMOD_static)
    else()
        target_link_libraries(fluxspice_core PUBLIC ${CHOLMOD_LIBRARIES})
        if(CHOLMOD_INCLUDE_DIRS)
            target_include_directories(fluxspice_core PUBLIC ${CHOLMOD_INCLUDE_DIRS})
        elseif(CHOLMOD_INCLUDE_DIR)
            target_include_directories(fluxspice_core PUBLIC ${CHOLMOD_INCLUDE_DIR})
        endif()
    endif()
else()
    find_package(Eigen3 QUIET NO_MODULE)
    if(Eigen3_FOUND)
        target_compile_definitions(fluxspice_core PUBLIC FLUXSPICE_HAS_EIGEN)
        target_link_libraries(fluxspice_core PUBLIC Eigen3::Eigen)
    endif()
endif()

# Standalone CLI Executable (fluxspice-cli)
add_executable(fluxspice-cli
    src/cli/main.cpp
)
target_link_libraries(fluxspice-cli PRIVATE fluxspice_core)

# Unit and Regression Test Suite (test_fluxspice)
add_executable(test_fluxspice
    tests/test_all.cpp
)
target_link_libraries(test_fluxspice PRIVATE fluxspice_core)
