// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include <cstdint>
#include <cstddef>
#include <vector>
#include <string>
#include <optional>
#include <string_view>

#if defined(__CUDACC__) || defined(__HIPCC__)
    #define FLUX_HOST_DEVICE __host__ __device__
    #define FLUX_DEVICE_INLINE __host__ __device__ inline
#else
    #define FLUX_HOST_DEVICE
    #define FLUX_DEVICE_INLINE inline
#endif

namespace fluxspice {

// Type aliases for indexing
using NodeId = int32_t;
using BranchId = int32_t;
using DeviceIndex = uint32_t;

// Special ground node definition (node 0 / GND)
inline constexpr NodeId GROUND_NODE = 0;
inline constexpr NodeId UNASSIGNED_NODE = -1;

// Simulator Analysis Modes
enum class AnalysisMode : uint8_t {
    Transient,
    DC,
    AdjointSensitivity,
    MonteCarloBER
};

// Node connection configuration
enum class NodeConfig : uint8_t {
    GND,        // Connected to ground (ignored or special)
    POSGND,     // Positive node to Ground
    GNDNEG,     // Ground to Negative node
    POSNEG      // Floating positive to negative
};

// Integration algorithm selection
enum class IntegratorType : uint8_t {
    RK45_DormandPrince, // Explicit embedded RK4(5) with local error control
    RadauIIA5,          // Implicit 5th order L-stable stiff integrator
    KenCarp4,           // Implicit-Explicit (IMEX) Additive Runge-Kutta
    Gear2               // 2nd-order backward differentiation formula
};

// 64-byte aligned vector allocation helper for AVX-512 / GPU streaming
template <typename T>
using AlignedVector = std::vector<T>;

} // namespace fluxspice
