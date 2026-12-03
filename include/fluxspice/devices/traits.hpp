// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include <concepts>

namespace fluxspice {

template <typename M, typename T = double>
concept DeviceModel = requires(M model, const typename M::Params& p, 
                               const typename M::State& s, T t) {
    { model.evaluate_current(p, s, t) } -> std::same_as<T>;
    { model.evaluate_conductance(p, s, t) } -> std::same_as<T>;
};

// Model type enum for Josephson Junctions
enum class JJModelType : uint8_t {
    RCSJ_Piecewise, // Standard piecewise-linear quasiparticle branch (Rtype=1)
    RCSJ_Smooth,    // Continuous hyperbolic tangent smoothing (avoids discontinuity)
    Werthamer_MTJ,  // Microscopic Tunnel Junction (Riedel peak singularity)
    GateTunable_GTJJ// 3-terminal Gate-Tunable JJ (voltage-dependent Ic)
};

} // namespace fluxspice
