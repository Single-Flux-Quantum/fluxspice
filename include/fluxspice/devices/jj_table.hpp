// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include "fluxspice/core/constants.hpp"
#include <vector>
#include <string>
#include <cmath>

namespace fluxspice {

template <typename T = double>
struct alignas(64) JJTable {
    size_t count = 0;

    // Component identifiers & Connectivity
    std::vector<std::string> labels;
    std::vector<NodeId> node_pos;
    std::vector<NodeId> node_neg;
    std::vector<int32_t> state_idx; // Index in state vector y: [phi_idx, v_idx]

    // Physical Parameters (Scaled by Area / Parameter overrides)
    std::vector<T> Ic;              // Critical current [A]
    std::vector<T> Cap;             // Shunt capacitance [F]
    std::vector<T> Rn;              // Normal resistance [Ohm]
    std::vector<T> R0;              // Subgap resistance [Ohm]
    std::vector<T> Vgap;            // Gap voltage [V]
    std::vector<T> delta_v;         // Gap transition voltage spread [V]
    std::vector<T> phase_offset;    // Intrinsic phase shift (e.g. pi for pi-junctions)

    // Current-Phase Relation (CPR) harmonics: I_sc = Ic * sum(c_h * sin(h * (phi - phi_off)))
    std::vector<T> cpr_c1;          // Fundamental sin(1*phi)
    std::vector<T> cpr_c2;          // Second harmonic sin(2*phi)

    // Dynamic State Variables
    std::vector<T> phi;             // Superconducting phase difference [rad]
    std::vector<T> v;               // Junction voltage [V]
    std::vector<T> i_j;             // Total current [A]

    void reserve(size_t n) {
        labels.reserve(n);
        node_pos.reserve(n);
        node_neg.reserve(n);
        state_idx.reserve(n);
        Ic.reserve(n);
        Cap.reserve(n);
        Rn.reserve(n);
        R0.reserve(n);
        Vgap.reserve(n);
        delta_v.reserve(n);
        phase_offset.reserve(n);
        cpr_c1.reserve(n);
        cpr_c2.reserve(n);
        phi.reserve(n);
        v.reserve(n);
        i_j.reserve(n);
    }

    void add_junction(
        std::string label,
        NodeId pos, NodeId neg,
        T ic_val, T cap_val, T rn_val, T r0_val,
        T vgap_val = 2.8e-3, T delv_val = 0.1e-3,
        T phi_off = 0.0, T c1 = 1.0, T c2 = 0.0) 
    {
        labels.push_back(std::move(label));
        node_pos.push_back(pos);
        node_neg.push_back(neg);
        state_idx.push_back(static_cast<int32_t>(count * 2)); // 2 ODE states per JJ: (phi, v)

        Ic.push_back(ic_val);
        Cap.push_back(cap_val);
        Rn.push_back(rn_val);
        R0.push_back(r0_val > 0.0 ? r0_val : rn_val * 10.0);
        Vgap.push_back(vgap_val);
        delta_v.push_back(delv_val);
        phase_offset.push_back(phi_off);

        cpr_c1.push_back(c1);
        cpr_c2.push_back(c2);

        phi.push_back(0.0);
        v.push_back(0.0);
        i_j.push_back(0.0);

        ++count;
    }

    // Evaluates the supercurrent I_sc(phi) and quasiparticle current I_qp(V)
    // Supports continuous smooth hyperbolic transition to eliminate numerical stiffness
    FLUX_DEVICE_INLINE void evaluate(
        size_t idx, T cur_phi, T cur_v, 
        T& out_isc, T& out_iqp, T& out_gqp) const noexcept 
    {
        // 1. Multi-harmonic Supercurrent
        T dphi = cur_phi - phase_offset[idx];
        out_isc = Ic[idx] * (cpr_c1[idx] * std::sin(dphi) + cpr_c2[idx] * std::sin(2.0 * dphi));

        // 2. Continuous Smooth Quasiparticle Conduction (Hyperbolic Tangent Smoothing)
        // Eliminates discontinuous LU refactorizations inside the time loop!
        T abs_v = std::abs(cur_v);
        T vg = Vgap[idx];
        T dv = std::max<T>(delta_v[idx], 1e-6);

        // Smooth activation function in [0, 1] across transition zone
        T s = 0.5 * (1.0 + std::tanh((abs_v - vg) / (0.5 * dv)));
        
        // Effective conductance G(V) = G0 + (GN - G0) * s
        T g0 = 1.0 / R0[idx];
        T gn = 1.0 / Rn[idx];
        out_gqp = g0 + (gn - g0) * s;
        out_iqp = out_gqp * cur_v;
    }
};

} // namespace fluxspice
