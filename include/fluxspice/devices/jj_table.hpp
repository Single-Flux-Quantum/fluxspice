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
    std::vector<T> inv_Cap;         // Precomputed 1 / max(Cap, 1e-18) [F^-1]
    std::vector<T> Rn;              // Normal resistance [Ohm]
    std::vector<T> R0;              // Subgap resistance [Ohm]
    std::vector<T> Gn;              // Precomputed 1 / Rn [S]
    std::vector<T> G0;              // Precomputed 1 / R0 [S]
    std::vector<T> Vgap;            // Gap voltage [V]
    std::vector<T> delta_v;         // Gap transition voltage spread [V]
    std::vector<T> inv_half_dv;     // Precomputed 1 / (0.5 * max(delta_v, 1e-6)) [V^-1]
    std::vector<T> phase_offset;    // Intrinsic phase shift (e.g. pi for pi-junctions)
    std::vector<int> rtype;         // RCSJ quasiparticle model type (0 = none, >=1 = smooth tanh)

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
        inv_Cap.reserve(n);
        Rn.reserve(n);
        R0.reserve(n);
        Gn.reserve(n);
        G0.reserve(n);
        Vgap.reserve(n);
        delta_v.reserve(n);
        inv_half_dv.reserve(n);
        phase_offset.reserve(n);
        rtype.reserve(n);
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
        T phi_off = 0.0, T c1 = 1.0, T c2 = 0.0,
        int rtype_val = 1) 
    {
        labels.push_back(std::move(label));
        node_pos.push_back(pos);
        node_neg.push_back(neg);
        state_idx.push_back(static_cast<int32_t>(count * 2)); // 2 ODE states per JJ: (phi, v)

        T r0_eff = (r0_val > T(0)) ? r0_val : rn_val * T(10);
        T dv_eff = std::max<T>(delv_val, T(1e-6));
        Ic.push_back(ic_val);
        Cap.push_back(cap_val);
        inv_Cap.push_back(T(1) / std::max<T>(cap_val, T(1e-18)));
        Rn.push_back(rn_val);
        R0.push_back(r0_eff);
        Gn.push_back(rn_val > T(0) ? T(1) / rn_val : T(0));
        G0.push_back(r0_eff > T(0) ? T(1) / r0_eff : T(0));
        Vgap.push_back(vgap_val);
        delta_v.push_back(delv_val);
        inv_half_dv.push_back(T(2) / dv_eff);
        phase_offset.push_back(phi_off);
        rtype.push_back(rtype_val);

        cpr_c1.push_back(c1);
        cpr_c2.push_back(c2);

        phi.push_back(0.0);
        v.push_back(0.0);
        i_j.push_back(0.0);

        ++count;
    }

    // Dynamic quasiparticle conductance G_qp(V) at voltage cur_v [S]
    [[nodiscard]] FLUX_DEVICE_INLINE T evaluate_gqp(size_t idx, T cur_v) const noexcept {
        if (rtype[idx] == 0) {
            return T(0);
        }
        T x = (std::abs(cur_v) - Vgap[idx]) * inv_half_dv[idx];
        // For |x| >= 19.0, 0.5*(1 + tanh(x)) is exact 0.0 or 1.0 in IEEE-754 double
        if (x <= T(-19)) return G0[idx];
        if (x >= T(19)) return Gn[idx];
        T s = T(0.5) * (T(1) + std::tanh(x));
        return G0[idx] + (Gn[idx] - G0[idx]) * s;
    }

    // Evaluates the supercurrent I_sc(phi) and quasiparticle current I_qp(V)
    // Supports continuous smooth hyperbolic transition to eliminate numerical stiffness
    FLUX_DEVICE_INLINE void evaluate(
        size_t idx, T cur_phi, T cur_v, 
        T& out_isc, T& out_iqp, T& out_gqp) const noexcept 
    {
        // 1. Multi-harmonic Supercurrent (skip 2nd harmonic sin when c2 == 0)
        T dphi = cur_phi - phase_offset[idx];
        T sc = cpr_c1[idx] * std::sin(dphi);
        if (cpr_c2[idx] != T(0)) {
            sc += cpr_c2[idx] * std::sin(T(2) * dphi);
        }
        out_isc = Ic[idx] * sc;

        // 2. Quasiparticle Conduction (0 when rtype=0; smooth tanh transition otherwise)
        out_gqp = evaluate_gqp(idx, cur_v);
        out_iqp = out_gqp * cur_v;
    }
};

} // namespace fluxspice
