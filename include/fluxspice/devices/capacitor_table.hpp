// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include <vector>
#include <string>

namespace fluxspice {

template <typename T = double>
struct CapacitorTable {
    size_t count = 0;

    std::vector<std::string> labels;
    std::vector<NodeId> node_pos;
    std::vector<NodeId> node_neg;
    std::vector<int32_t> state_idx; // Index in state vector y: [q_idx, v_idx]

    std::vector<T> capacitance;     // Capacitance [F]
    std::vector<T> voltage;         // Voltage across capacitor [V]
    std::vector<T> charge;          // Charge Q = C * V [C]
    std::vector<T> initial_voltage; // Initial voltage V(0) [V]

    void add_capacitor(std::string label, NodeId pos, NodeId neg, T val, T init_v = 0.0) {
        labels.push_back(std::move(label));
        node_pos.push_back(pos);
        node_neg.push_back(neg);
        state_idx.push_back(static_cast<int32_t>(count));
        capacitance.push_back(val);
        voltage.push_back(init_v);
        charge.push_back(val * init_v);
        initial_voltage.push_back(init_v);
        ++count;
    }
};

} // namespace fluxspice
