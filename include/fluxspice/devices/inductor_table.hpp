// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include <vector>
#include <string>
#include <unordered_map>
#include <cmath>

namespace fluxspice {

template <typename T = double>
struct InductorTable {
    size_t count = 0;

    // Component identifiers & Connectivity
    std::vector<std::string> labels;
    std::vector<NodeId> node_pos;
    std::vector<NodeId> node_neg;
    std::vector<int32_t> chord_idx; // Index in cotree chord array

    // Inductance Values
    std::vector<T> inductance;      // Self-inductance [H]
    std::vector<T> current;         // Branch current [A]
    std::vector<T> flux;            // Branch flux [Wb]
    std::vector<T> initial_flux;    // Trapped / initial branch flux [Wb]

    // Mutual Inductances: K_label L1 L2 coupling_factor
    struct MutualPair {
        std::string label;
        size_t ind1_idx;
        size_t ind2_idx;
        T coupling_factor; // k in [-1.0, 1.0]
        T mutual_val;      // M = k * sqrt(L1 * L2)
    };
    std::vector<MutualPair> mutual_pairs;

    std::unordered_map<std::string, size_t> label_to_idx;

    void add_inductor(std::string label, NodeId pos, NodeId neg, T value, T init_flux = 0.0) {
        label_to_idx[label] = count;
        labels.push_back(label);
        node_pos.push_back(pos);
        node_neg.push_back(neg);
        chord_idx.push_back(static_cast<int32_t>(count));
        inductance.push_back(value);
        current.push_back(0.0);
        flux.push_back(init_flux);
        initial_flux.push_back(init_flux);
        ++count;
    }

    bool add_mutual_coupling(std::string k_label, const std::string& l1, const std::string& l2, T k_val) {
        auto it1 = label_to_idx.find(l1);
        auto it2 = label_to_idx.find(l2);
        if (it1 == label_to_idx.end() || it2 == label_to_idx.end()) {
            return false;
        }
        size_t idx1 = it1->second;
        size_t idx2 = it2->second;
        T m_val = k_val * std::sqrt(inductance[idx1] * inductance[idx2]);

        mutual_pairs.push_back({
            std::move(k_label),
            idx1,
            idx2,
            k_val,
            m_val
        });
        return true;
    }
};

} // namespace fluxspice
