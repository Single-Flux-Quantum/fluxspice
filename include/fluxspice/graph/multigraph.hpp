// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>

namespace fluxspice {

enum class BranchType : uint8_t {
    Junction,       // Tree candidate (T)
    Capacitor,      // Tree candidate (T)
    VoltageSource,  // Tree candidate (T)
    Inductor,       // Chord candidate (L)
    CurrentSource,  // Chord candidate (L)
    Resistor        // Can be Tree or Chord (handled via shunts)
};

struct Edge {
    int32_t edge_id;
    std::string label;
    BranchType type;
    NodeId u; // Positive node
    NodeId v; // Negative node
    int32_t device_table_index; // Index into corresponding SoA table
    bool is_in_tree = false;
    bool is_fictitious = false;
};

class CircuitMultigraph {
private:
    std::unordered_map<std::string, NodeId> node_name_to_id_;
    std::vector<std::string> id_to_node_name_;
    std::vector<Edge> edges_;
    NodeId next_node_id_ = 1; // 0 is reserved for GROUND

public:
    CircuitMultigraph() {
        // Node 0 is Ground
        node_name_to_id_["0"] = GROUND_NODE;
        node_name_to_id_["GND"] = GROUND_NODE;
        id_to_node_name_.push_back("0");
    }

    NodeId get_or_create_node(const std::string& name) {
        if (name == "0" || name == "GND" || name == "gnd") {
            return GROUND_NODE;
        }
        auto it = node_name_to_id_.find(name);
        if (it != node_name_to_id_.end()) {
            return it->second;
        }
        NodeId new_id = next_node_id_++;
        node_name_to_id_[name] = new_id;
        id_to_node_name_.push_back(name);
        return new_id;
    }

    [[nodiscard]] std::string get_node_name(NodeId id) const {
        if (id >= 0 && static_cast<size_t>(id) < id_to_node_name_.size()) {
            return id_to_node_name_[id];
        }
        return "UNKNOWN";
    }

    NodeId create_auxiliary_node(const std::string& name) {
        NodeId new_id = next_node_id_++;
        node_name_to_id_[name] = new_id;
        id_to_node_name_.push_back(name);
        return new_id;
    }

    int32_t add_edge(std::string label, BranchType type, NodeId u, NodeId v, int32_t device_idx, bool fictitious = false) {
        int32_t eid = static_cast<int32_t>(edges_.size());
        edges_.push_back({
            eid,
            std::move(label),
            type,
            u,
            v,
            device_idx,
            false, // is_in_tree
            fictitious
        });
        return eid;
    }

    [[nodiscard]] size_t num_nodes() const noexcept { return next_node_id_; }
    [[nodiscard]] size_t num_edges() const noexcept { return edges_.size(); }
    [[nodiscard]] const std::vector<Edge>& edges() const noexcept { return edges_; }
    [[nodiscard]] std::vector<Edge>& edges() noexcept { return edges_; }
};

} // namespace fluxspice
