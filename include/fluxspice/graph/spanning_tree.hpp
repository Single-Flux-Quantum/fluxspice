// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/graph/multigraph.hpp"
#include "fluxspice/devices/inductor_table.hpp"
#include <vector>
#include <queue>
#include <algorithm>
#include <numeric>

namespace fluxspice {

class SpanningTree {
private:
    struct DisjointSet {
        std::vector<int32_t> parent;
        explicit DisjointSet(size_t n) : parent(n) {
            std::iota(parent.begin(), parent.end(), 0);
        }
        int32_t add_node() {
            int32_t id = static_cast<int32_t>(parent.size());
            parent.push_back(id);
            return id;
        }
        int32_t find(int32_t i) {
            if (parent[i] == i) return i;
            return parent[i] = find(parent[i]);
        }
        bool unite(int32_t i, int32_t j) {
            int32_t root_i = find(i);
            int32_t root_j = find(j);
            if (root_i != root_j) {
                parent[root_i] = root_j;
                return true;
            }
            return false;
        }
    };

    struct TreeAdjacency {
        NodeId target_node;
        int32_t edge_id;
        int32_t direction; // +1 if edge goes u -> target, -1 if edge goes target -> u
    };

    struct TreeNode {
        NodeId parent = -1;
        int32_t parent_edge = -1;
        int32_t parent_sign = 0;
        int32_t depth = 0;
        int32_t comp_id = -1;
    };

    std::vector<int32_t> tree_edges_;  // Edge IDs of branches in Tree (T)
    std::vector<int32_t> chord_edges_; // Edge IDs of branches in Cotree Chords (L)
    std::vector<std::vector<TreeAdjacency>> tree_adj_;
    std::vector<TreeNode> tree_nodes_;
    size_t num_eps_inductors_ = 0;
    size_t num_tree_current_sources_ = 0;
    size_t num_chord_voltage_sources_ = 0;
    size_t num_components_ = 0;

public:
    void partition(CircuitMultigraph& graph) {
        partition_impl<double>(graph, nullptr, 1e-15);
    }

    template <typename T>
    void partition(CircuitMultigraph& graph, InductorTable<T>& ind_table, T l_eps = T(1e-15)) {
        partition_impl<T>(graph, &ind_table, static_cast<double>(l_eps));
    }

private:
    template <typename T>
    void partition_impl(CircuitMultigraph& graph, InductorTable<T>* ind_table, double l_eps) {
        tree_edges_.clear();
        chord_edges_.clear();
        num_eps_inductors_ = 0;
        num_tree_current_sources_ = 0;
        num_chord_voltage_sources_ = 0;
        num_components_ = 0;

        DisjointSet dsu(graph.num_nodes());

        // Pass 1 priority: E (VoltageSource) > J (Junction) > C (Capacitor)
        // Pass 2 priority: R (Resistor) > L (Inductor) > I (CurrentSource)
        // Keeping R before L guarantees every {E,J,C,R} component is spanned before
        // any tree inductor L_T is promoted, so chord resistors never span L_T.
        auto get_priority = [](BranchType t) -> int {
            switch (t) {
                case BranchType::VoltageSource: return 1;
                case BranchType::Junction:      return 2;
                case BranchType::Capacitor:     return 3;
                case BranchType::Resistor:      return 4;
                case BranchType::Inductor:      return 5;
                case BranchType::CurrentSource: return 6;
            }
            return 7;
        };

        const size_t orig_edge_count = graph.num_edges();
        std::vector<int32_t> pass1_edges;
        std::vector<int32_t> pass2_edges;
        pass1_edges.reserve(orig_edge_count);
        pass2_edges.reserve(orig_edge_count);

        for (size_t i = 0; i < orig_edge_count; ++i) {
            BranchType bt = graph.edges()[i].type;
            if (bt == BranchType::VoltageSource || bt == BranchType::Junction || bt == BranchType::Capacitor) {
                pass1_edges.push_back(static_cast<int32_t>(i));
            } else {
                pass2_edges.push_back(static_cast<int32_t>(i));
            }
        }

        auto by_prio = [&](int32_t a, int32_t b) {
            int p_a = get_priority(graph.edges()[a].type);
            int p_b = get_priority(graph.edges()[b].type);
            if (p_a != p_b) return p_a < p_b;
            return a < b;
        };
        std::sort(pass1_edges.begin(), pass1_edges.end(), by_prio);
        std::sort(pass2_edges.begin(), pass2_edges.end(), by_prio);

        // Pass 1: E, J, C — insert fictitious series L_eps on all-{J,C} cycles
        for (int32_t eid : pass1_edges) {
            NodeId u = graph.edges()[eid].u;
            NodeId v = graph.edges()[eid].v;
            BranchType bt = graph.edges()[eid].type;

            if (u != v && dsu.unite(u, v)) {
                graph.edges()[eid].is_in_tree = true;
                tree_edges_.push_back(eid);
            } else if (ind_table != nullptr && u != v &&
                       (bt == BranchType::Junction || bt == BranchType::Capacitor)) {
                // Split edge u -> v into (u -> w_eps) in T and L_eps (w_eps -> v) in L
                std::string label = graph.edges()[eid].label;
                NodeId w_eps = graph.create_auxiliary_node(label + "__eps");
                dsu.add_node();
                tree_adj_.resize(graph.num_nodes());

                graph.edges()[eid].v = w_eps;
                graph.edges()[eid].is_in_tree = true;
                dsu.unite(u, w_eps);
                tree_edges_.push_back(eid);

                std::string l_label = "L_eps_" + label;
                ind_table->add_inductor(l_label, w_eps, v, static_cast<T>(l_eps));
                int32_t l_idx = static_cast<int32_t>(ind_table->count - 1);
                int32_t l_eid = graph.add_edge(l_label, BranchType::Inductor, w_eps, v, l_idx, true);
                pass2_edges.push_back(l_eid);
                ++num_eps_inductors_;
            } else {
                graph.edges()[eid].is_in_tree = false;
                chord_edges_.push_back(eid);
                if (bt == BranchType::VoltageSource) {
                    ++num_chord_voltage_sources_;
                }
            }
        }

        std::sort(pass2_edges.begin(), pass2_edges.end(), by_prio);

        // Pass 2: R, L, I — bridge remaining nodes into a single connected spanning tree
        for (int32_t eid : pass2_edges) {
            auto& edge = graph.edges()[eid];
            if (edge.u != edge.v && dsu.unite(edge.u, edge.v)) {
                edge.is_in_tree = true;
                tree_edges_.push_back(eid);
                if (edge.type == BranchType::CurrentSource) {
                    ++num_tree_current_sources_;
                }
            } else {
                edge.is_in_tree = false;
                chord_edges_.push_back(eid);
            }
        }

        // Build adjacency list after all nodes (including any auxiliary L_eps nodes) exist
        tree_adj_.assign(graph.num_nodes(), {});
        for (int32_t eid : tree_edges_) {
            const auto& edge = graph.edges()[eid];
            tree_adj_[edge.u].push_back({edge.v, eid, +1});
            tree_adj_[edge.v].push_back({edge.u, eid, -1});
        }

        // Precompute rooted tree forest for O(depth) LCA path traversal without allocations
        tree_nodes_.assign(graph.num_nodes(), {});
        for (NodeId r = 0; r < static_cast<NodeId>(graph.num_nodes()); ++r) {
            if (tree_nodes_[r].comp_id != -1) continue;
            ++num_components_;
            tree_nodes_[r].comp_id = static_cast<int32_t>(r);
            tree_nodes_[r].depth = 0;
            tree_nodes_[r].parent = -1;
            tree_nodes_[r].parent_edge = -1;
            tree_nodes_[r].parent_sign = 0;

            std::queue<NodeId> q;
            q.push(r);
            while (!q.empty()) {
                NodeId u = q.front();
                q.pop();
                for (const auto& adj : tree_adj_[u]) {
                    if (tree_nodes_[adj.target_node].comp_id == -1) {
                        tree_nodes_[adj.target_node].comp_id = static_cast<int32_t>(r);
                        tree_nodes_[adj.target_node].parent = u;
                        tree_nodes_[adj.target_node].parent_edge = adj.edge_id;
                        tree_nodes_[adj.target_node].parent_sign = adj.direction;
                        tree_nodes_[adj.target_node].depth = tree_nodes_[u].depth + 1;
                        q.push(adj.target_node);
                    }
                }
            }
        }
    }

    // Finds the unique fundamental loop path in tree T when closing chord edge e_chord = (u -> v)
    // Returns vector of pairs (tree_edge_id, sign)
    // O(depth) LCA path retrieval without memory allocations
public:
    [[nodiscard]] std::vector<std::pair<int32_t, int32_t>> find_tree_path(
        NodeId start_node, NodeId end_node, size_t /*total_nodes*/ = 0) const 
    {
        if (start_node == end_node) return {};
        if (start_node < 0 || end_node < 0) return {};
        if (static_cast<size_t>(start_node) >= tree_nodes_.size() || static_cast<size_t>(end_node) >= tree_nodes_.size()) return {};
        if (tree_nodes_[start_node].comp_id != tree_nodes_[end_node].comp_id || tree_nodes_[start_node].comp_id == -1) {
            return {};
        }

        std::vector<std::pair<int32_t, int32_t>> up_path;
        std::vector<std::pair<int32_t, int32_t>> down_path;

        NodeId u = start_node;
        NodeId v = end_node;

        // Equalize depth of u and v
        while (tree_nodes_[u].depth > tree_nodes_[v].depth) {
            int32_t eid = tree_nodes_[u].parent_edge;
            int32_t sign = -tree_nodes_[u].parent_sign;
            up_path.push_back({eid, sign});
            u = tree_nodes_[u].parent;
        }

        while (tree_nodes_[v].depth > tree_nodes_[u].depth) {
            int32_t eid = tree_nodes_[v].parent_edge;
            int32_t sign = tree_nodes_[v].parent_sign;
            down_path.push_back({eid, sign});
            v = tree_nodes_[v].parent;
        }

        // Step both u and v up to their Lowest Common Ancestor (LCA)
        while (u != v) {
            int32_t u_eid = tree_nodes_[u].parent_edge;
            int32_t u_sign = -tree_nodes_[u].parent_sign;
            up_path.push_back({u_eid, u_sign});
            u = tree_nodes_[u].parent;

            int32_t v_eid = tree_nodes_[v].parent_edge;
            int32_t v_sign = tree_nodes_[v].parent_sign;
            down_path.push_back({v_eid, v_sign});
            v = tree_nodes_[v].parent;
        }

        // Reverse down_path to form LCA -> end_node direction
        std::reverse(down_path.begin(), down_path.end());

        // Concatenate up_path (start_node -> LCA) and down_path (LCA -> end_node)
        up_path.insert(up_path.end(), down_path.begin(), down_path.end());
        return up_path;
    }

    [[nodiscard]] const std::vector<int32_t>& tree_edges() const noexcept { return tree_edges_; }
    [[nodiscard]] const std::vector<int32_t>& chord_edges() const noexcept { return chord_edges_; }
    [[nodiscard]] const std::vector<std::vector<TreeAdjacency>>& tree_adj() const noexcept { return tree_adj_; }
    [[nodiscard]] size_t num_eps_inductors() const noexcept { return num_eps_inductors_; }
    [[nodiscard]] size_t num_tree_current_sources() const noexcept { return num_tree_current_sources_; }
    [[nodiscard]] size_t num_chord_voltage_sources() const noexcept { return num_chord_voltage_sources_; }
    [[nodiscard]] size_t num_components() const noexcept { return num_components_; }
    [[nodiscard]] bool has_singular_current_cutset() const noexcept { return num_tree_current_sources_ > 0; }
    [[nodiscard]] bool has_voltage_source_loop() const noexcept { return num_chord_voltage_sources_ > 0; }
};

} // namespace fluxspice
