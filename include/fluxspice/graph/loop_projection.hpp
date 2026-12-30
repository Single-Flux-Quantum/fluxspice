// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include "fluxspice/core/constants.hpp"
#include "fluxspice/graph/multigraph.hpp"
#include "fluxspice/graph/spanning_tree.hpp"
#include "fluxspice/graph/sparse_cholesky.hpp"
#include "fluxspice/devices/jj_table.hpp"
#include "fluxspice/devices/inductor_table.hpp"
#include "fluxspice/devices/capacitor_table.hpp"
#include "fluxspice/devices/resistor_table.hpp"
#include "fluxspice/devices/source_table.hpp"
#include <vector>
#include <unordered_map>
#include <memory>
#include <cmath>
#include <algorithm>
#include <cassert>

namespace fluxspice {

template <typename T = double>
class LoopProjectionEngine {
public:
    struct TreeRef {
        uint32_t idx;
        int32_t sign; // +1 or -1
    };

    struct ChordRef {
        uint32_t chord_idx;
        int32_t sign; // +1 or -1
    };

    struct BiasFluxTerm {
        uint32_t chord_idx;
        T coeff; // Flux [Wb] added to chord_flux per Ampere of current source
    };

private:
    size_t num_jj_ = 0;
    size_t num_cap_ = 0;
    size_t num_tree_res_ = 0;
    size_t num_tree_ind_ = 0;
    size_t num_ind_chords_ = 0;
    size_t num_sources_ = 0;

    // Sparse fundamental loop incidence for each chord inductor c in [0, num_ind_chords_):
    // Flattened CSR for cache-friendly, zero-pointer-chasing OpenMP evaluation
    std::vector<uint32_t> chord_jj_offsets_;
    std::vector<TreeRef> chord_jj_items_;
    std::vector<std::vector<TreeRef>> chord_jjs_;
    std::vector<std::vector<TreeRef>> chord_caps_;
    std::vector<std::vector<TreeRef>> chord_tree_res_;
    std::vector<std::vector<TreeRef>> chord_vsources_;
    std::vector<std::vector<TreeRef>> chord_tree_inds_;

    // Transposed incidence for projecting chord currents I_L back into tree elements:
    std::vector<uint32_t> jj_chord_offsets_;
    std::vector<ChordRef> jj_chord_items_;
    std::vector<std::vector<ChordRef>> jj_chords_;
    std::vector<std::vector<ChordRef>> cap_chords_;
    std::vector<std::vector<ChordRef>> rt_chords_;

    // Constant trapped / external flux per chord [Wb]
    std::vector<T> chord_const_flux_;

    // Precomputed coupling from independent current sources flowing through tree inductors:
    // source_idx -> list of (chord_idx, coeff) such that chord_flux[c] += coeff * I_source(t)
    std::vector<std::vector<BiasFluxTerm>> current_source_flux_terms_;

    // Tree inductor metadata for exact V_{LT} = L_T * dI_{LT}/dt + sum M * dI_m/dt voltage reconstruction
    std::vector<T> lt_inductance_;
    struct SrcLtTerm {
        uint32_t lt_idx;
        T dir;
    };
    std::vector<std::vector<SrcLtTerm>> current_source_lt_terms_;

    struct MutualTerm {
        uint8_t other_is_tree;
        uint32_t other_local_idx;
        T mutual_val;
    };
    std::vector<std::vector<MutualTerm>> lt_mutual_terms_;
    size_t num_total_ind_ = 0;
    std::vector<uint8_t> ind_is_tree_;
    std::vector<uint32_t> ind_local_idx_;
    mutable std::vector<T> di_lt_buf_;

    // Uncoupled fast path: inv_L_diag_[c] = 1.0 / L_c
    std::vector<T> inv_L_diag_;
    std::vector<uint8_t> is_coupled_chord_;

    // Connected-component decomposition of coupled SPD subsystem:
    //   size == 1       -> folded directly into inv_L_diag_
    //   2 <= size <= 16 -> SmallDenseBlock (pre-inverted once, OpenMP-parallel)
    //   size > 16       -> LargeSparseBlock (SparseCholesky<T>)
    struct SmallDenseBlock {
        std::vector<uint32_t> chords;
        std::vector<T> inv;
    };
    struct LargeSparseBlock {
        std::vector<uint32_t> chords;
        SparseCholesky<T> chol;
        mutable std::vector<T> rhs_buf;
        mutable std::vector<T> sol_buf;
    };
    std::vector<SmallDenseBlock> small_blocks_;
    std::vector<std::unique_ptr<LargeSparseBlock>> large_blocks_;
    size_t coupled_dim_ = 0;
    size_t coupled_nnz_ = 0;

    // Preallocated evaluation scratch buffers
    mutable std::vector<T> chord_flux_buf_;
    mutable std::vector<T> chord_current_buf_;

    // Optional dense W_JJ cache (computed on demand)
    mutable std::vector<T> W_JJ_dense_;

public:
    // Backward-compatible 4-argument build
    bool build(
        const CircuitMultigraph& graph,
        const SpanningTree& tree,
        const JJTable<T>& jj_table,
        const InductorTable<T>& ind_table)
    {
        return build_full(graph, tree, jj_table, ind_table, nullptr, nullptr, nullptr);
    }

    // Full build supporting C, R_T, V/P sources, I sources through L_T, and trapped flux.
    // Returns false if the effective inductance matrix L_tilde is singular or not SPD.
    bool build_full(
        const CircuitMultigraph& graph,
        const SpanningTree& tree,
        const JJTable<T>& jj_table,
        const InductorTable<T>& ind_table,
        const CapacitorTable<T>* cap_table,
        const ResistorTable<T>* res_table,
        const SourceTable<T>* src_table)
    {
        num_jj_ = jj_table.count;
        num_cap_ = cap_table ? cap_table->count : 0;
        num_sources_ = src_table ? src_table->count : 0;

        // Map tree edge IDs to local device indices
        std::unordered_map<int32_t, uint32_t> edge_to_jj;
        std::unordered_map<int32_t, uint32_t> edge_to_cap;
        std::unordered_map<int32_t, uint32_t> edge_to_rt;
        std::unordered_map<int32_t, uint32_t> edge_to_vsrc;
        std::unordered_map<int32_t, uint32_t> edge_to_lt;
        std::vector<size_t> lt_to_ind_idx;

        for (int32_t eid : tree.tree_edges()) {
            const auto& e = graph.edges()[eid];
            uint32_t dev = static_cast<uint32_t>(e.device_table_index);
            switch (e.type) {
                case BranchType::Junction:      edge_to_jj[eid] = dev; break;
                case BranchType::Capacitor:     edge_to_cap[eid] = dev; break;
                case BranchType::VoltageSource: edge_to_vsrc[eid] = dev; break;
                case BranchType::Resistor: {
                    uint32_t rt_idx = static_cast<uint32_t>(edge_to_rt.size());
                    edge_to_rt[eid] = rt_idx;
                    break;
                }
                case BranchType::Inductor: {
                    uint32_t lt_idx = static_cast<uint32_t>(lt_to_ind_idx.size());
                    edge_to_lt[eid] = lt_idx;
                    lt_to_ind_idx.push_back(dev);
                    break;
                }
                default: break;
            }
        }
        num_tree_res_ = edge_to_rt.size();
        num_tree_ind_ = lt_to_ind_idx.size();
        (void)res_table;

        // Collect all chord inductors
        std::vector<size_t> inductor_chord_eids;
        for (int32_t eid : tree.chord_edges()) {
            if (graph.edges()[eid].type == BranchType::Inductor) {
                inductor_chord_eids.push_back(static_cast<size_t>(eid));
            }
        }
        num_ind_chords_ = inductor_chord_eids.size();

        chord_jj_offsets_.clear();
        chord_jj_items_.clear();
        chord_jjs_.assign(num_ind_chords_, {});
        chord_caps_.assign(num_ind_chords_, {});
        chord_tree_res_.assign(num_ind_chords_, {});
        chord_vsources_.assign(num_ind_chords_, {});
        chord_tree_inds_.assign(num_ind_chords_, {});
        jj_chord_offsets_.clear();
        jj_chord_items_.clear();
        jj_chords_.assign(num_jj_, {});
        cap_chords_.assign(num_cap_, {});
        rt_chords_.assign(num_tree_res_, {});
        chord_const_flux_.assign(num_ind_chords_, T(0));
        current_source_flux_terms_.assign(num_sources_, {});
        lt_inductance_.assign(num_tree_ind_, T(0));
        current_source_lt_terms_.assign(num_sources_, {});
        lt_mutual_terms_.assign(num_tree_ind_, {});
        di_lt_buf_.assign(num_tree_ind_, T(0));
        num_total_ind_ = ind_table.count;
        ind_is_tree_.assign(ind_table.count, 0);
        ind_local_idx_.assign(ind_table.count, 0);
        for (uint32_t lt = 0; lt < num_tree_ind_; ++lt) {
            size_t idx = lt_to_ind_idx[lt];
            lt_inductance_[lt] = std::max<T>(ind_table.inductance[idx], T(1e-18));
            ind_is_tree_[idx] = 1;
            ind_local_idx_[idx] = lt;
        }
        inv_L_diag_.assign(num_ind_chords_, T(0));
        is_coupled_chord_.assign(num_ind_chords_, 0);
        small_blocks_.clear();
        large_blocks_.clear();
        coupled_dim_ = 0;
        coupled_nnz_ = 0;
        W_JJ_dense_.clear();

        chord_flux_buf_.assign(num_ind_chords_, T(0));
        chord_current_buf_.assign(num_ind_chords_, T(0));

        // Even when there are no chord inductors, still record L_T <-> I_src and L_T <-> L_T mutual terms
        if (num_ind_chords_ == 0) {
            for (const auto& mp : ind_table.mutual_pairs) {
                if (mp.ind1_idx >= ind_table.count || mp.ind2_idx >= ind_table.count) continue;
                if (ind_is_tree_[mp.ind1_idx]) {
                    lt_mutual_terms_[ind_local_idx_[mp.ind1_idx]].push_back(
                        {ind_is_tree_[mp.ind2_idx], ind_local_idx_[mp.ind2_idx], mp.mutual_val});
                }
                if (ind_is_tree_[mp.ind2_idx]) {
                    lt_mutual_terms_[ind_local_idx_[mp.ind2_idx]].push_back(
                        {ind_is_tree_[mp.ind1_idx], ind_local_idx_[mp.ind1_idx], mp.mutual_val});
                }
            }
            if (src_table && num_tree_ind_ > 0) {
                for (int32_t eid : tree.chord_edges()) {
                    const auto& se = graph.edges()[eid];
                    if (se.type != BranchType::CurrentSource) continue;
                    uint32_t s_idx = static_cast<uint32_t>(se.device_table_index);
                    if (s_idx >= num_sources_) continue;
                    auto path_i = tree.find_tree_path(se.v, se.u, graph.num_nodes());
                    for (const auto& [tree_eid, dir] : path_i) {
                        auto itl = edge_to_lt.find(tree_eid);
                        if (itl != edge_to_lt.end()) {
                            current_source_lt_terms_[s_idx].push_back({itl->second, static_cast<T>(dir)});
                        }
                    }
                }
            }
            return true;
        }

        // Alias local views for readability
        auto& ind_is_tree = ind_is_tree_;
        auto& ind_local_idx = ind_local_idx_;

        // Trace fundamental loops for each chord inductor
        for (size_t col = 0; col < num_ind_chords_; ++col) {
            int32_t chord_eid = static_cast<int32_t>(inductor_chord_eids[col]);
            const auto& chord_edge = graph.edges()[chord_eid];
            size_t ind_idx = static_cast<size_t>(chord_edge.device_table_index);
            ind_is_tree[ind_idx] = 0;
            ind_local_idx[ind_idx] = static_cast<uint32_t>(col);

            T l_val = std::max<T>(ind_table.inductance[ind_idx], T(1e-18));
            inv_L_diag_[col] = T(1) / l_val;
            if (ind_idx < ind_table.initial_flux.size()) {
                chord_const_flux_[col] = ind_table.initial_flux[ind_idx];
            }

            auto path = tree.find_tree_path(chord_edge.u, chord_edge.v, graph.num_nodes());
            for (const auto& [tree_eid, sign] : path) {
                if (auto it = edge_to_jj.find(tree_eid); it != edge_to_jj.end()) {
                    chord_jjs_[col].push_back({it->second, sign});
                    jj_chords_[it->second].push_back({static_cast<uint32_t>(col), sign});
                } else if (auto itc = edge_to_cap.find(tree_eid); itc != edge_to_cap.end()) {
                    chord_caps_[col].push_back({itc->second, sign});
                    cap_chords_[itc->second].push_back({static_cast<uint32_t>(col), sign});
                } else if (auto itr = edge_to_rt.find(tree_eid); itr != edge_to_rt.end()) {
                    chord_tree_res_[col].push_back({itr->second, sign});
                    rt_chords_[itr->second].push_back({static_cast<uint32_t>(col), sign});
                } else if (auto itv = edge_to_vsrc.find(tree_eid); itv != edge_to_vsrc.end()) {
                    chord_vsources_[col].push_back({itv->second, sign});
                } else if (auto itl = edge_to_lt.find(tree_eid); itl != edge_to_lt.end()) {
                    chord_tree_inds_[col].push_back({itl->second, sign});
                    size_t lt_ind_idx = lt_to_ind_idx[itl->second];
                    if (lt_ind_idx < ind_table.initial_flux.size()) {
                        chord_const_flux_[col] -= static_cast<T>(sign) * ind_table.initial_flux[lt_ind_idx];
                    }
                }
            }

            // Any chord whose loop traverses a tree inductor must be solved in the coupled SPD system
            if (!chord_tree_inds_[col].empty()) {
                is_coupled_chord_[col] = 1;
            }
        }

        // Record mutual coupling terms incident on tree inductors for exact V_LT reconstruction
        for (const auto& mp : ind_table.mutual_pairs) {
            if (mp.ind1_idx >= ind_table.count || mp.ind2_idx >= ind_table.count) continue;
            if (ind_is_tree[mp.ind1_idx]) {
                lt_mutual_terms_[ind_local_idx[mp.ind1_idx]].push_back(
                    {ind_is_tree[mp.ind2_idx], ind_local_idx[mp.ind2_idx], mp.mutual_val});
            }
            if (ind_is_tree[mp.ind2_idx]) {
                lt_mutual_terms_[ind_local_idx[mp.ind2_idx]].push_back(
                    {ind_is_tree[mp.ind1_idx], ind_local_idx[mp.ind1_idx], mp.mutual_val});
            }
        }

        // Mark any chord participating in a mutual coupling pair as coupled
        for (const auto& mp : ind_table.mutual_pairs) {
            if (mp.ind1_idx >= ind_table.count || mp.ind2_idx >= ind_table.count) continue;
            if (!ind_is_tree[mp.ind1_idx]) {
                is_coupled_chord_[ind_local_idx[mp.ind1_idx]] = 1;
            } else {
                // Coupled to a tree inductor -> mark all chords traversing that tree inductor
                uint32_t lt = ind_local_idx[mp.ind1_idx];
                for (size_t c = 0; c < num_ind_chords_; ++c) {
                    for (const auto& ref : chord_tree_inds_[c]) {
                        if (ref.idx == lt) is_coupled_chord_[c] = 1;
                    }
                }
            }
            if (!ind_is_tree[mp.ind2_idx]) {
                is_coupled_chord_[ind_local_idx[mp.ind2_idx]] = 1;
            } else {
                uint32_t lt = ind_local_idx[mp.ind2_idx];
                for (size_t c = 0; c < num_ind_chords_; ++c) {
                    for (const auto& ref : chord_tree_inds_[c]) {
                        if (ref.idx == lt) is_coupled_chord_[c] = 1;
                    }
                }
            }
        }

        // Collect all coupled chords into a compact subproblem
        std::vector<uint32_t> coupled_chords;
        std::vector<int32_t> chord_to_coupled(num_ind_chords_, -1);
        for (size_t c = 0; c < num_ind_chords_; ++c) {
            if (is_coupled_chord_[c]) {
                chord_to_coupled[c] = static_cast<int32_t>(coupled_chords.size());
                coupled_chords.push_back(static_cast<uint32_t>(c));
            }
        }

        // Build sparse effective inductance matrix L_tilde = B^T * L_all * B over coupled chords,
        // then decompose into connected components for O(1) / OpenMP-parallel solves.
        if (!coupled_chords.empty()) {
            using Triplet = typename SparseCholesky<T>::Triplet;
            std::vector<Triplet> triplets;

            std::vector<std::vector<std::pair<uint32_t, T>>> lt_to_chords(num_tree_ind_);
            for (uint32_t c : coupled_chords) {
                for (const auto& ref : chord_tree_inds_[c]) {
                    lt_to_chords[ref.idx].push_back({c, -static_cast<T>(ref.sign)});
                }
            }

            // 1. Diagonal self-inductances of coupled chords
            for (size_t i = 0; i < coupled_chords.size(); ++i) {
                uint32_t c = coupled_chords[i];
                size_t ind_idx = static_cast<size_t>(graph.edges()[inductor_chord_eids[c]].device_table_index);
                T l_val = std::max<T>(ind_table.inductance[ind_idx], T(1e-18));
                triplets.push_back({static_cast<int32_t>(i), static_cast<int32_t>(i), l_val});
            }

            // 2. Tree inductor self-inductance contributions: F_{LT, L}^T * L_TT * F_{LT, L}
            for (uint32_t lt = 0; lt < num_tree_ind_; ++lt) {
                T l_lt = std::max<T>(ind_table.inductance[lt_to_ind_idx[lt]], T(1e-18));
                const auto& users = lt_to_chords[lt];
                for (const auto& [c1, b1] : users) {
                    int32_t i1 = chord_to_coupled[c1];
                    for (const auto& [c2, b2] : users) {
                        int32_t i2 = chord_to_coupled[c2];
                        triplets.push_back({i1, i2, b1 * l_lt * b2});
                    }
                }
            }

            // 3. Mutual inductance pairs (chord-chord, tree-chord, tree-tree)
            auto add_ind_entries = [&](size_t ind_idx, std::vector<std::pair<int32_t, T>>& out_entries) {
                if (!ind_is_tree[ind_idx]) {
                    int32_t ci = chord_to_coupled[ind_local_idx[ind_idx]];
                    if (ci >= 0) out_entries.push_back({ci, T(1)});
                } else {
                    uint32_t lt = ind_local_idx[ind_idx];
                    for (const auto& [c, b] : lt_to_chords[lt]) {
                        int32_t ci = chord_to_coupled[c];
                        if (ci >= 0) out_entries.push_back({ci, b});
                    }
                }
            };

            for (const auto& mp : ind_table.mutual_pairs) {
                if (mp.ind1_idx >= ind_table.count || mp.ind2_idx >= ind_table.count) continue;
                std::vector<std::pair<int32_t, T>> e1, e2;
                add_ind_entries(mp.ind1_idx, e1);
                add_ind_entries(mp.ind2_idx, e2);
                for (const auto& [i1, b1] : e1) {
                    for (const auto& [i2, b2] : e2) {
                        T val = b1 * mp.mutual_val * b2;
                        triplets.push_back({i1, i2, val});
                        triplets.push_back({i2, i1, val});
                    }
                }
            }

            // Decompose triplets into connected components via union-find
            const size_t m = coupled_chords.size();
            std::vector<int32_t> comp_parent(m);
            std::iota(comp_parent.begin(), comp_parent.end(), 0);
            auto find_comp = [&](int32_t x) {
                while (comp_parent[x] != x) {
                    comp_parent[x] = comp_parent[comp_parent[x]];
                    x = comp_parent[x];
                }
                return x;
            };
            for (const auto& tr : triplets) {
                if (tr.row != tr.col && tr.val != T(0)) {
                    int32_t ra = find_comp(tr.row);
                    int32_t rb = find_comp(tr.col);
                    if (ra != rb) comp_parent[rb] = ra;
                }
            }

            std::vector<std::vector<int32_t>> comp_nodes(m);
            for (size_t i = 0; i < m; ++i) {
                comp_nodes[find_comp(static_cast<int32_t>(i))].push_back(static_cast<int32_t>(i));
            }
            std::vector<int32_t> local_pos(m, 0);
            std::vector<int32_t> node_to_root(m, 0);
            for (size_t r = 0; r < m; ++r) {
                for (size_t k = 0; k < comp_nodes[r].size(); ++k) {
                    int32_t v = comp_nodes[r][k];
                    node_to_root[v] = static_cast<int32_t>(r);
                    local_pos[v] = static_cast<int32_t>(k);
                }
            }

            std::vector<std::vector<Triplet>> comp_triplets(m);
            for (const auto& tr : triplets) {
                int32_t r = node_to_root[tr.row];
                comp_triplets[r].push_back({local_pos[tr.row], local_pos[tr.col], tr.val});
            }

            for (size_t r = 0; r < m; ++r) {
                const auto& nodes = comp_nodes[r];
                if (nodes.empty()) continue;
                if (nodes.size() == 1) {
                    // Fold scalar effective inductance directly into fast-path inv_L_diag_
                    uint32_t c = coupled_chords[nodes[0]];
                    T sum_diag = T(0);
                    for (const auto& tr : comp_triplets[r]) sum_diag += tr.val;
                    if (!std::isfinite(sum_diag) || sum_diag <= T(1e-30)) {
                        return false;
                    }
                    inv_L_diag_[c] = T(1) / sum_diag;
                    is_coupled_chord_[c] = 0;
                } else if (nodes.size() <= 16) {
                    const int n = static_cast<int>(nodes.size());
                    std::vector<T> mat(static_cast<size_t>(n * n), T(0));
                    for (const auto& tr : comp_triplets[r]) {
                        mat[static_cast<size_t>(tr.row * n + tr.col)] += tr.val;
                    }
                    // Dense Cholesky factorization L * L^T = mat (strictly enforces SPD!)
                    std::vector<T> L(static_cast<size_t>(n * n), T(0));
                    for (int i = 0; i < n; ++i) {
                        for (int j = 0; j <= i; ++j) {
                            T s = T(0.5) * (mat[static_cast<size_t>(i * n + j)] + mat[static_cast<size_t>(j * n + i)]);
                            for (int k = 0; k < j; ++k) {
                                s -= L[static_cast<size_t>(i * n + k)] * L[static_cast<size_t>(j * n + k)];
                            }
                            if (i == j) {
                                if (!std::isfinite(s) || s <= T(1e-30)) {
                                    return false;
                                }
                                L[static_cast<size_t>(i * n + i)] = std::sqrt(s);
                            } else {
                                L[static_cast<size_t>(i * n + j)] = s / L[static_cast<size_t>(j * n + j)];
                            }
                        }
                    }
                    // Invert lower-triangular L -> Linv, then A^{-1} = Linv^T * Linv
                    std::vector<T> Linv(static_cast<size_t>(n * n), T(0));
                    for (int i = 0; i < n; ++i) {
                        Linv[static_cast<size_t>(i * n + i)] = T(1) / L[static_cast<size_t>(i * n + i)];
                        for (int j = i + 1; j < n; ++j) {
                            T s = T(0);
                            for (int k = i; k < j; ++k) {
                                s -= L[static_cast<size_t>(j * n + k)] * Linv[static_cast<size_t>(k * n + i)];
                            }
                            Linv[static_cast<size_t>(j * n + i)] = s / L[static_cast<size_t>(j * n + j)];
                        }
                    }
                    std::vector<T> inv(static_cast<size_t>(n * n), T(0));
                    for (int i = 0; i < n; ++i) {
                        for (int j = 0; j < n; ++j) {
                            T s = T(0);
                            for (int k = std::max(i, j); k < n; ++k) {
                                s += Linv[static_cast<size_t>(k * n + i)] * Linv[static_cast<size_t>(k * n + j)];
                            }
                            inv[static_cast<size_t>(i * n + j)] = s;
                        }
                    }
                    SmallDenseBlock sb;
                    sb.chords.reserve(nodes.size());
                    for (int32_t v : nodes) sb.chords.push_back(coupled_chords[v]);
                    sb.inv = std::move(inv);
                    coupled_dim_ += nodes.size();
                    coupled_nnz_ += nodes.size() * nodes.size();
                    small_blocks_.push_back(std::move(sb));
                } else {
                    auto lb = std::make_unique<LargeSparseBlock>();
                    lb->chords.reserve(nodes.size());
                    for (int32_t v : nodes) lb->chords.push_back(coupled_chords[v]);
                    if (!lb->chol.factorize(nodes.size(), comp_triplets[r])) {
                        return false;
                    }
                    lb->rhs_buf.assign(nodes.size(), T(0));
                    lb->sol_buf.assign(nodes.size(), T(0));
                    coupled_dim_ += nodes.size();
                    coupled_nnz_ += lb->chol.nnz_factor();
                    large_blocks_.push_back(std::move(lb));
                }
            }
        }

        // Precompute flux offsets caused by current sources flowing through tree inductors L_T:
        // I_LT^(src) = sum_s dir_{lt, s} * I_s(t)
        // chord_flux[c] += - B[:, c]^T * L_all * I_LT^(src)
        if (src_table && num_tree_ind_ > 0) {
            std::vector<std::vector<std::pair<uint32_t, T>>> lt_to_chords(num_tree_ind_);
            for (size_t c = 0; c < num_ind_chords_; ++c) {
                for (const auto& ref : chord_tree_inds_[c]) {
                    lt_to_chords[ref.idx].push_back({static_cast<uint32_t>(c), -static_cast<T>(ref.sign)});
                }
            }

            for (int32_t eid : tree.chord_edges()) {
                const auto& se = graph.edges()[eid];
                if (se.type != BranchType::CurrentSource) continue;
                uint32_t s_idx = static_cast<uint32_t>(se.device_table_index);
                if (s_idx >= num_sources_) continue;

                // Current source u->v injects into v and pulls from u; tree path v->u gets +dir*I_s
                auto path_i = tree.find_tree_path(se.v, se.u, graph.num_nodes());
                std::unordered_map<uint32_t, T> chord_accum;

                for (const auto& [tree_eid, dir] : path_i) {
                    auto itl = edge_to_lt.find(tree_eid);
                    if (itl == edge_to_lt.end()) continue;
                    uint32_t lt = itl->second;
                    current_source_lt_terms_[s_idx].push_back({lt, static_cast<T>(dir)});
                    size_t lt_ind_idx = lt_to_ind_idx[lt];
                    T l_lt = std::max<T>(ind_table.inductance[lt_ind_idx], T(1e-18));
                    T i_lt_unit = static_cast<T>(dir);

                    // Self-inductance contribution from L_T
                    for (const auto& [c, b_coeff] : lt_to_chords[lt]) {
                        chord_accum[c] -= b_coeff * l_lt * i_lt_unit;
                    }
                    // Mutual coupling from this L_T to other inductors
                    for (const auto& mp : ind_table.mutual_pairs) {
                        size_t other_ind = SIZE_MAX;
                        if (mp.ind1_idx == lt_ind_idx) other_ind = mp.ind2_idx;
                        else if (mp.ind2_idx == lt_ind_idx) other_ind = mp.ind1_idx;
                        if (other_ind == SIZE_MAX || other_ind >= ind_table.count) continue;

                        if (!ind_is_tree[other_ind]) {
                            uint32_t c_other = ind_local_idx[other_ind];
                            chord_accum[c_other] -= mp.mutual_val * i_lt_unit;
                        } else {
                            uint32_t lt_other = ind_local_idx[other_ind];
                            for (const auto& [c, b_coeff] : lt_to_chords[lt_other]) {
                                chord_accum[c] -= b_coeff * mp.mutual_val * i_lt_unit;
                            }
                        }
                    }
                }

                for (const auto& [c, coeff] : chord_accum) {
                    if (coeff != T(0)) {
                        current_source_flux_terms_[s_idx].push_back({c, coeff});
                    }
                }
            }
        }

        // Flatten chord_jjs_ and jj_chords_ into contiguous CSR arrays
        chord_jj_offsets_.assign(num_ind_chords_ + 1, 0);
        for (size_t c = 0; c < num_ind_chords_; ++c) {
            chord_jj_offsets_[c + 1] = chord_jj_offsets_[c] + static_cast<uint32_t>(chord_jjs_[c].size());
        }
        chord_jj_items_.reserve(chord_jj_offsets_.back());
        for (size_t c = 0; c < num_ind_chords_; ++c) {
            chord_jj_items_.insert(chord_jj_items_.end(), chord_jjs_[c].begin(), chord_jjs_[c].end());
            std::vector<TreeRef>().swap(chord_jjs_[c]);
        }

        jj_chord_offsets_.assign(num_jj_ + 1, 0);
        for (size_t j = 0; j < num_jj_; ++j) {
            jj_chord_offsets_[j + 1] = jj_chord_offsets_[j] + static_cast<uint32_t>(jj_chords_[j].size());
        }
        jj_chord_items_.reserve(jj_chord_offsets_.back());
        for (size_t j = 0; j < num_jj_; ++j) {
            jj_chord_items_.insert(jj_chord_items_.end(), jj_chords_[j].begin(), jj_chords_[j].end());
            std::vector<ChordRef>().swap(jj_chords_[j]);
        }

        return true;
    }

    // Legacy 2-argument evaluation (JJs only, no C/R_T/V/I_b)
    void evaluate_injected_currents(const T* phi_jj, T* out_i_jj) const noexcept {
        evaluate_injected_currents_full(phi_jj, nullptr, nullptr, nullptr, nullptr, out_i_jj, nullptr, nullptr);
    }

    // Full two-stage sparse loop projection:
    //   Stage 1: Phi_L = (Phi0/2pi)*F_JL^T*phi_J + F_CL^T*Phi_C + F_RT,L^T*Phi_RT + F_EL^T*Phi_E + Phi_const + Phi_Ib
    //            I_L   = L_tilde^{-1} * Phi_L   (diagonal O(1) for uncoupled, SparseCholesky for coupled)
    //   Stage 2: I_inj_J  = F_JL * I_L
    //            I_inj_C  = F_CL * I_L
    //            I_inj_RT = F_RT,L * I_L
    void evaluate_injected_currents_full(
        const T* phi_jj,
        const T* phi_cap,
        const T* phi_rt,
        const T* phi_vsrc,
        const T* i_bsrc,
        T* out_i_jj,
        T* out_i_cap,
        T* out_i_rt) const noexcept
    {
        for (size_t i = 0; i < num_jj_; ++i) out_i_jj[i] = T(0);
        if (out_i_cap) {
            for (size_t i = 0; i < num_cap_; ++i) out_i_cap[i] = T(0);
        }
        if (out_i_rt) {
            for (size_t i = 0; i < num_tree_res_; ++i) out_i_rt[i] = T(0);
        }
        if (num_ind_chords_ == 0) return;

        const T scale = constants::PHI0_OVER_TWO_PI;

#if defined(_OPENMP)
        #pragma omp parallel for if(num_ind_chords_ >= 128) schedule(static)
#endif
        for (size_t c = 0; c < num_ind_chords_; ++c) {
            T phase_sum = T(0);
            const uint32_t beg = chord_jj_offsets_[c];
            const uint32_t end = chord_jj_offsets_[c + 1];
            for (uint32_t k = beg; k < end; ++k) {
                const auto& ref = chord_jj_items_[k];
                phase_sum += static_cast<T>(ref.sign) * phi_jj[ref.idx];
            }
            if (phi_cap) {
                for (const auto& ref : chord_caps_[c]) {
                    phase_sum += static_cast<T>(ref.sign) * phi_cap[ref.idx];
                }
            }
            if (phi_rt) {
                for (const auto& ref : chord_tree_res_[c]) {
                    phase_sum += static_cast<T>(ref.sign) * phi_rt[ref.idx];
                }
            }
            T flux = scale * phase_sum + chord_const_flux_[c];

            if (phi_vsrc) {
                for (const auto& ref : chord_vsources_[c]) {
                    flux += static_cast<T>(ref.sign) * phi_vsrc[ref.idx];
                }
            }
            chord_flux_buf_[c] = flux;
        }

        // Apply precomputed flux offsets from current sources traversing tree inductors L_T
        if (i_bsrc) {
            for (size_t s = 0; s < num_sources_; ++s) {
                if (current_source_flux_terms_[s].empty()) continue;
                T i_val = i_bsrc[s];
                for (const auto& term : current_source_flux_terms_[s]) {
                    chord_flux_buf_[term.chord_idx] += term.coeff * i_val;
                }
            }
        }

        // Solve for chord currents I_L
#if defined(_OPENMP)
        #pragma omp parallel for if(num_ind_chords_ >= 128) schedule(static)
#endif
        for (size_t c = 0; c < num_ind_chords_; ++c) {
            if (!is_coupled_chord_[c]) {
                chord_current_buf_[c] = chord_flux_buf_[c] * inv_L_diag_[c];
            }
        }

#if defined(_OPENMP)
        #pragma omp parallel for if(small_blocks_.size() >= 64) schedule(static)
#endif
        for (size_t b = 0; b < small_blocks_.size(); ++b) {
            const auto& sb = small_blocks_[b];
            const int n = static_cast<int>(sb.chords.size());
            for (int i = 0; i < n; ++i) {
                T sum = T(0);
                for (int j = 0; j < n; ++j) {
                    sum += sb.inv[static_cast<size_t>(i * n + j)] * chord_flux_buf_[sb.chords[static_cast<size_t>(j)]];
                }
                chord_current_buf_[sb.chords[static_cast<size_t>(i)]] = sum;
            }
        }

        for (const auto& lb : large_blocks_) {
            if (!lb->chol.is_factorized()) continue;
            const size_t n = lb->chords.size();
            for (size_t i = 0; i < n; ++i) {
                lb->rhs_buf[i] = chord_flux_buf_[lb->chords[i]];
            }
            lb->chol.solve(lb->rhs_buf.data(), lb->sol_buf.data());
            for (size_t i = 0; i < n; ++i) {
                chord_current_buf_[lb->chords[i]] = lb->sol_buf[i];
            }
        }

        // Stage 2: Project chord currents back onto tree branches
#if defined(_OPENMP)
        #pragma omp parallel for if(num_jj_ >= 128) schedule(static)
#endif
        for (size_t j = 0; j < num_jj_; ++j) {
            T sum = T(0);
            const uint32_t beg = jj_chord_offsets_[j];
            const uint32_t end = jj_chord_offsets_[j + 1];
            for (uint32_t k = beg; k < end; ++k) {
                const auto& ref = jj_chord_items_[k];
                sum += static_cast<T>(ref.sign) * chord_current_buf_[ref.chord_idx];
            }
            out_i_jj[j] = sum;
        }

        if (out_i_cap) {
            for (size_t k = 0; k < num_cap_; ++k) {
                T sum = T(0);
                for (const auto& ref : cap_chords_[k]) {
                    sum += static_cast<T>(ref.sign) * chord_current_buf_[ref.chord_idx];
                }
                out_i_cap[k] = sum;
            }
        }

        if (out_i_rt) {
            for (size_t k = 0; k < num_tree_res_; ++k) {
                T sum = T(0);
                for (const auto& ref : rt_chords_[k]) {
                    sum += static_cast<T>(ref.sign) * chord_current_buf_[ref.chord_idx];
                }
                out_i_rt[k] = sum;
            }
        }
    }

    // Reconstruct tree inductor branch voltages V_LT = L_T * dI_LT/dt + sum M * dI_m/dt at committed state
    void evaluate_tree_inductor_voltages(
        const T* v_jj,
        const T* v_cap,
        const T* v_rt,
        const T* v_vsrc,
        const T* di_bsrc_dt,
        T* out_v_lt) const noexcept
    {
        if (num_tree_ind_ == 0) return;
        for (size_t lt = 0; lt < num_tree_ind_; ++lt) {
            out_v_lt[lt] = T(0);
            di_lt_buf_[lt] = T(0);
        }

        if (num_ind_chords_ > 0) {
            for (size_t c = 0; c < num_ind_chords_; ++c) {
                T v_sum = T(0);
                const uint32_t beg = chord_jj_offsets_[c];
                const uint32_t end = chord_jj_offsets_[c + 1];
                for (uint32_t k = beg; k < end; ++k) {
                    const auto& ref = chord_jj_items_[k];
                    v_sum += static_cast<T>(ref.sign) * v_jj[ref.idx];
                }
                if (v_cap) {
                    for (const auto& ref : chord_caps_[c]) v_sum += static_cast<T>(ref.sign) * v_cap[ref.idx];
                }
                if (v_rt) {
                    for (const auto& ref : chord_tree_res_[c]) v_sum += static_cast<T>(ref.sign) * v_rt[ref.idx];
                }
                if (v_vsrc) {
                    for (const auto& ref : chord_vsources_[c]) v_sum += static_cast<T>(ref.sign) * v_vsrc[ref.idx];
                }
                chord_flux_buf_[c] = v_sum;
            }
            if (di_bsrc_dt) {
                for (size_t s = 0; s < num_sources_; ++s) {
                    if (current_source_flux_terms_[s].empty()) continue;
                    T di_val = di_bsrc_dt[s];
                    for (const auto& term : current_source_flux_terms_[s]) {
                        chord_flux_buf_[term.chord_idx] += term.coeff * di_val;
                    }
                }
            }
            for (size_t c = 0; c < num_ind_chords_; ++c) {
                if (!is_coupled_chord_[c]) {
                    chord_current_buf_[c] = chord_flux_buf_[c] * inv_L_diag_[c];
                }
            }
            for (size_t b = 0; b < small_blocks_.size(); ++b) {
                const auto& sb = small_blocks_[b];
                const int n = static_cast<int>(sb.chords.size());
                for (int i = 0; i < n; ++i) {
                    T sum = T(0);
                    for (int j = 0; j < n; ++j) {
                        sum += sb.inv[static_cast<size_t>(i * n + j)] * chord_flux_buf_[sb.chords[static_cast<size_t>(j)]];
                    }
                    chord_current_buf_[sb.chords[static_cast<size_t>(i)]] = sum;
                }
            }
            for (const auto& lb : large_blocks_) {
                if (!lb->chol.is_factorized()) continue;
                const size_t n = lb->chords.size();
                for (size_t i = 0; i < n; ++i) lb->rhs_buf[i] = chord_flux_buf_[lb->chords[i]];
                lb->chol.solve(lb->rhs_buf.data(), lb->sol_buf.data());
                for (size_t i = 0; i < n; ++i) chord_current_buf_[lb->chords[i]] = lb->sol_buf[i];
            }

            // dI_LT/dt = -F_{LT, L} * dI_L/dt + D_{T, I} * dI_b/dt
            for (size_t c = 0; c < num_ind_chords_; ++c) {
                T di_l = chord_current_buf_[c];
                for (const auto& ref : chord_tree_inds_[c]) {
                    di_lt_buf_[ref.idx] -= static_cast<T>(ref.sign) * di_l;
                }
            }
        }

        if (di_bsrc_dt) {
            for (size_t s = 0; s < num_sources_; ++s) {
                for (const auto& term : current_source_lt_terms_[s]) {
                    di_lt_buf_[term.lt_idx] += term.dir * di_bsrc_dt[s];
                }
            }
        }

        // V_LT = L_T * dI_LT/dt + sum_m M_{LT, m} * dI_m/dt (including mutual coupling to chords & tree inductors)
        for (size_t lt = 0; lt < num_tree_ind_; ++lt) {
            T v = lt_inductance_[lt] * di_lt_buf_[lt];
            for (const auto& mt : lt_mutual_terms_[lt]) {
                T di_other = mt.other_is_tree ? di_lt_buf_[mt.other_local_idx]
                                              : chord_current_buf_[mt.other_local_idx];
                v += mt.mutual_val * di_other;
            }
            out_v_lt[lt] = v;
        }
    }

    // Extract branch currents I_L[k] for all inductors (both chords and tree inductors)
    // Assumes evaluate_injected_currents_full() was just invoked with the same state and i_bsrc.
    void extract_all_inductor_currents(const T* i_bsrc, std::vector<T>& out_i_ind) const noexcept {
        out_i_ind.assign(num_total_ind_, T(0));
        if (num_total_ind_ == 0) return;

        for (size_t lt = 0; lt < num_tree_ind_; ++lt) di_lt_buf_[lt] = T(0);
        for (size_t c = 0; c < num_ind_chords_; ++c) {
            T i_l = chord_current_buf_[c];
            for (const auto& ref : chord_tree_inds_[c]) {
                di_lt_buf_[ref.idx] -= static_cast<T>(ref.sign) * i_l;
            }
        }
        if (i_bsrc) {
            for (size_t s = 0; s < num_sources_; ++s) {
                for (const auto& term : current_source_lt_terms_[s]) {
                    di_lt_buf_[term.lt_idx] += term.dir * i_bsrc[s];
                }
            }
        }
        for (size_t k = 0; k < num_total_ind_; ++k) {
            out_i_ind[k] = ind_is_tree_[k] ? di_lt_buf_[ind_local_idx_[k]]
                                           : chord_current_buf_[ind_local_idx_[k]];
        }
    }

    [[nodiscard]] size_t num_jj() const noexcept { return num_jj_; }
    [[nodiscard]] size_t num_cap() const noexcept { return num_cap_; }
    [[nodiscard]] size_t num_tree_res() const noexcept { return num_tree_res_; }
    [[nodiscard]] size_t num_tree_ind() const noexcept { return num_tree_ind_; }
    [[nodiscard]] size_t num_ind_chords() const noexcept { return num_ind_chords_; }
    [[nodiscard]] size_t coupled_dim() const noexcept { return coupled_dim_; }
    [[nodiscard]] size_t coupled_nnz() const noexcept { return coupled_nnz_; }
    [[nodiscard]] static constexpr std::string_view cholesky_backend() noexcept {
        return SparseCholesky<T>::backend_name();
    }

    // Lazy dense projection tensor accessor (uncoupled chords only, for verification)
    [[nodiscard]] const std::vector<T>& W_JJ() const noexcept {
        if (W_JJ_dense_.empty() && num_jj_ > 0) {
            W_JJ_dense_.assign(num_jj_ * num_jj_, T(0));
            for (size_t c = 0; c < num_ind_chords_; ++c) {
                if (is_coupled_chord_[c]) continue;
                T inv_L = inv_L_diag_[c];
                const uint32_t beg = chord_jj_offsets_[c];
                const uint32_t end = chord_jj_offsets_[c + 1];
                for (uint32_t k1 = beg; k1 < end; ++k1) {
                    const auto& j1 = chord_jj_items_[k1];
                    for (uint32_t k2 = beg; k2 < end; ++k2) {
                        const auto& j2 = chord_jj_items_[k2];
                        W_JJ_dense_[j1.idx * num_jj_ + j2.idx] += static_cast<T>(j1.sign * j2.sign) * inv_L;
                    }
                }
            }
        }
        return W_JJ_dense_;
    }
};

} // namespace fluxspice
