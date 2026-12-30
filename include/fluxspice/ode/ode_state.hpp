// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include "fluxspice/core/constants.hpp"
#include "fluxspice/devices/jj_table.hpp"
#include "fluxspice/devices/capacitor_table.hpp"
#include "fluxspice/devices/resistor_table.hpp"
#include "fluxspice/devices/transmission_line_table.hpp"
#include "fluxspice/devices/source_table.hpp"
#include "fluxspice/graph/loop_projection.hpp"
#include "fluxspice/graph/sparse_cholesky.hpp"
#include <vector>
#include <unordered_map>
#include <algorithm>

namespace fluxspice {

template <typename T = double>
class ODEStateEvaluator {
private:
    struct SourceCoupling {
        size_t source_idx;
        T sign;
    };

    struct TreeBranchRef {
        uint32_t idx;
        int32_t sign;
    };

    struct ChordResistor {
        size_t res_idx = 0;
        T conductance = T(0);
        bool noiseless = false;
        std::vector<TreeBranchRef> jjs;
        std::vector<TreeBranchRef> caps;
        std::vector<TreeBranchRef> rts;
        std::vector<TreeBranchRef> vsrcs;
    };

    struct TxPortBinding {
        size_t tx_idx;
        int port_id; // 1 or 2
        T inv_z0;
        std::vector<TreeBranchRef> jjs;
        std::vector<TreeBranchRef> caps;
        std::vector<TreeBranchRef> rts;
        std::vector<TreeBranchRef> vsrcs;
    };

    const JJTable<T>& jj_;
    const SourceTable<T>& sources_;
    const LoopProjectionEngine<T>& proj_;
    const CapacitorTable<T>* cap_ = nullptr;
    const ResistorTable<T>* res_ = nullptr;
    const TransmissionLineTable<T>* tx_ = nullptr;

    size_t num_jj_ = 0;
    size_t num_cap_ = 0;
    size_t num_rt_ = 0;

    // Tree resistors & parallel shunt conductance fast-path
    std::vector<size_t> rt_res_indices_;
    std::vector<uint8_t> rt_noiseless_;
    std::vector<T> rt_conductance_;
    std::vector<ChordResistor> chord_resistors_;
    std::vector<T> jj_shunt_g_;
    std::vector<T> cap_shunt_g_;
    std::vector<T> jj_shunt_noise_g_;
    std::vector<T> cap_shunt_noise_g_;
    SparseCholesky<T> rt_chol_;

    // Current source couplings to tree elements (CSR-flattened for JJs)
    std::vector<uint32_t> jj_src_offsets_;
    std::vector<SourceCoupling> jj_src_items_;
    std::vector<std::vector<SourceCoupling>> jj_sources_;
    std::vector<std::vector<SourceCoupling>> cap_sources_;
    std::vector<std::vector<SourceCoupling>> rt_sources_;

    // Transmission line port bindings (2 per T-line)
    std::vector<TxPortBinding> tx_ports_;

    // BFS order from ground for nodal voltage reconstruction: (node, parent, tree_eid, dir_parent_to_node)
    struct NodeBfsStep {
        NodeId node;
        NodeId parent;
        BranchType branch_type;
        uint32_t local_idx; // jj_idx, cap_idx, rt_idx, or src_idx
        int32_t dir;
    };
    std::vector<NodeBfsStep> node_bfs_order_;
    size_t num_nodes_ = 0;

    // Preallocated scratch buffers for allocation-free RHS evaluations
    mutable std::vector<T> vsrc_v_buf_;
    mutable std::vector<T> vsrc_phi_buf_;
    mutable std::vector<T> isrc_val_buf_;
    mutable std::vector<T> loop_jj_buf_;
    mutable std::vector<T> loop_cap_buf_;
    mutable std::vector<T> loop_rt_buf_;
    mutable std::vector<T> ext_jj_buf_;
    mutable std::vector<T> ext_cap_buf_;
    mutable std::vector<T> ext_rt_buf_;
    mutable std::vector<T> res_jj_buf_;
    mutable std::vector<T> res_cap_buf_;
    mutable std::vector<T> rt_rhs_buf_;
    mutable std::vector<T> v_rt_buf_;
    mutable std::vector<T> chord_res_v0_buf_;
    mutable std::vector<T> tx_ihist1_buf_;
    mutable std::vector<T> tx_ihist2_buf_;
    mutable std::vector<T> disrc_dt_buf_;
    mutable std::vector<T> v_lt_buf_;
    mutable std::vector<T> jj_noise_curr_buf_;
    mutable std::vector<T> cap_noise_curr_buf_;
    mutable std::vector<T> rt_noise_curr_buf_;
    bool has_bfs_tree_ind_ = false;

    void bind_path(
        const std::vector<std::pair<int32_t, int32_t>>& path,
        const std::unordered_map<int32_t, uint32_t>& edge_to_jj,
        const std::unordered_map<int32_t, uint32_t>& edge_to_cap,
        const std::unordered_map<int32_t, uint32_t>& edge_to_rt,
        const std::unordered_map<int32_t, uint32_t>& edge_to_vsrc,
        std::vector<TreeBranchRef>& jjs,
        std::vector<TreeBranchRef>& caps,
        std::vector<TreeBranchRef>& rts,
        std::vector<TreeBranchRef>& vsrcs) const
    {
        for (const auto& [tree_eid, dir] : path) {
            if (auto it = edge_to_jj.find(tree_eid); it != edge_to_jj.end()) {
                jjs.push_back({it->second, dir});
            } else if (auto itc = edge_to_cap.find(tree_eid); itc != edge_to_cap.end()) {
                caps.push_back({itc->second, dir});
            } else if (auto itr = edge_to_rt.find(tree_eid); itr != edge_to_rt.end()) {
                rts.push_back({itr->second, dir});
            } else if (auto itv = edge_to_vsrc.find(tree_eid); itv != edge_to_vsrc.end()) {
                vsrcs.push_back({itv->second, dir});
            }
        }
    }

public:
    ODEStateEvaluator(
        const JJTable<T>& jj,
        const SourceTable<T>& sources,
        const LoopProjectionEngine<T>& proj,
        const CircuitMultigraph* graph = nullptr,
        const SpanningTree* tree = nullptr,
        const CapacitorTable<T>* cap = nullptr,
        const ResistorTable<T>* res = nullptr,
        const TransmissionLineTable<T>* tx = nullptr)
        : jj_(jj), sources_(sources), proj_(proj), cap_(cap), res_(res), tx_(tx)
    {
        num_jj_ = jj_.count;
        num_cap_ = cap_ ? cap_->count : 0;

        jj_sources_.assign(num_jj_, {});
        cap_sources_.assign(num_cap_, {});
        jj_shunt_g_.assign(num_jj_, T(0));
        cap_shunt_g_.assign(num_cap_, T(0));
        jj_shunt_noise_g_.assign(num_jj_, T(0));
        cap_shunt_noise_g_.assign(num_cap_, T(0));

        std::unordered_map<int32_t, uint32_t> edge_to_jj;
        std::unordered_map<int32_t, uint32_t> edge_to_cap;
        std::unordered_map<int32_t, uint32_t> edge_to_rt;
        std::unordered_map<int32_t, uint32_t> edge_to_vsrc;

        if (graph && tree) {
            for (int32_t eid : tree->tree_edges()) {
                const auto& e = graph->edges()[eid];
                uint32_t dev = static_cast<uint32_t>(e.device_table_index);
                switch (e.type) {
                    case BranchType::Junction:      edge_to_jj[eid] = dev; break;
                    case BranchType::Capacitor:     edge_to_cap[eid] = dev; break;
                    case BranchType::VoltageSource: edge_to_vsrc[eid] = dev; break;
                    case BranchType::Resistor: {
                        uint32_t rt_idx = static_cast<uint32_t>(rt_res_indices_.size());
                        edge_to_rt[eid] = rt_idx;
                        rt_res_indices_.push_back(static_cast<size_t>(dev));
                        bool nl = e.is_fictitious ||
                                  (res_ && static_cast<size_t>(dev) < res_->is_noiseless.size() && res_->is_noiseless[static_cast<size_t>(dev)] != 0);
                        rt_noiseless_.push_back(nl ? 1 : 0);
                        rt_conductance_.push_back((res_ && static_cast<size_t>(dev) < res_->conductance.size()) ? res_->conductance[static_cast<size_t>(dev)] : T(0));
                        break;
                    }
                    default: break;
                }
            }
            num_rt_ = rt_res_indices_.size();
            rt_sources_.assign(num_rt_, {});

            // Bind current sources
            for (size_t s = 0; s < sources_.count; ++s) {
                if (sources_.source_kind[s] == 'I') {
                    NodeId u = sources_.node_pos[s];
                    NodeId v = sources_.node_neg[s];
                    auto path = tree->find_tree_path(v, u, graph->num_nodes());
                    for (const auto& [tree_eid, dir] : path) {
                        if (auto it = edge_to_jj.find(tree_eid); it != edge_to_jj.end()) {
                            jj_sources_[it->second].push_back({s, static_cast<T>(dir)});
                        } else if (auto itc = edge_to_cap.find(tree_eid); itc != edge_to_cap.end()) {
                            cap_sources_[itc->second].push_back({s, static_cast<T>(dir)});
                        } else if (auto itr = edge_to_rt.find(tree_eid); itr != edge_to_rt.end()) {
                            rt_sources_[itr->second].push_back({s, static_cast<T>(dir)});
                        }
                    }
                }
            }

            // Bind chord resistors & build tree-resistor effective conductance matrix G_T_eff
            if (res_) {
                for (int32_t eid : tree->chord_edges()) {
                    const auto& e = graph->edges()[eid];
                    if (e.type != BranchType::Resistor) continue;
                    size_t r_idx = static_cast<size_t>(e.device_table_index);
                    if (r_idx >= res_->count) continue;
                    T g_val = res_->conductance[r_idx];
                    if (g_val <= T(0)) continue;

                    const bool is_nl = e.is_fictitious ||
                                       (r_idx < res_->is_noiseless.size() && res_->is_noiseless[r_idx] != 0);
                    ChordResistor cr;
                    cr.res_idx = r_idx;
                    cr.conductance = g_val;
                    cr.noiseless = is_nl;
                    auto path = tree->find_tree_path(e.u, e.v, graph->num_nodes());
                    bind_path(path, edge_to_jj, edge_to_cap, edge_to_rt, edge_to_vsrc,
                              cr.jjs, cr.caps, cr.rts, cr.vsrcs);
                    if (cr.jjs.size() == 1 && cr.caps.empty() && cr.rts.empty() && cr.vsrcs.empty()) {
                        jj_shunt_g_[cr.jjs[0].idx] += g_val;
                        if (!is_nl) jj_shunt_noise_g_[cr.jjs[0].idx] += g_val;
                    } else if (cr.caps.size() == 1 && cr.jjs.empty() && cr.rts.empty() && cr.vsrcs.empty()) {
                        cap_shunt_g_[cr.caps[0].idx] += g_val;
                        if (!is_nl) cap_shunt_noise_g_[cr.caps[0].idx] += g_val;
                    } else {
                        chord_resistors_.push_back(std::move(cr));
                    }
                }

                if (num_rt_ > 0) {
                    using Triplet = typename SparseCholesky<T>::Triplet;
                    std::vector<Triplet> triplets;
                    for (size_t rt = 0; rt < num_rt_; ++rt) {
                        T g_rt = res_->conductance[rt_res_indices_[rt]];
                        triplets.push_back({static_cast<int32_t>(rt), static_cast<int32_t>(rt), std::max<T>(g_rt, T(1e-18))});
                    }
                    for (const auto& cr : chord_resistors_) {
                        for (const auto& a : cr.rts) {
                            for (const auto& b : cr.rts) {
                                triplets.push_back({
                                    static_cast<int32_t>(a.idx),
                                    static_cast<int32_t>(b.idx),
                                    cr.conductance * static_cast<T>(a.sign * b.sign)
                                });
                            }
                        }
                    }
                    rt_chol_.factorize(num_rt_, triplets);
                }
            }

            // Bind transmission line Norton ports
            if (tx_) {
                for (size_t k = 0; k < tx_->count; ++k) {
                    T inv_z0 = (tx_->z0[k] > T(0)) ? T(1) / tx_->z0[k] : T(0);
                    TxPortBinding p1;
                    p1.tx_idx = k;
                    p1.port_id = 1;
                    p1.inv_z0 = inv_z0;
                    bind_path(tree->find_tree_path(tx_->pos1[k], tx_->neg1[k], graph->num_nodes()),
                              edge_to_jj, edge_to_cap, edge_to_rt, edge_to_vsrc,
                              p1.jjs, p1.caps, p1.rts, p1.vsrcs);
                    tx_ports_.push_back(std::move(p1));

                    TxPortBinding p2;
                    p2.tx_idx = k;
                    p2.port_id = 2;
                    p2.inv_z0 = inv_z0;
                    bind_path(tree->find_tree_path(tx_->pos2[k], tx_->neg2[k], graph->num_nodes()),
                              edge_to_jj, edge_to_cap, edge_to_rt, edge_to_vsrc,
                              p2.jjs, p2.caps, p2.rts, p2.vsrcs);
                    tx_ports_.push_back(std::move(p2));
                }
            }

            std::unordered_map<int32_t, uint32_t> edge_to_lt;
            for (int32_t eid : tree->tree_edges()) {
                const auto& e = graph->edges()[eid];
                if (e.type == BranchType::Inductor) {
                    uint32_t lt_idx = static_cast<uint32_t>(edge_to_lt.size());
                    edge_to_lt[eid] = lt_idx;
                }
            }

            // Precompute BFS traversal from GROUND_NODE (0) for O(V) nodal voltage reconstruction
            num_nodes_ = graph->num_nodes();
            if (num_nodes_ > 0 && tree->tree_adj().size() == num_nodes_) {
                std::vector<uint8_t> visited(num_nodes_, 0);
                std::vector<NodeId> q;
                q.reserve(num_nodes_);
                visited[GROUND_NODE] = 1;
                q.push_back(GROUND_NODE);
                for (size_t head = 0; head < q.size(); ++head) {
                    NodeId u = q[head];
                    for (const auto& adj : tree->tree_adj()[u]) {
                        if (adj.target_node < 0 || static_cast<size_t>(adj.target_node) >= num_nodes_) continue;
                        if (visited[adj.target_node]) continue;
                        visited[adj.target_node] = 1;
                        q.push_back(adj.target_node);
                        const auto& e = graph->edges()[adj.edge_id];
                        uint32_t local_idx = static_cast<uint32_t>(e.device_table_index);
                        if (e.type == BranchType::Resistor) {
                            auto itr = edge_to_rt.find(adj.edge_id);
                            local_idx = (itr != edge_to_rt.end()) ? itr->second : 0u;
                        } else if (e.type == BranchType::Inductor) {
                            auto itl = edge_to_lt.find(adj.edge_id);
                            local_idx = (itl != edge_to_lt.end()) ? itl->second : 0u;
                            has_bfs_tree_ind_ = true;
                        }
                        node_bfs_order_.push_back({adj.target_node, u, e.type, local_idx, adj.direction});
                    }
                }
            }
        } else {
            // Direct terminal matching fallback
            for (size_t i = 0; i < num_jj_; ++i) {
                for (size_t s = 0; s < sources_.count; ++s) {
                    if (sources_.source_kind[s] == 'I') {
                        if (sources_.node_neg[s] == jj_.node_pos[i] && sources_.node_pos[s] == jj_.node_neg[i]) {
                            jj_sources_[i].push_back({s, T(1)});
                        } else if (sources_.node_pos[s] == jj_.node_pos[i] && sources_.node_neg[s] == jj_.node_neg[i]) {
                            jj_sources_[i].push_back({s, T(-1)});
                        }
                    }
                }
            }
        }

        vsrc_v_buf_.assign(sources_.count, T(0));
        vsrc_phi_buf_.assign(sources_.count, T(0));
        isrc_val_buf_.assign(sources_.count, T(0));
        loop_jj_buf_.assign(num_jj_, T(0));
        loop_cap_buf_.assign(num_cap_, T(0));
        loop_rt_buf_.assign(num_rt_, T(0));
        ext_jj_buf_.assign(num_jj_, T(0));
        ext_cap_buf_.assign(num_cap_, T(0));
        ext_rt_buf_.assign(num_rt_, T(0));
        res_jj_buf_.assign(num_jj_, T(0));
        res_cap_buf_.assign(num_cap_, T(0));
        rt_rhs_buf_.assign(num_rt_, T(0));
        v_rt_buf_.assign(num_rt_, T(0));
        chord_res_v0_buf_.assign(chord_resistors_.size(), T(0));
        if (tx_) {
            tx_ihist1_buf_.assign(tx_->count, T(0));
            tx_ihist2_buf_.assign(tx_->count, T(0));
        }
        disrc_dt_buf_.assign(sources_.count, T(0));
        v_lt_buf_.assign(proj_.num_tree_ind(), T(0));

        jj_noise_curr_buf_.assign(num_jj_, T(0));
        cap_noise_curr_buf_.assign(num_cap_, T(0));
        rt_noise_curr_buf_.assign(num_rt_, T(0));

        // Flatten jj_sources_ into CSR
        jj_src_offsets_.assign(num_jj_ + 1, 0);
        for (size_t j = 0; j < num_jj_; ++j) {
            jj_src_offsets_[j + 1] = jj_src_offsets_[j] + static_cast<uint32_t>(jj_sources_[j].size());
        }
        jj_src_items_.reserve(jj_src_offsets_.back());
        for (size_t j = 0; j < num_jj_; ++j) {
            jj_src_items_.insert(jj_src_items_.end(), jj_sources_[j].begin(), jj_sources_[j].end());
            std::vector<SourceCoupling>().swap(jj_sources_[j]);
        }
    }

    [[nodiscard]] size_t state_dimension() const noexcept {
        return num_jj_ * 2 + num_cap_ * 2 + num_rt_;
    }

    [[nodiscard]] size_t num_jj() const noexcept { return num_jj_; }
    [[nodiscard]] size_t num_cap() const noexcept { return num_cap_; }
    [[nodiscard]] size_t num_rt() const noexcept { return num_rt_; }

    // Draw piecewise-constant Gaussian white thermal noise currents for step dt_step:
    //   <I_th(t) I_th(t')> = 2 k_B T G_eff delta(t - t')  =>  sigma_I = sqrt(2 k_B T G_eff / dt_step)
    // Covers:
    //   1) JJ dynamic quasiparticle conductance G_qp(V_j) + physical parallel shunts (excludes lossless T-lines)
    //   2) Capacitor physical parallel shunts (excludes lossless T-lines)
    //   3) All general physical chord resistors projected along their fundamental loops
    //   4) All physical tree resistors R_T
    void sample_step_noise(T temp_k, T dt_step, uint64_t& rng_state, const T* y_curr = nullptr) const noexcept {
        std::fill(jj_noise_curr_buf_.begin(), jj_noise_curr_buf_.end(), T(0));
        std::fill(cap_noise_curr_buf_.begin(), cap_noise_curr_buf_.end(), T(0));
        std::fill(rt_noise_curr_buf_.begin(), rt_noise_curr_buf_.end(), T(0));
        if (temp_k <= T(0) || dt_step <= T(0)) {
            return;
        }
        auto next_uniform01 = [&rng_state]() noexcept -> double {
            rng_state += 0x9E3779B97F4A7C15ULL;
            uint64_t z = rng_state;
            z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
            z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
            z ^= (z >> 31);
            // Convert 53-bit integer to open interval (0, 1]
            return (static_cast<double>(z >> 11) + 0.5) * (1.0 / 9007199254740992.0);
        };
        bool has_spare = false;
        double spare_z = 0.0;
        auto draw_normal = [&]() noexcept -> double {
            if (has_spare) {
                has_spare = false;
                return spare_z;
            }
            double u1 = std::max(next_uniform01(), 1e-15);
            double u2 = next_uniform01();
            double r = std::sqrt(-2.0 * std::log(u1));
            double theta = constants::TWO_PI * u2;
            spare_z = r * std::sin(theta);
            has_spare = true;
            return r * std::cos(theta);
        };

        const T pre = (T(2) * static_cast<T>(constants::BOLTZMANN) * temp_k) / dt_step;
        const T* v_jj_curr = (y_curr != nullptr) ? (y_curr + num_jj_) : nullptr;

        // 1. JJ dynamic quasiparticle conductance G_qp(V_j) + physical single-JJ parallel shunts
        for (size_t i = 0; i < num_jj_; ++i) {
            T v_j = (v_jj_curr != nullptr) ? v_jj_curr[i] : T(0);
            T g_eff = jj_.evaluate_gqp(i, v_j) + jj_shunt_noise_g_[i];
            if (g_eff > T(0)) {
                jj_noise_curr_buf_[i] += static_cast<T>(draw_normal()) * std::sqrt(pre * g_eff);
            }
        }

        // 2. Physical single-capacitor parallel shunts
        for (size_t c = 0; c < num_cap_; ++c) {
            if (cap_shunt_noise_g_[c] > T(0)) {
                cap_noise_curr_buf_[c] += static_cast<T>(draw_normal()) * std::sqrt(pre * cap_shunt_noise_g_[c]);
            }
        }

        // 3. General physical chord resistors (projected with correlated KCL signs along fundamental loop)
        for (const auto& cr : chord_resistors_) {
            if (cr.noiseless || cr.conductance <= T(0)) continue;
            T i_n = static_cast<T>(draw_normal()) * std::sqrt(pre * cr.conductance);
            for (const auto& ref : cr.jjs) jj_noise_curr_buf_[ref.idx] += static_cast<T>(ref.sign) * i_n;
            for (const auto& ref : cr.caps) cap_noise_curr_buf_[ref.idx] += static_cast<T>(ref.sign) * i_n;
            for (const auto& ref : cr.rts) rt_noise_curr_buf_[ref.idx] += static_cast<T>(ref.sign) * i_n;
        }

        // 4. Physical tree resistors R_T
        for (size_t rt = 0; rt < num_rt_; ++rt) {
            if (rt_noiseless_[rt] || rt_conductance_[rt] <= T(0)) continue;
            rt_noise_curr_buf_[rt] += static_cast<T>(draw_normal()) * std::sqrt(pre * rt_conductance_[rt]);
        }
    }

    void rescale_step_noise(T dt_old, T dt_new) const noexcept {
        if (dt_old <= T(0) || dt_new <= T(0)) return;
        const T s = std::sqrt(dt_old / dt_new);
        for (size_t i = 0; i < num_jj_; ++i) jj_noise_curr_buf_[i] *= s;
        for (size_t c = 0; c < num_cap_; ++c) cap_noise_curr_buf_[c] *= s;
        for (size_t rt = 0; rt < num_rt_; ++rt) rt_noise_curr_buf_[rt] *= s;
    }

    // Evaluates dy/dt = f(t, y)
    // y layout:
    //   [0 .. N_J-1]                      = phi_J [rad]
    //   [N_J .. 2*N_J-1]                  = v_J   [V]
    //   [2*N_J .. 2*N_J+N_C-1]            = phi_C [rad] (= 2pi/Phi0 * int V_C dt)
    //   [2*N_J+N_C .. 2*N_J+2*N_C-1]      = v_C   [V]
    //   [2*N_J+2*N_C .. 2*N_J+2*N_C+N_RT-1] = phi_RT [rad] (= 2pi/Phi0 * int V_RT dt)
    void evaluate_rhs(T t, const T* __restrict__ y, T* __restrict__ dydt) const noexcept {
        if (state_dimension() == 0) return;

        const T* phi_jj = y;
        const T* v_jj = y + num_jj_;
        const T* phi_cap = (num_cap_ > 0) ? (y + 2 * num_jj_) : nullptr;
        const T* v_cap = (num_cap_ > 0) ? (y + 2 * num_jj_ + num_cap_) : nullptr;
        const T* phi_rt = (num_rt_ > 0) ? (y + 2 * num_jj_ + 2 * num_cap_) : nullptr;

        T* dphi_jj_dt = dydt;
        T* dv_jj_dt = dydt + num_jj_;
        T* dphi_cap_dt = (num_cap_ > 0) ? (dydt + 2 * num_jj_) : nullptr;
        T* dv_cap_dt = (num_cap_ > 0) ? (dydt + 2 * num_jj_ + num_cap_) : nullptr;
        T* dphi_rt_dt = (num_rt_ > 0) ? (dydt + 2 * num_jj_ + 2 * num_cap_) : nullptr;

        // 1. Evaluate independent V, P (phase), and I sources
#if defined(_OPENMP)
        #pragma omp parallel for if(sources_.count >= 512) schedule(static)
#endif
        for (size_t s = 0; s < sources_.count; ++s) {
            if (sources_.source_kind[s] == 'V') {
                vsrc_v_buf_[s] = sources_.waveforms[s].evaluate(t);
                vsrc_phi_buf_[s] = sources_.waveforms[s].integrate_flux(t);
            } else if (sources_.source_kind[s] == 'P') {
                vsrc_phi_buf_[s] = static_cast<T>(constants::PHI0_OVER_TWO_PI) * sources_.waveforms[s].evaluate(t);
                vsrc_v_buf_[s] = static_cast<T>(constants::PHI0_OVER_TWO_PI) * sources_.waveforms[s].evaluate_derivative(t);
            } else if (sources_.source_kind[s] == 'I') {
                isrc_val_buf_[s] = sources_.waveforms[s].evaluate(t);
            }
        }

        // 2. Evaluate inductive chord loop currents projected onto J, C, R_T
        proj_.evaluate_injected_currents_full(
            phi_jj, phi_cap, phi_rt,
            sources_.count > 0 ? vsrc_phi_buf_.data() : nullptr,
            sources_.count > 0 ? isrc_val_buf_.data() : nullptr,
            loop_jj_buf_.data(),
            num_cap_ > 0 ? loop_cap_buf_.data() : nullptr,
            num_rt_ > 0 ? loop_rt_buf_.data() : nullptr
        );

        // 3. Accumulate external current injections (I sources + Transmission line Norton history)
#if defined(_OPENMP)
        #pragma omp parallel for if(num_jj_ >= 256) schedule(static)
#endif
        for (size_t j = 0; j < num_jj_; ++j) {
            T acc = T(0);
            const uint32_t beg = jj_src_offsets_[j];
            const uint32_t end = jj_src_offsets_[j + 1];
            for (uint32_t k = beg; k < end; ++k) {
                const auto& sc = jj_src_items_[k];
                acc += sc.sign * isrc_val_buf_[sc.source_idx];
            }
            ext_jj_buf_[j] = acc;
        }
        std::fill(ext_cap_buf_.begin(), ext_cap_buf_.end(), T(0));
        std::fill(ext_rt_buf_.begin(), ext_rt_buf_.end(), T(0));
        for (size_t c = 0; c < num_cap_; ++c) {
            T acc = T(0);
            for (const auto& sc : cap_sources_[c]) {
                acc += sc.sign * isrc_val_buf_[sc.source_idx];
            }
            ext_cap_buf_[c] = acc;
        }
        for (size_t rt = 0; rt < num_rt_; ++rt) {
            T acc = T(0);
            for (const auto& sc : rt_sources_[rt]) {
                acc += sc.sign * isrc_val_buf_[sc.source_idx];
            }
            ext_rt_buf_[rt] = acc;
        }

        if (tx_ && tx_->count > 0) {
            for (size_t k = 0; k < tx_->count; ++k) {
                tx_->evaluate_norton_history(k, t, tx_ihist1_buf_[k], tx_ihist2_buf_[k]);
            }
            for (const auto& port : tx_ports_) {
                T ih = (port.port_id == 1) ? tx_ihist1_buf_[port.tx_idx] : tx_ihist2_buf_[port.tx_idx];
                if (ih == T(0)) continue;
                for (const auto& ref : port.jjs) ext_jj_buf_[ref.idx] += static_cast<T>(ref.sign) * ih;
                for (const auto& ref : port.caps) ext_cap_buf_[ref.idx] += static_cast<T>(ref.sign) * ih;
                for (const auto& ref : port.rts) ext_rt_buf_[ref.idx] += static_cast<T>(ref.sign) * ih;
            }
        }

        // 4. Solve resistor network (chord resistors + optional tree resistors R_T)
        std::fill(res_jj_buf_.begin(), res_jj_buf_.end(), T(0));
        std::fill(res_cap_buf_.begin(), res_cap_buf_.end(), T(0));

        for (size_t r = 0; r < chord_resistors_.size(); ++r) {
            const auto& cr = chord_resistors_[r];
            T v0 = T(0);
            for (const auto& ref : cr.jjs) v0 += static_cast<T>(ref.sign) * v_jj[ref.idx];
            for (const auto& ref : cr.caps) v0 += static_cast<T>(ref.sign) * v_cap[ref.idx];
            for (const auto& ref : cr.vsrcs) v0 += static_cast<T>(ref.sign) * vsrc_v_buf_[ref.idx];
            chord_res_v0_buf_[r] = v0;
        }

        if (num_rt_ > 0) {
            for (size_t rt = 0; rt < num_rt_; ++rt) {
                rt_rhs_buf_[rt] = -loop_rt_buf_[rt] + ext_rt_buf_[rt] + rt_noise_curr_buf_[rt];
            }
            for (size_t r = 0; r < chord_resistors_.size(); ++r) {
                const auto& cr = chord_resistors_[r];
                T i0 = cr.conductance * chord_res_v0_buf_[r];
                for (const auto& ref : cr.rts) {
                    rt_rhs_buf_[ref.idx] -= static_cast<T>(ref.sign) * i0;
                }
            }
            rt_chol_.solve(rt_rhs_buf_.data(), v_rt_buf_.data());

            const T two_pi_over_phi0 = constants::TWO_PI_OVER_PHI0;
            for (size_t rt = 0; rt < num_rt_; ++rt) {
                dphi_rt_dt[rt] = two_pi_over_phi0 * v_rt_buf_[rt];
            }
        }

        for (size_t r = 0; r < chord_resistors_.size(); ++r) {
            const auto& cr = chord_resistors_[r];
            T vr = chord_res_v0_buf_[r];
            for (const auto& ref : cr.rts) {
                vr += static_cast<T>(ref.sign) * v_rt_buf_[ref.idx];
            }
            T ir = cr.conductance * vr;
            for (const auto& ref : cr.jjs) res_jj_buf_[ref.idx] += static_cast<T>(ref.sign) * ir;
            for (const auto& ref : cr.caps) res_cap_buf_[ref.idx] += static_cast<T>(ref.sign) * ir;
        }

        const T two_pi_over_phi0 = constants::TWO_PI_OVER_PHI0;

        // 5. Evaluate Josephson junction derivatives (including parallel shunt conductance)
#if defined(_OPENMP)
        #pragma omp parallel for if(num_jj_ >= 128) schedule(static)
#endif
        for (size_t i = 0; i < num_jj_; ++i) {
            dphi_jj_dt[i] = two_pi_over_phi0 * v_jj[i];

            T i_sc = T(0), i_qp = T(0), g_qp = T(0);
            jj_.evaluate(i, phi_jj[i], v_jj[i], i_sc, i_qp, g_qp);

            T i_shunt = jj_shunt_g_[i] * v_jj[i];
            dv_jj_dt[i] = (-i_sc - i_qp - i_shunt - loop_jj_buf_[i] - res_jj_buf_[i] + ext_jj_buf_[i] + jj_noise_curr_buf_[i]) * jj_.inv_Cap[i];
        }

        // 6. Evaluate tree capacitor derivatives
        for (size_t c = 0; c < num_cap_; ++c) {
            dphi_cap_dt[c] = two_pi_over_phi0 * v_cap[c];
            T c_val = std::max<T>(cap_->capacitance[c], T(1e-18));
            T i_shunt = cap_shunt_g_[c] * v_cap[c];
            dv_cap_dt[c] = (-i_shunt - loop_cap_buf_[c] - res_cap_buf_[c] + ext_cap_buf_[c] + cap_noise_curr_buf_[c]) / c_val;
        }
    }

    // Record committed transmission line port states at accepted step t
    void record_accepted_tx_ports(T t, const T* y, TransmissionLineTable<T>& tx_mut) const noexcept {
        if (tx_mut.count == 0) return;

        const T* phi_jj = y;
        const T* v_jj = y + num_jj_;
        const T* phi_cap = (num_cap_ > 0) ? (y + 2 * num_jj_) : nullptr;
        const T* v_cap = (num_cap_ > 0) ? (y + 2 * num_jj_ + num_cap_) : nullptr;
        const T* phi_rt = (num_rt_ > 0) ? (y + 2 * num_jj_ + 2 * num_cap_) : nullptr;

        for (size_t s = 0; s < sources_.count; ++s) {
            if (sources_.source_kind[s] == 'V') {
                vsrc_v_buf_[s] = sources_.waveforms[s].evaluate(t);
                vsrc_phi_buf_[s] = sources_.waveforms[s].integrate_flux(t);
            } else if (sources_.source_kind[s] == 'P') {
                vsrc_phi_buf_[s] = static_cast<T>(constants::PHI0_OVER_TWO_PI) * sources_.waveforms[s].evaluate(t);
                vsrc_v_buf_[s] = static_cast<T>(constants::PHI0_OVER_TWO_PI) * sources_.waveforms[s].evaluate_derivative(t);
            } else if (sources_.source_kind[s] == 'I') {
                isrc_val_buf_[s] = sources_.waveforms[s].evaluate(t);
            }
        }

        if (num_rt_ > 0) {
            proj_.evaluate_injected_currents_full(
                phi_jj, phi_cap, phi_rt,
                sources_.count > 0 ? vsrc_phi_buf_.data() : nullptr,
                sources_.count > 0 ? isrc_val_buf_.data() : nullptr,
                loop_jj_buf_.data(),
                num_cap_ > 0 ? loop_cap_buf_.data() : nullptr,
                loop_rt_buf_.data()
            );

            std::fill(ext_rt_buf_.begin(), ext_rt_buf_.end(), T(0));
            for (size_t rt = 0; rt < num_rt_; ++rt) {
                T acc = T(0);
                for (const auto& sc : rt_sources_[rt]) {
                    acc += sc.sign * isrc_val_buf_[sc.source_idx];
                }
                ext_rt_buf_[rt] = acc;
            }
            for (size_t k = 0; k < tx_mut.count; ++k) {
                tx_mut.evaluate_norton_history(k, t, tx_ihist1_buf_[k], tx_ihist2_buf_[k]);
            }
            for (const auto& port : tx_ports_) {
                T ih = (port.port_id == 1) ? tx_ihist1_buf_[port.tx_idx] : tx_ihist2_buf_[port.tx_idx];
                if (ih == T(0)) continue;
                for (const auto& ref : port.rts) ext_rt_buf_[ref.idx] += static_cast<T>(ref.sign) * ih;
            }
            for (size_t rt = 0; rt < num_rt_; ++rt) {
                rt_rhs_buf_[rt] = -loop_rt_buf_[rt] + ext_rt_buf_[rt];
            }
            for (size_t r = 0; r < chord_resistors_.size(); ++r) {
                const auto& cr = chord_resistors_[r];
                T v0 = T(0);
                for (const auto& ref : cr.jjs) v0 += static_cast<T>(ref.sign) * v_jj[ref.idx];
                for (const auto& ref : cr.caps) v0 += static_cast<T>(ref.sign) * v_cap[ref.idx];
                for (const auto& ref : cr.vsrcs) v0 += static_cast<T>(ref.sign) * vsrc_v_buf_[ref.idx];
                T i0 = cr.conductance * v0;
                for (const auto& ref : cr.rts) {
                    rt_rhs_buf_[ref.idx] -= static_cast<T>(ref.sign) * i0;
                }
            }
            rt_chol_.solve(rt_rhs_buf_.data(), v_rt_buf_.data());
        } else {
            for (size_t k = 0; k < tx_mut.count; ++k) {
                tx_mut.evaluate_norton_history(k, t, tx_ihist1_buf_[k], tx_ihist2_buf_[k]);
            }
        }

        // Compute V1, I1, V2, I2 for each transmission line and push to history ring buffers
        for (size_t k = 0; k < tx_mut.count; ++k) {
            const auto& p1 = tx_ports_[2 * k];
            const auto& p2 = tx_ports_[2 * k + 1];

            auto eval_port_v = [&](const TxPortBinding& p) -> T {
                T v = T(0);
                for (const auto& ref : p.jjs) v += static_cast<T>(ref.sign) * v_jj[ref.idx];
                for (const auto& ref : p.caps) v += static_cast<T>(ref.sign) * v_cap[ref.idx];
                for (const auto& ref : p.rts) v += static_cast<T>(ref.sign) * v_rt_buf_[ref.idx];
                for (const auto& ref : p.vsrcs) v += static_cast<T>(ref.sign) * vsrc_v_buf_[ref.idx];
                return v;
            };

            T v1 = eval_port_v(p1);
            T v2 = eval_port_v(p2);
            T i1 = v1 * p1.inv_z0 - tx_ihist1_buf_[k];
            T i2 = v2 * p2.inv_z0 - tx_ihist2_buf_[k];
            tx_mut.push_accepted(k, t, v1, i1, v2, i2);
        }
    }

    // Reconstruct nodal voltages V(node) from committed state at time t
    void compute_node_voltages(T t, const T* y, std::vector<T>& out_v_nodes) const noexcept {
        out_v_nodes.assign(num_nodes_, T(0));
        if (num_nodes_ == 0 || node_bfs_order_.empty()) return;

        const T* phi_jj = y;
        const T* v_jj = y + num_jj_;
        const T* phi_cap = (num_cap_ > 0) ? (y + 2 * num_jj_) : nullptr;
        const T* v_cap = (num_cap_ > 0) ? (y + 2 * num_jj_ + num_cap_) : nullptr;
        const T* phi_rt = (num_rt_ > 0) ? (y + 2 * num_jj_ + 2 * num_cap_) : nullptr;

        for (size_t s = 0; s < sources_.count; ++s) {
            if (sources_.source_kind[s] == 'V') {
                vsrc_v_buf_[s] = sources_.waveforms[s].evaluate(t);
                vsrc_phi_buf_[s] = sources_.waveforms[s].integrate_flux(t);
            } else if (sources_.source_kind[s] == 'P') {
                vsrc_phi_buf_[s] = static_cast<T>(constants::PHI0_OVER_TWO_PI) * sources_.waveforms[s].evaluate(t);
                vsrc_v_buf_[s] = static_cast<T>(constants::PHI0_OVER_TWO_PI) * sources_.waveforms[s].evaluate_derivative(t);
            } else if (sources_.source_kind[s] == 'I') {
                isrc_val_buf_[s] = sources_.waveforms[s].evaluate(t);
            }
        }

        if (num_rt_ > 0) {
            proj_.evaluate_injected_currents_full(
                phi_jj, phi_cap, phi_rt,
                sources_.count > 0 ? vsrc_phi_buf_.data() : nullptr,
                sources_.count > 0 ? isrc_val_buf_.data() : nullptr,
                loop_jj_buf_.data(),
                num_cap_ > 0 ? loop_cap_buf_.data() : nullptr,
                loop_rt_buf_.data()
            );

            std::fill(ext_rt_buf_.begin(), ext_rt_buf_.end(), T(0));
            for (size_t rt = 0; rt < num_rt_; ++rt) {
                T acc = T(0);
                for (const auto& sc : rt_sources_[rt]) {
                    acc += sc.sign * isrc_val_buf_[sc.source_idx];
                }
                ext_rt_buf_[rt] = acc;
            }
            if (tx_ && tx_->count > 0) {
                for (size_t k = 0; k < tx_->count; ++k) {
                    tx_->evaluate_norton_history(k, t, tx_ihist1_buf_[k], tx_ihist2_buf_[k]);
                }
                for (const auto& port : tx_ports_) {
                    T ih = (port.port_id == 1) ? tx_ihist1_buf_[port.tx_idx] : tx_ihist2_buf_[port.tx_idx];
                    if (ih == T(0)) continue;
                    for (const auto& ref : port.rts) ext_rt_buf_[ref.idx] += static_cast<T>(ref.sign) * ih;
                }
            }
            for (size_t rt = 0; rt < num_rt_; ++rt) {
                rt_rhs_buf_[rt] = -loop_rt_buf_[rt] + ext_rt_buf_[rt];
            }
            for (size_t r = 0; r < chord_resistors_.size(); ++r) {
                const auto& cr = chord_resistors_[r];
                T v0 = T(0);
                for (const auto& ref : cr.jjs) v0 += static_cast<T>(ref.sign) * v_jj[ref.idx];
                for (const auto& ref : cr.caps) v0 += static_cast<T>(ref.sign) * v_cap[ref.idx];
                for (const auto& ref : cr.vsrcs) v0 += static_cast<T>(ref.sign) * vsrc_v_buf_[ref.idx];
                T i0 = cr.conductance * v0;
                for (const auto& ref : cr.rts) {
                    rt_rhs_buf_[ref.idx] -= static_cast<T>(ref.sign) * i0;
                }
            }
            rt_chol_.solve(rt_rhs_buf_.data(), v_rt_buf_.data());
        }

        if (has_bfs_tree_ind_ && proj_.num_tree_ind() > 0) {
            for (size_t s = 0; s < sources_.count; ++s) {
                if (sources_.source_kind[s] == 'I') {
                    disrc_dt_buf_[s] = sources_.waveforms[s].evaluate_derivative(t);
                }
            }
            proj_.evaluate_tree_inductor_voltages(
                v_jj, v_cap,
                num_rt_ > 0 ? v_rt_buf_.data() : nullptr,
                sources_.count > 0 ? vsrc_v_buf_.data() : nullptr,
                sources_.count > 0 ? disrc_dt_buf_.data() : nullptr,
                v_lt_buf_.data()
            );
        }

        for (const auto& step : node_bfs_order_) {
            T v_branch = T(0);
            switch (step.branch_type) {
                case BranchType::VoltageSource: v_branch = vsrc_v_buf_[step.local_idx]; break;
                case BranchType::Junction:      v_branch = v_jj[step.local_idx]; break;
                case BranchType::Capacitor:     v_branch = v_cap[step.local_idx]; break;
                case BranchType::Resistor:      v_branch = v_rt_buf_[step.local_idx]; break;
                case BranchType::Inductor:      v_branch = (step.local_idx < v_lt_buf_.size()) ? v_lt_buf_[step.local_idx] : T(0); break;
                default:                        v_branch = T(0); break;
            }
            out_v_nodes[step.node] = out_v_nodes[step.parent] - static_cast<T>(step.dir) * v_branch;
        }
    }

    // Reconstruct branch currents I(L) for all inductors at committed state t
    void compute_inductor_currents(T t, const T* y, std::vector<T>& out_i_ind) const noexcept {
        const T* phi_jj = y;
        const T* phi_cap = (num_cap_ > 0) ? (y + 2 * num_jj_) : nullptr;
        const T* phi_rt = (num_rt_ > 0) ? (y + 2 * num_jj_ + 2 * num_cap_) : nullptr;

        for (size_t s = 0; s < sources_.count; ++s) {
            if (sources_.source_kind[s] == 'V') {
                vsrc_phi_buf_[s] = sources_.waveforms[s].integrate_flux(t);
            } else if (sources_.source_kind[s] == 'P') {
                vsrc_phi_buf_[s] = static_cast<T>(constants::PHI0_OVER_TWO_PI) * sources_.waveforms[s].evaluate(t);
            } else if (sources_.source_kind[s] == 'I') {
                isrc_val_buf_[s] = sources_.waveforms[s].evaluate(t);
            }
        }

        proj_.evaluate_injected_currents_full(
            phi_jj, phi_cap, phi_rt,
            sources_.count > 0 ? vsrc_phi_buf_.data() : nullptr,
            sources_.count > 0 ? isrc_val_buf_.data() : nullptr,
            loop_jj_buf_.data(),
            num_cap_ > 0 ? loop_cap_buf_.data() : nullptr,
            num_rt_ > 0 ? loop_rt_buf_.data() : nullptr
        );
        proj_.extract_all_inductor_currents(
            sources_.count > 0 ? isrc_val_buf_.data() : nullptr,
            out_i_ind
        );
    }
};

} // namespace fluxspice
