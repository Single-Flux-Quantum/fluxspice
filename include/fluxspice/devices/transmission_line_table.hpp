// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include "fluxspice/core/ring_buffer.hpp"
#include <vector>
#include <string>

namespace fluxspice {

template <typename T = double>
struct TransmissionLineTable {
    size_t count = 0;

    std::vector<std::string> labels;
    
    // Port 1 Nodes
    std::vector<NodeId> pos1;
    std::vector<NodeId> neg1;

    // Port 2 Nodes
    std::vector<NodeId> pos2;
    std::vector<NodeId> neg2;

    std::vector<T> z0; // Characteristic impedance [Ohm]
    std::vector<T> td; // Propagation delay [s]
    std::vector<int32_t> port1_res_idx; // Index in ResistorTable for Port 1 Norton conductance (1/Z0)
    std::vector<int32_t> port2_res_idx; // Index in ResistorTable for Port 2 Norton conductance (1/Z0)

    // Circular delay buffers for Port 1 and Port 2 voltages and currents
    // Memory per T-line is strictly O(k) = O(td / dt_min), NOT O(total_steps)!
    std::vector<TimeSeriesDelayBuffer<T>> v1_history;
    std::vector<TimeSeriesDelayBuffer<T>> i1_history;
    std::vector<TimeSeriesDelayBuffer<T>> v2_history;
    std::vector<TimeSeriesDelayBuffer<T>> i2_history;

    void add_transmission_line(
        std::string label,
        NodeId p1, NodeId n1,
        NodeId p2, NodeId n2,
        T z_val, T td_val,
        T min_timestep = 0.1e-12,
        int32_t r1_idx = -1,
        int32_t r2_idx = -1)
    {
        labels.push_back(std::move(label));
        pos1.push_back(p1);
        neg1.push_back(n1);
        pos2.push_back(p2);
        neg2.push_back(n2);
        z0.push_back(z_val);
        td.push_back(td_val);
        port1_res_idx.push_back(r1_idx);
        port2_res_idx.push_back(r2_idx);

        // Required ring buffer size: ceil(td / dt_min) * 4 + 64 safety margin for adaptive steps
        size_t ring_size = static_cast<size_t>(std::ceil(td_val / std::max<T>(min_timestep, 1e-15))) * 4 + 64;
        ring_size = std::max<size_t>(ring_size, 256);

        v1_history.emplace_back(ring_size, 0.0);
        i1_history.emplace_back(ring_size, 0.0);
        v2_history.emplace_back(ring_size, 0.0);
        i2_history.emplace_back(ring_size, 0.0);

        ++count;
    }

    void reset_histories() noexcept {
        for (size_t k = 0; k < count; ++k) {
            size_t cap = std::max<size_t>(static_cast<size_t>(std::ceil(td[k] / 1e-15)) + 64, 256);
            cap = std::min<size_t>(cap, 1 << 20);
            v1_history[k].resize(cap);
            i1_history[k].resize(cap);
            v2_history[k].resize(cap);
            i2_history[k].resize(cap);
        }
    }

    void push_accepted(size_t idx, T t, T v1, T i1, T v2, T i2) noexcept {
        v1_history[idx].push(t, v1);
        i1_history[idx].push(t, i1);
        v2_history[idx].push(t, v2);
        i2_history[idx].push(t, i2);
    }

    void evaluate_norton_history(size_t idx, T t, T& out_i_hist1, T& out_i_hist2) const noexcept {
        T t_del = t - td[idx];
        if (t_del <= 0.0) {
            out_i_hist1 = 0.0;
            out_i_hist2 = 0.0;
            return;
        }
        T inv_z0 = 1.0 / z0[idx];
        T v2_del = v2_history[idx].sample_at(t_del);
        T i2_del = i2_history[idx].sample_at(t_del);
        T v1_del = v1_history[idx].sample_at(t_del);
        T i1_del = i1_history[idx].sample_at(t_del);
        out_i_hist1 = v2_del * inv_z0 + i2_del;
        out_i_hist2 = v1_del * inv_z0 + i1_del;
    }
};

} // namespace fluxspice
