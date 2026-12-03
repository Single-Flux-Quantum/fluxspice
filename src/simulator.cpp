// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#include "fluxspice/simulator.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#if defined(_OPENMP)
#include <omp.h>
#endif

namespace fluxspice {

void Simulator::set_threads(int threads) {
    num_threads = std::max(1, threads);
#if defined(_OPENMP)
    omp_set_num_threads(num_threads);
#endif
}

void Simulator::set_thermal_noise(bool enable, double temp_k, uint64_t seed) {
    cli_override_noise = true;
    cli_enable_noise = enable;
    cli_override_temp = true;
    cli_temp_kelvin = temp_k;
    cli_override_seed = true;
    cli_noise_seed = seed;
}

bool Simulator::load_netlist(const std::string& filepath) {
    if (!parser.parse_file(filepath, graph, jj_table, ind_table, res_table, cap_table, tx_table, src_table)) {
        return false;
    }

    // 1. Spanning Tree Partitioning (Two-pass: {E,J,C} with L_eps, then {R,L,I})
    tree.partition(graph, ind_table);

    if (tree.has_singular_current_cutset()) {
        std::cerr << "[FluxSPICE Error] Singular circuit topology: " << tree.num_tree_current_sources()
                  << " current source(s) promoted into spanning tree (open current-source cutset).\n";
        return false;
    }
    if (tree.has_voltage_source_loop()) {
        std::cerr << "[FluxSPICE Error] Singular circuit topology: " << tree.num_chord_voltage_sources()
                  << " voltage source(s) in cotree chords (pure voltage-source loop).\n";
        return false;
    }

    // 2. Build Topological Loop Projection Tensor
    loop_proj.build_full(graph, tree, jj_table, ind_table, &cap_table, &res_table, &src_table);

    return true;
}

bool Simulator::run_transient() {
#if defined(_OPENMP)
    omp_set_num_threads(num_threads);
#endif
    auto start_time = std::chrono::high_resolution_clock::now();

    const size_t n_jj = jj_table.count;
    const size_t n_cap = cap_table.count;

    results.time_axis.clear();
    results.traces.clear();
    results.total_steps = 0;
    results.accepted_steps = 0;
    results.rejected_steps = 0;
    results.dt_min_warnings = 0;
    results.state_dimension = 0;

    tx_table.reset_histories();

    // Build ODE Evaluator & Adaptive Integrator
    ODEStateEvaluator<double> evaluator(
        jj_table, src_table, loop_proj,
        &graph, &tree, &cap_table, &res_table, &tx_table
    );
    const size_t state_dim = evaluator.state_dimension();
    results.state_dimension = state_dim;

    if (state_dim == 0) {
        std::cout << "[FluxSPICE] Netlist contains no dynamic ODE state elements.\n";
        return true;
    }

    // Allocate 3-Slot State Ring Buffer
    StateRingBuffer<double> ring_buffer(state_dim, 0.0);

    // Allocate indexed trace vectors ONLY for requested probes (or all devices for small circuits <= 2048 JJs)
    const bool record_all_default = parser.print_variables.empty() && (n_jj <= 2048);
    auto to_upper_str = [](std::string s) {
        for (char& ch : s) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        return s;
    };
    std::vector<uint8_t> track_jj(n_jj, record_all_default ? 1 : 0);
    std::vector<uint8_t> track_cap(n_cap, record_all_default ? 1 : 0);
    std::vector<std::pair<NodeId, std::string>> tracked_nodes;

    if (!parser.print_variables.empty()) {
        std::unordered_map<std::string, size_t> jj_name_map;
        jj_name_map.reserve(n_jj);
        for (size_t j = 0; j < n_jj; ++j) jj_name_map[to_upper_str(jj_table.labels[j])] = j;

        std::unordered_map<std::string, size_t> cap_name_map;
        cap_name_map.reserve(n_cap);
        for (size_t c = 0; c < n_cap; ++c) cap_name_map[to_upper_str(cap_table.labels[c])] = c;

        std::unordered_map<std::string, NodeId> node_name_map;
        node_name_map.reserve(graph.num_nodes());
        for (size_t nid = 0; nid < graph.num_nodes(); ++nid) {
            node_name_map[to_upper_str(graph.get_node_name(static_cast<NodeId>(nid)))] = static_cast<NodeId>(nid);
        }

        for (const auto& var : parser.print_variables) {
            std::string u = to_upper_str(var);
            if ((u.starts_with("V(") || u.starts_with("P(")) && u.back() == ')') {
                std::string inner_u = u.substr(2, u.size() - 3);
                if (auto itj = jj_name_map.find(inner_u); itj != jj_name_map.end()) {
                    track_jj[itj->second] = 1;
                } else if (u.starts_with("V(")) {
                    if (auto itc = cap_name_map.find(inner_u); itc != cap_name_map.end()) {
                        track_cap[itc->second] = 1;
                    } else if (auto itn = node_name_map.find(inner_u); itn != node_name_map.end()) {
                        tracked_nodes.push_back({itn->second, "V(" + graph.get_node_name(itn->second) + ")"});
                    }
                }
            }
        }
    }

    std::vector<size_t> tracked_jj_indices;
    for (size_t j = 0; j < n_jj; ++j) {
        if (track_jj[j]) tracked_jj_indices.push_back(j);
    }
    std::vector<size_t> tracked_cap_indices;
    for (size_t c = 0; c < n_cap; ++c) {
        if (track_cap[c]) tracked_cap_indices.push_back(c);
    }

    std::vector<std::vector<double>> phase_traces(tracked_jj_indices.size());
    std::vector<std::vector<double>> volt_traces(tracked_jj_indices.size());
    std::vector<std::vector<double>> cap_volt_traces(tracked_cap_indices.size());
    std::vector<std::vector<double>> node_volt_traces(tracked_nodes.size());
    std::vector<double> node_v_buf;

    // Initialize state: phi_J = 0, v_J = 0, phi_C = 0, v_C = initial_voltage, phi_RT = 0
    double* y0 = ring_buffer.current_state();
    for (size_t i = 0; i < state_dim; ++i) {
        y0[i] = 0.0;
    }
    for (size_t c = 0; c < n_cap; ++c) {
        if (c < cap_table.initial_voltage.size()) {
            y0[2 * n_jj + n_cap + c] = cap_table.initial_voltage[c];
        }
    }

    RK45DormandPrince<double> integrator(state_dim, 1e-4, 1e-6);

    double t = 0.0;
    double tstop = parser.tran.tstop;
    double dt = parser.tran.tstep;
    double dt_min = 1e-16; // 0.1 fs minimum step floor
    double dt_max = parser.tran.tmax;

    size_t est_steps = (dt > 0.0) ? static_cast<size_t>((tstop - parser.tran.tstart) / dt) + 32 : 1000;
    results.time_axis.reserve(est_steps);
    for (size_t idx = 0; idx < tracked_jj_indices.size(); ++idx) {
        phase_traces[idx].reserve(est_steps);
        volt_traces[idx].reserve(est_steps);
    }
    for (size_t idx = 0; idx < tracked_cap_indices.size(); ++idx) {
        cap_volt_traces[idx].reserve(est_steps);
    }
    for (auto& nv : node_volt_traces) nv.reserve(est_steps);

    size_t step_count = 0;
    size_t accepted_count = 0;
    size_t rejected_count = 0;
    size_t dt_min_warn_count = 0;

    // Record initial state at t = 0
    evaluator.record_accepted_tx_ports(0.0, y0, tx_table);
    if (!tracked_nodes.empty()) {
        evaluator.compute_node_voltages(0.0, y0, node_v_buf);
    }
    results.time_axis.push_back(0.0);
    for (size_t idx = 0; idx < tracked_jj_indices.size(); ++idx) {
        size_t j = tracked_jj_indices[idx];
        phase_traces[idx].push_back(y0[j]);
        volt_traces[idx].push_back(y0[n_jj + j]);
    }
    for (size_t idx = 0; idx < tracked_cap_indices.size(); ++idx) {
        size_t c = tracked_cap_indices[idx];
        cap_volt_traces[idx].push_back(y0[2 * n_jj + n_cap + c]);
    }
    for (size_t k = 0; k < tracked_nodes.size(); ++k) {
        node_volt_traces[k].push_back(node_v_buf[tracked_nodes[k].first]);
    }

    const bool noise_active = cli_override_noise ? cli_enable_noise : parser.tran.enable_noise;
    const double noise_temp = noise_active ? (cli_override_temp ? cli_temp_kelvin : parser.tran.temp_kelvin) : 0.0;
    uint64_t noise_rng = cli_override_seed ? cli_noise_seed : parser.tran.noise_seed;
    const bool use_fsal = (tx_table.count == 0 && !noise_active);

    // Transient Time-stepping Loop
    while (t < tstop) {
        double dt_step = dt;
        if (t + dt_step > tstop) {
            dt_step = tstop - t;
            integrator.reset_fsal();
        }

        size_t step_rejs = 0;
        bool clamped_dt_min = false;
        bool ok = integrator.step(
            evaluator, ring_buffer, t, dt_step, dt_min, dt_max,
            step_rejs, clamped_dt_min, use_fsal, noise_temp, &noise_rng
        );
        dt = dt_step;
        rejected_count += step_rejs;
        step_count += 1 + step_rejs;
        if (clamped_dt_min) {
            ++dt_min_warn_count;
        }

        if (ok) {
            ++accepted_count;
            const double* y_curr = ring_buffer.current_state();
            evaluator.record_accepted_tx_ports(t, y_curr, tx_table);

            if (t >= parser.tran.tstart) {
                results.time_axis.push_back(t);
                for (size_t idx = 0; idx < tracked_jj_indices.size(); ++idx) {
                    size_t j = tracked_jj_indices[idx];
                    phase_traces[idx].push_back(y_curr[j]);
                    volt_traces[idx].push_back(y_curr[n_jj + j]);
                }
                for (size_t idx = 0; idx < tracked_cap_indices.size(); ++idx) {
                    size_t c = tracked_cap_indices[idx];
                    cap_volt_traces[idx].push_back(y_curr[2 * n_jj + n_cap + c]);
                }
                if (!tracked_nodes.empty()) {
                    evaluator.compute_node_voltages(t, y_curr, node_v_buf);
                    for (size_t k = 0; k < tracked_nodes.size(); ++k) {
                        node_volt_traces[k].push_back(node_v_buf[tracked_nodes[k].first]);
                    }
                }
            }
        }

        if (dt < 1e-18) {
            std::cerr << "[FluxSPICE Warning] Timestep collapsed (" << dt << " s). Terminating.\n";
            break;
        }
    }

    // Populate results.traces once at the end
    for (size_t idx = 0; idx < tracked_jj_indices.size(); ++idx) {
        size_t j = tracked_jj_indices[idx];
        results.traces["P(" + jj_table.labels[j] + ")"] = std::move(phase_traces[idx]);
        results.traces["V(" + jj_table.labels[j] + ")"] = std::move(volt_traces[idx]);
    }
    for (size_t idx = 0; idx < tracked_cap_indices.size(); ++idx) {
        size_t c = tracked_cap_indices[idx];
        results.traces["V(" + cap_table.labels[c] + ")"] = std::move(cap_volt_traces[idx]);
    }
    for (size_t k = 0; k < tracked_nodes.size(); ++k) {
        results.traces[tracked_nodes[k].second] = std::move(node_volt_traces[k]);
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = end_time - start_time;

    results.wall_clock_seconds = elapsed.count();
    results.total_steps = step_count;
    results.accepted_steps = accepted_count;
    results.rejected_steps = rejected_count;
    results.dt_min_warnings = dt_min_warn_count;

    return true;
}

bool Simulator::export_csv(const std::string& output_csv_path) const {
    std::ofstream out(output_csv_path);
    if (!out.is_open()) {
        std::cerr << "[FluxSPICE Error] Failed to create output CSV: " << output_csv_path << "\n";
        return false;
    }

    // Determine columns to export:
    // If netlist has .print or .plot cards, prioritize requested signals.
    // Otherwise export all recorded traces.
    std::vector<std::string> keys;
    std::vector<const std::vector<double>*> col_ptrs;

    if (!parser.print_variables.empty()) {
        for (const auto& var : parser.print_variables) {
            std::string upper_var = var;
            for (char& c : upper_var) c = std::toupper(c);

            auto it = results.traces.find(upper_var);
            if (it != results.traces.end()) {
                keys.push_back(upper_var);
                col_ptrs.push_back(&it->second);
            } else {
                for (const auto& [name, vec] : results.traces) {
                    std::string u_name = name;
                    for (char& c : u_name) c = std::toupper(c);
                    if (u_name == upper_var) {
                        keys.push_back(name);
                        col_ptrs.push_back(&vec);
                        break;
                    }
                }
            }
        }
    }

    // Fallback if no matching print variables specified
    if (keys.empty()) {
        for (const auto& [name, vec] : results.traces) {
            keys.push_back(name);
            col_ptrs.push_back(&vec);
        }
    }

    // Write Header
    out << "time";
    for (const auto& name : keys) {
        out << "," << name;
    }
    out << "\n";

    // Write Rows with cached column pointers (zero map hashing)
    out << std::setprecision(12);
    size_t num_rows = results.time_axis.size();
    for (size_t r = 0; r < num_rows; ++r) {
        out << results.time_axis[r];
        for (const auto* p : col_ptrs) {
            out << "," << (*p)[r];
        }
        out << "\n";
    }

    return true;
}

} // namespace fluxspice
