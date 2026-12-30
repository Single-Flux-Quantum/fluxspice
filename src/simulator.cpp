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
    if (!loop_proj.build_full(graph, tree, jj_table, ind_table, &cap_table, &res_table, &src_table)) {
        std::cerr << "[FluxSPICE Error] Singular or non-positive-definite inductance matrix L_tilde "
                     "(check mutual coupling K factors).\n";
        return false;
    }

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

    tx_table.reset_histories(parser.tran.tstep);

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
    auto trim_str = [](std::string s) {
        size_t a = s.find_first_not_of(" \t");
        if (a == std::string::npos) return std::string{};
        size_t b = s.find_last_not_of(" \t");
        return s.substr(a, b - a + 1);
    };
    std::vector<uint8_t> track_jj(n_jj, record_all_default ? 1 : 0);
    std::vector<uint8_t> track_cap(n_cap, record_all_default ? 1 : 0);
    std::vector<std::pair<NodeId, std::string>> tracked_nodes;
    struct DiffNodeProbe {
        NodeId n1;
        NodeId n2;
        std::string label;
    };
    std::vector<DiffNodeProbe> tracked_diff_nodes;
    std::vector<std::pair<size_t, std::string>> tracked_ind_currents;
    std::vector<std::pair<size_t, std::string>> tracked_res_currents;
    std::vector<std::pair<size_t, std::string>> tracked_src_currents;
    std::vector<std::pair<size_t, std::string>> tracked_jj_currents;

    if (!parser.print_variables.empty()) {
        std::unordered_map<std::string, size_t> jj_name_map;
        jj_name_map.reserve(n_jj);
        for (size_t j = 0; j < n_jj; ++j) jj_name_map[to_upper_str(jj_table.labels[j])] = j;

        std::unordered_map<std::string, size_t> cap_name_map;
        cap_name_map.reserve(n_cap);
        for (size_t c = 0; c < n_cap; ++c) cap_name_map[to_upper_str(cap_table.labels[c])] = c;

        std::unordered_map<std::string, size_t> ind_name_map;
        ind_name_map.reserve(ind_table.count);
        for (size_t k = 0; k < ind_table.count; ++k) ind_name_map[to_upper_str(ind_table.labels[k])] = k;

        std::unordered_map<std::string, size_t> res_name_map;
        res_name_map.reserve(res_table.count);
        for (size_t r = 0; r < res_table.count; ++r) res_name_map[to_upper_str(res_table.labels[r])] = r;

        std::unordered_map<std::string, size_t> src_name_map;
        src_name_map.reserve(src_table.count);
        for (size_t s = 0; s < src_table.count; ++s) src_name_map[to_upper_str(src_table.labels[s])] = s;

        std::unordered_map<std::string, NodeId> node_name_map;
        node_name_map.reserve(graph.num_nodes());
        for (size_t nid = 0; nid < graph.num_nodes(); ++nid) {
            node_name_map[to_upper_str(graph.get_node_name(static_cast<NodeId>(nid)))] = static_cast<NodeId>(nid);
        }

        for (const auto& var : parser.print_variables) {
            std::string u = to_upper_str(var);
            if ((u.starts_with("V(") || u.starts_with("P(")) && u.back() == ')') {
                std::string inner_u = trim_str(u.substr(2, u.size() - 3));
                size_t comma = inner_u.find(',');
                if (u.starts_with("V(") && comma != std::string::npos) {
                    std::string s1 = trim_str(inner_u.substr(0, comma));
                    std::string s2 = trim_str(inner_u.substr(comma + 1));
                    auto it1 = node_name_map.find(s1);
                    auto it2 = node_name_map.find(s2);
                    if (it1 != node_name_map.end() && it2 != node_name_map.end()) {
                        tracked_diff_nodes.push_back({it1->second, it2->second, var});
                    }
                } else if (auto itj = jj_name_map.find(inner_u); itj != jj_name_map.end()) {
                    track_jj[itj->second] = 1;
                } else if (u.starts_with("V(")) {
                    if (auto itc = cap_name_map.find(inner_u); itc != cap_name_map.end()) {
                        track_cap[itc->second] = 1;
                    } else if (auto itn = node_name_map.find(inner_u); itn != node_name_map.end()) {
                        tracked_nodes.push_back({itn->second, "V(" + graph.get_node_name(itn->second) + ")"});
                    }
                }
            } else if (u.starts_with("I(") && u.back() == ')') {
                std::string inner_u = trim_str(u.substr(2, u.size() - 3));
                if (auto itl = ind_name_map.find(inner_u); itl != ind_name_map.end()) {
                    tracked_ind_currents.push_back({itl->second, "I(" + ind_table.labels[itl->second] + ")"});
                } else if (auto itr = res_name_map.find(inner_u); itr != res_name_map.end()) {
                    tracked_res_currents.push_back({itr->second, "I(" + res_table.labels[itr->second] + ")"});
                } else if (auto its = src_name_map.find(inner_u); its != src_name_map.end()) {
                    tracked_src_currents.push_back({its->second, "I(" + src_table.labels[its->second] + ")"});
                } else if (auto itj = jj_name_map.find(inner_u); itj != jj_name_map.end()) {
                    tracked_jj_currents.push_back({itj->second, "I(" + jj_table.labels[itj->second] + ")"});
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
    std::vector<std::vector<double>> diff_volt_traces(tracked_diff_nodes.size());
    std::vector<std::vector<double>> ind_curr_traces(tracked_ind_currents.size());
    std::vector<std::vector<double>> res_curr_traces(tracked_res_currents.size());
    std::vector<std::vector<double>> src_curr_traces(tracked_src_currents.size());
    std::vector<std::vector<double>> jj_curr_traces(tracked_jj_currents.size());
    std::vector<double> node_v_buf;
    std::vector<double> ind_i_buf;
    std::vector<double> rhs_probe_buf;
    const bool need_node_voltages = !tracked_nodes.empty() || !tracked_diff_nodes.empty() || !tracked_res_currents.empty();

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
    if (tx_table.count > 0) {
        double min_td = tx_table.min_delay();
        if (min_td > 0.0) {
            dt_max = std::min(dt_max, 0.5 * min_td);
            dt = std::min(dt, dt_max);
        }
    }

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
    for (auto& dv : diff_volt_traces) dv.reserve(est_steps);
    for (auto& ic : ind_curr_traces) ic.reserve(est_steps);
    for (auto& rc : res_curr_traces) rc.reserve(est_steps);
    for (auto& sc : src_curr_traces) sc.reserve(est_steps);
    for (auto& jc : jj_curr_traces) jc.reserve(est_steps);

    auto record_sample = [&](double t_now, const double* y_now) {
        results.time_axis.push_back(t_now);
        for (size_t idx = 0; idx < tracked_jj_indices.size(); ++idx) {
            size_t j = tracked_jj_indices[idx];
            phase_traces[idx].push_back(y_now[j]);
            volt_traces[idx].push_back(y_now[n_jj + j]);
        }
        for (size_t idx = 0; idx < tracked_cap_indices.size(); ++idx) {
            size_t c = tracked_cap_indices[idx];
            cap_volt_traces[idx].push_back(y_now[2 * n_jj + n_cap + c]);
        }
        if (need_node_voltages) {
            evaluator.compute_node_voltages(t_now, y_now, node_v_buf);
            for (size_t k = 0; k < tracked_nodes.size(); ++k) {
                node_volt_traces[k].push_back(node_v_buf[tracked_nodes[k].first]);
            }
            for (size_t k = 0; k < tracked_diff_nodes.size(); ++k) {
                diff_volt_traces[k].push_back(node_v_buf[tracked_diff_nodes[k].n1] - node_v_buf[tracked_diff_nodes[k].n2]);
            }
            for (size_t k = 0; k < tracked_res_currents.size(); ++k) {
                size_t r_idx = tracked_res_currents[k].first;
                double vr = node_v_buf[res_table.node_pos[r_idx]] - node_v_buf[res_table.node_neg[r_idx]];
                res_curr_traces[k].push_back(vr * res_table.conductance[r_idx]);
            }
        }
        if (!tracked_ind_currents.empty()) {
            evaluator.compute_inductor_currents(t_now, y_now, ind_i_buf);
            for (size_t k = 0; k < tracked_ind_currents.size(); ++k) {
                ind_curr_traces[k].push_back(ind_i_buf[tracked_ind_currents[k].first]);
            }
        }
        if (!tracked_src_currents.empty()) {
            for (size_t k = 0; k < tracked_src_currents.size(); ++k) {
                size_t s_idx = tracked_src_currents[k].first;
                double val = (src_table.source_kind[s_idx] == 'I') ? src_table.waveforms[s_idx].evaluate(t_now) : 0.0;
                src_curr_traces[k].push_back(val);
            }
        }
        if (!tracked_jj_currents.empty()) {
            rhs_probe_buf.assign(state_dim, 0.0);
            evaluator.evaluate_rhs(t_now, y_now, rhs_probe_buf.data());
            for (size_t k = 0; k < tracked_jj_currents.size(); ++k) {
                size_t j = tracked_jj_currents[k].first;
                double isc = 0.0, iqp = 0.0, gqp = 0.0;
                jj_table.evaluate(j, y_now[j], y_now[n_jj + j], isc, iqp, gqp);
                double icap = jj_table.Cap[j] * rhs_probe_buf[n_jj + j];
                jj_curr_traces[k].push_back(isc + iqp + icap);
            }
        }
    };

    size_t step_count = 0;
    size_t accepted_count = 0;
    size_t rejected_count = 0;
    size_t dt_min_warn_count = 0;

    // Record initial state at t = 0 (only into output traces if tstart <= 0)
    evaluator.record_accepted_tx_ports(0.0, y0, tx_table);
    if (0.0 >= parser.tran.tstart) {
        record_sample(0.0, y0);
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

        if (!ok) {
            std::cerr << "[FluxSPICE Error] Numerical instability: non-finite state encountered at t = "
                      << t << " s (dt = " << dt << " s). Aborting transient run.\n";
            return false;
        }

        ++accepted_count;
        const double* y_curr = ring_buffer.current_state();
        evaluator.record_accepted_tx_ports(t, y_curr, tx_table);

        if (t >= parser.tran.tstart) {
            record_sample(t, y_curr);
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
    for (size_t k = 0; k < tracked_diff_nodes.size(); ++k) {
        results.traces[tracked_diff_nodes[k].label] = std::move(diff_volt_traces[k]);
    }
    for (size_t k = 0; k < tracked_ind_currents.size(); ++k) {
        results.traces[tracked_ind_currents[k].second] = std::move(ind_curr_traces[k]);
    }
    for (size_t k = 0; k < tracked_res_currents.size(); ++k) {
        results.traces[tracked_res_currents[k].second] = std::move(res_curr_traces[k]);
    }
    for (size_t k = 0; k < tracked_src_currents.size(); ++k) {
        results.traces[tracked_src_currents[k].second] = std::move(src_curr_traces[k]);
    }
    for (size_t k = 0; k < tracked_jj_currents.size(); ++k) {
        results.traces[tracked_jj_currents[k].second] = std::move(jj_curr_traces[k]);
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
        std::unordered_set<std::string> seen;
        for (const auto& var : parser.print_variables) {
            std::string upper_var = var;
            for (char& c : upper_var) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
            if (!seen.insert(upper_var).second) continue;

            auto it = results.traces.find(upper_var);
            if (it != results.traces.end()) {
                keys.push_back(upper_var);
                col_ptrs.push_back(&it->second);
            } else {
                for (const auto& [name, vec] : results.traces) {
                    std::string u_name = name;
                    for (char& c : u_name) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
                    if (u_name == upper_var) {
                        keys.push_back(name);
                        col_ptrs.push_back(&vec);
                        break;
                    }
                }
            }
        }
    }

    // Fallback if no matching print variables specified (deterministic sorted column order)
    if (keys.empty()) {
        std::vector<std::string> sorted_names;
        sorted_names.reserve(results.traces.size());
        for (const auto& [name, _] : results.traces) sorted_names.push_back(name);
        std::sort(sorted_names.begin(), sorted_names.end());
        for (const auto& name : sorted_names) {
            keys.push_back(name);
            col_ptrs.push_back(&results.traces.at(name));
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
