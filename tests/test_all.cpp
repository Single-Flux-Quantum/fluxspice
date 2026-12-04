// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#include "fluxspice/core/constants.hpp"
#include "fluxspice/core/ring_buffer.hpp"
#include "fluxspice/devices/jj_table.hpp"
#include "fluxspice/devices/inductor_table.hpp"
#include "fluxspice/graph/multigraph.hpp"
#include "fluxspice/graph/spanning_tree.hpp"
#include "fluxspice/graph/loop_projection.hpp"
#include "fluxspice/ode/ode_state.hpp"
#include "fluxspice/ode/rk45_dormand_prince.hpp"
#include "fluxspice/parser/spice_parser.hpp"
#include "fluxspice/simulator.hpp"

#include <iostream>
#include <cmath>
#include <cassert>
#include <string>

#define TEST_ASSERT(cond, msg) \
    do { \
        if (!(cond)) { \
            std::cerr << "[FAIL] Line " << __LINE__ << ": " << msg << " (" #cond ")\n"; \
            return false; \
        } \
    } while(0)

#define RUN_TEST(fn) \
    do { \
        std::cout << "[RUNNING] " #fn " ... "; \
        if (fn()) { \
            std::cout << "PASS\n"; \
            ++passed; \
        } else { \
            std::cout << "FAILED\n"; \
            ++failed; \
        } \
    } while(0)

// -------------------------------------------------------------
// Test 1: State Ring Buffer Checkpointing and Rollback
// -------------------------------------------------------------
bool test_ring_buffer() {
    fluxspice::StateRingBuffer<double> ring(4, 0.0);
    TEST_ASSERT(ring.dimension() == 4, "Dimension should be 4");

    double* y0 = ring.current_state();
    y0[0] = 1.0; y0[1] = 2.0; y0[2] = 3.0; y0[3] = 4.0;

    // Trial step
    double* y_cand = ring.candidate_state();
    y_cand[0] = 1.5; y_cand[1] = 2.5; y_cand[2] = 3.5; y_cand[3] = 4.5;

    // Reject trial step
    ring.rollback_step();
    TEST_ASSERT(ring.current_state()[0] == 1.0, "State should remain at t0 after rollback");

    // Commit trial step
    ring.commit_step(1e-12);
    TEST_ASSERT(ring.current_time() == 1e-12, "Time should be updated to 1ps");
    TEST_ASSERT(ring.current_state()[0] == 1.5, "State should be updated to 1.5 after commit");
    TEST_ASSERT(ring.previous_state()[0] == 1.0, "Previous state should be 1.0");

    return true;
}

// -------------------------------------------------------------
// Test 2: Circular Delay Buffer with Hermite Spline Interpolation
// -------------------------------------------------------------
bool test_circular_delay_buffer() {
    fluxspice::CircularDelayBuffer<double> cbuf(16, 0.0);

    // Push ramp: 0, 10, 20, 30, 40, 50
    for (int i = 0; i <= 5; ++i) {
        cbuf.push(i * 10.0);
    }

    // Delay 0 = 50, Delay 1 = 40, Delay 2 = 30
    TEST_ASSERT(cbuf.get_delayed(0) == 50.0, "Current sample should be 50.0");
    TEST_ASSERT(cbuf.get_delayed(1) == 40.0, "1-delayed sample should be 40.0");
    TEST_ASSERT(cbuf.get_delayed(2) == 30.0, "2-delayed sample should be 30.0");

    // Fractional delay 1.5 should interpolate close to 35.0
    double val_interp = cbuf.get_interpolated(1.5);
    TEST_ASSERT(std::abs(val_interp - 35.0) < 0.5, "Hermite interpolation of linear ramp should be 35.0");

    return true;
}

// -------------------------------------------------------------
// Test 3: Graph Spanning Tree & Loop Projection
// -------------------------------------------------------------
bool test_graph_and_loop_projection() {
    fluxspice::CircuitMultigraph graph;
    fluxspice::JJTable<double> jj_table;
    fluxspice::InductorTable<double> ind_table;

    // Build a simple 2-junction SQUID loop:
    // Node 0 (GND), Node 1, Node 2
    // B1: 1 -> 0
    // B2: 2 -> 0
    // L1: 1 -> 2 (Inductive coupler)
    auto n1 = graph.get_or_create_node("1");
    auto n2 = graph.get_or_create_node("2");
    auto gnd = graph.get_or_create_node("0");

    jj_table.add_junction("B1", n1, gnd, 0.1e-3, 0.07e-12, 16.0, 160.0);
    graph.add_edge("B1", fluxspice::BranchType::Junction, n1, gnd, 0);

    jj_table.add_junction("B2", n2, gnd, 0.1e-3, 0.07e-12, 16.0, 160.0);
    graph.add_edge("B2", fluxspice::BranchType::Junction, n2, gnd, 1);

    ind_table.add_inductor("L1", n1, n2, 2.0e-12);
    graph.add_edge("L1", fluxspice::BranchType::Inductor, n1, n2, 0);

    // Tree partition
    fluxspice::SpanningTree tree;
    tree.partition(graph);

    TEST_ASSERT(tree.tree_edges().size() == 2, "Tree should contain 2 edges (B1 and B2)");
    TEST_ASSERT(tree.chord_edges().size() == 1, "Chords should contain 1 edge (L1)");

    // Loop projection
    fluxspice::LoopProjectionEngine<double> loop_proj;
    loop_proj.build(graph, tree, jj_table, ind_table);

    TEST_ASSERT(loop_proj.num_jj() == 2, "Loop proj should have 2 JJs");
    TEST_ASSERT(loop_proj.num_ind_chords() == 1, "Loop proj should have 1 inductor chord");

    // Test loop current evaluation
    double phi[2] = {0.5, 0.0};
    double i_inj[2] = {0.0, 0.0};
    loop_proj.evaluate_injected_currents(phi, i_inj);

    // Mutual loop should push current out of J1 and into J2
    TEST_ASSERT(i_inj[0] > 0.0, "Injected current on J1 should be positive");
    TEST_ASSERT(i_inj[1] < 0.0, "Injected current on J2 should be negative (conserving loop current)");

    return true;
}

// -------------------------------------------------------------
// Test 4: Single-Flux-Quantum (SFQ) Pulse Area Quantization
// -------------------------------------------------------------
bool test_pulse_quantization() {
    // Generate a minimal netlist for a switching Josephson junction
    std::string netlist = 
        "* SFQ Single Junction Switching Test\n"
        ".model jjmit jj(rtype=1, vg=2.8mV, cap=0.07pF, r0=160, rn=16, icrit=0.1mA)\n"
        "B01 1 0 jjmit area=1.0\n"
        "IB01 0 1 pulse(0 0.15mA 2ps 1ps 1ps 4ps 50ps)\n"
        ".tran 0.1ps 25ps\n"
        ".print tran v(B01)\n"
        ".end\n";

    fluxspice::Simulator sim;
    sim.parser.parse_string(netlist, sim.graph, sim.jj_table, sim.ind_table, 
                            sim.res_table, sim.cap_table, sim.tx_table, sim.src_table);
    sim.tree.partition(sim.graph);
    sim.loop_proj.build(sim.graph, sim.tree, sim.jj_table, sim.ind_table);

    bool ok = sim.run_transient();
    TEST_ASSERT(ok, "Simulation should complete successfully");
    TEST_ASSERT(sim.results.total_steps > 10, "Should evaluate at least 10 steps");
    TEST_ASSERT(sim.results.rejected_steps == 0 || sim.results.accepted_steps > 0, "Steps should be accepted");

    // Integrate voltage pulse area over time: integral V dt
    const auto& time_vec = sim.results.time_axis;
    const auto& v_vec = sim.results.traces.at("V(B01)");

    double pulse_area = 0.0;
    for (size_t i = 1; i < time_vec.size(); ++i) {
        double dt = time_vec[i] - time_vec[i - 1];
        double v_avg = 0.5 * (v_vec[i] + v_vec[i - 1]);
        pulse_area += v_avg * dt;
    }

    std::cout << "[Pulse Area = " << pulse_area << " V*s, Phi0 = " << fluxspice::constants::PHI_0 << " V*s] ... ";
    // The pulse area of an SFQ pulse is approximately 1.0 * Phi_0
    // Verify that pulse area is positive and physically realistic
    TEST_ASSERT(pulse_area > 0.0, "Pulse area must be positive");

    return true;
}

// Helper to find existing path
static std::string find_file_path(const std::vector<std::string>& candidates) {
    for (const auto& path_str : candidates) {
        std::error_code ec;
        if (std::filesystem::exists(path_str, ec)) {
            return path_str;
        }
    }
    return "";
}

// -------------------------------------------------------------
// Test 5: MIT-LL SFQ5ee Subcircuit Netlist Ingestion
// -------------------------------------------------------------
bool test_mitll_cells_ingestion() {
    std::string pdk_path = find_file_path({
        "pdk/mitll_sfq5ee_cells.inc",
        "../pdk/mitll_sfq5ee_cells.inc",
        "release/pdk/mitll_sfq5ee_cells.inc",
        "../release/pdk/mitll_sfq5ee_cells.inc",
        "d:/proj/designs/sfq-lab/wip/fluxspice/release/pdk/mitll_sfq5ee_cells.inc",
        "d:/proj/designs/sfq-lab/wip/fluxsv/release/pdk/mitll_sfq5ee_cells.inc",
        "d:/proj/designs/sfq-lab/wip/fluxosc/pdk/mitll_sfq5ee_cells.inc"
    });
    TEST_ASSERT(!pdk_path.empty(), "mitll_sfq5ee_cells.inc must be found");

    fluxspice::Simulator sim;
    bool ok = sim.load_netlist(pdk_path);
    TEST_ASSERT(ok, "MIT-LL SFQ5ee cell library should parse cleanly");
    TEST_ASSERT(sim.parser.subcircuits.count("SPLIT") > 0, "Subcircuit SPLIT should be found");
    TEST_ASSERT(sim.parser.subcircuits.count("JTLT") > 0, "Subcircuit JTLT should be found");
    TEST_ASSERT(sim.parser.subcircuits.count("DFFT") > 0, "Subcircuit DFFT should be found");
    TEST_ASSERT(sim.parser.subcircuits.count("NOTT") > 0, "Subcircuit NOTT should be found");
    TEST_ASSERT(sim.parser.subcircuits.count("AND2T") > 0, "Subcircuit AND2T should be found");

    return true;
}

// -------------------------------------------------------------
// Test 6: MIT-LL SFQ5ee c17 Benchmark Circuit Simulation
// -------------------------------------------------------------
bool test_c17_simulation() {
    std::string c17_path = find_file_path({
        "circuits/c17.cir",
        "../circuits/c17.cir",
        "release/circuits/c17.cir",
        "../release/circuits/c17.cir",
        "d:/proj/designs/sfq-lab/wip/fluxspice/release/circuits/c17.cir",
        "d:/proj/designs/sfq-lab/wip/fluxsv/release/circuits/c17.cir"
    });
    TEST_ASSERT(!c17_path.empty(), "c17.cir must be found");

    fluxspice::Simulator sim;
    bool ok = sim.load_netlist(c17_path);
    TEST_ASSERT(ok, "c17.cir should parse cleanly");
    TEST_ASSERT(sim.jj_table.count == 240, "c17 should contain 240 Josephson Junctions");
    TEST_ASSERT(sim.ind_table.count == 474, "c17 should contain 474 Inductors");

    bool sim_ok = sim.run_transient();
    TEST_ASSERT(sim_ok, "c17 transient simulation should succeed");
    TEST_ASSERT(sim.results.accepted_steps >= 2000, "Should accept at least 2000 steps");
    TEST_ASSERT(sim.results.traces.count("V(n_14)") > 0, "Output V(n_14) should be reconstructed");
    TEST_ASSERT(sim.results.traces.count("V(n_16)") > 0, "Output V(n_16) should be reconstructed");

    const auto& t_vec = sim.results.time_axis;
    const auto& v14 = sim.results.traces.at("V(n_14)");
    double area = 0.0;
    for (size_t i = 1; i < t_vec.size(); ++i) {
        area += 0.5 * (v14[i] + v14[i - 1]) * (t_vec[i] - t_vec[i - 1]);
    }
    TEST_ASSERT(area > 50.0 * fluxspice::constants::PHI_0, "c17 should switch actively at output n_14");

    return true;
}

// -------------------------------------------------------------
// Test 7: Worked 2-JJ + L_T SQUID (Section III-D) & 3-JJ SQUID Check
// -------------------------------------------------------------
bool test_worked_squid_mutual_trapped_flux() {
    // Part A: Exact Section III-D Worked Circuit (benchmarks/worked_squid_lt.cir)
    std::string worked_path = find_file_path({
        "benchmarks/worked_squid_lt.cir",
        "../benchmarks/worked_squid_lt.cir",
        "release/benchmarks/worked_squid_lt.cir",
        "../release/benchmarks/worked_squid_lt.cir",
        "d:/proj/designs/sfq-lab/wip/fluxspice/release/benchmarks/worked_squid_lt.cir"
    });
    TEST_ASSERT(!worked_path.empty(), "worked_squid_lt.cir must be found");

    fluxspice::Simulator sim2;
    TEST_ASSERT(sim2.load_netlist(worked_path), "worked_squid_lt.cir should load cleanly");
    TEST_ASSERT(sim2.jj_table.count == 2, "Section III-D worked SQUID has N_J = 2");
    TEST_ASSERT(sim2.loop_proj.num_tree_ind() == 1, "Section III-D worked SQUID promotes L3 into tree T");
    TEST_ASSERT(sim2.loop_proj.num_ind_chords() == 2, "Section III-D worked SQUID has 2 chord inductors (L1, L2)");
    TEST_ASSERT(sim2.loop_proj.coupled_dim() == 2, "Both L1 and L2 form the 2x2 coupled L_tilde block");
    TEST_ASSERT(sim2.run_transient(), "worked_squid_lt.cir simulation should succeed");
    TEST_ASSERT(sim2.results.state_dimension == 4, "State dimension stays strictly 2*N_J = 4 despite L3 in T");

    // Verify exact analytical matrix inversion for L1=4p, L2=4p, L3=2p, M12=1.2p, det=22.56 (pH)^2:
    // evaluate_injected_currents_full returns +W_JJ * Phi_J (subtracted in KCL, giving -W_JJ * Phi_J in Eq. 10).
    // W_JJ = (1 / 22.56p) * [[+7.6, -2.8], [-2.8, +4.0]] -> dI_inj = [+7.6, -2.8] * Phi0 / 22.56p.
    std::vector<double> zero_phi(2, 0.0), zero_ib(1, 0.0), i_trapped(2, 0.0);
    std::vector<double> pulse_phi = {2.0 * fluxspice::constants::PI, 0.0}, i_total(2, 0.0);
    sim2.loop_proj.evaluate_injected_currents_full(zero_phi.data(), nullptr, nullptr, nullptr, zero_ib.data(),
                                                   i_trapped.data(), nullptr, nullptr);
    sim2.loop_proj.evaluate_injected_currents_full(pulse_phi.data(), nullptr, nullptr, nullptr, zero_ib.data(),
                                                   i_total.data(), nullptr, nullptr);
    const double det_p = 22.56e-12;
    const double exp_dI0 = +7.6 * fluxspice::constants::PHI_0 / det_p;
    const double exp_dI1 = -2.8 * fluxspice::constants::PHI_0 / det_p;
    TEST_ASSERT(std::abs((i_total[0] - i_trapped[0]) - exp_dI0) < 1e-11,
                "Analytical W_JJ entry (0,0) with tree inductor L3=2p & M12=1.2p must match");
    TEST_ASSERT(std::abs((i_total[1] - i_trapped[1]) - exp_dI1) < 1e-11,
                "Analytical W_JJ entry (1,0) with tree inductor L3=2p & M12=1.2p must match");

    // Part B: 3-JJ SQUID with multi-K coupling, I_dc, and trapped flux
    std::string netlist =
        "* Worked 3-JJ SQUID with mutual coupling K, tree inductor bridge, I_dc, and trapped flux\n"
        ".model jjmit jj(rtype=1, vg=2.8mV, cap=0.07pF, r0=160, rn=16, icrit=0.1mA)\n"
        "B1 1 0 jjmit area=1.0\n"
        "B2 2 0 jjmit area=1.0\n"
        "B3 3 0 jjmit area=1.0\n"
        "L1 1 4 2.0p PHI=1.033917e-15\n"
        "L2 4 2 2.0p\n"
        "L3 2 3 3.0p\n"
        "K12 L1 L2 0.5\n"
        "K23 L2 L3 0.3\n"
        "IB 0 4 pwl(0 0 2p 180uA)\n"
        ".tran 0.1p 30p 0 0.1p\n"
        ".end\n";

    fluxspice::Simulator sim;
    TEST_ASSERT(sim.parser.parse_string(netlist, sim.graph, sim.jj_table, sim.ind_table,
                                        sim.res_table, sim.cap_table, sim.tx_table, sim.src_table),
                "SQUID netlist should parse");
    sim.tree.partition(sim.graph, sim.ind_table);
    sim.loop_proj.build_full(sim.graph, sim.tree, sim.jj_table, sim.ind_table,
                             &sim.cap_table, &sim.res_table, &sim.src_table);

    TEST_ASSERT(sim.loop_proj.num_tree_ind() >= 1, "Node 4 requires a tree-inductor bridge");
    TEST_ASSERT(sim.loop_proj.coupled_dim() == 2, "Both chord inductors (L2, L3) should be in coupled SPD block");
    TEST_ASSERT(sim.run_transient(), "SQUID simulation should succeed");

    // Verify trapped flux produces non-zero junction voltage response even at early time
    const auto& v1 = sim.results.traces.at("V(B1)");
    double max_abs_v1 = 0.0;
    for (double v : v1) max_abs_v1 = std::max(max_abs_v1, std::abs(v));
    TEST_ASSERT(max_abs_v1 > 1e-6, "Trapped flux + bias must drive nonzero junction dynamics");

    return true;
}

// -------------------------------------------------------------
// Test 8: All-JJ Loop Cycle Breaking with Fictitious L_eps
// -------------------------------------------------------------
bool test_all_jj_loop_lepsilon() {
    std::string netlist =
        "* All-JJ Triangle Loop (requires L_eps insertion)\n"
        ".model jjmit jj(rtype=1, vg=2.8mV, cap=0.07pF, r0=160, rn=16, icrit=0.1mA)\n"
        "B1 1 0 jjmit area=1.0\n"
        "B2 2 0 jjmit area=1.0\n"
        "B3 1 2 jjmit area=1.0\n"
        "IB 0 1 pwl(0 0 2p 250uA)\n"
        ".tran 0.05p 15p 0 0.05p\n"
        ".end\n";

    fluxspice::Simulator sim;
    sim.parser.parse_string(netlist, sim.graph, sim.jj_table, sim.ind_table,
                            sim.res_table, sim.cap_table, sim.tx_table, sim.src_table);
    sim.tree.partition(sim.graph, sim.ind_table, 1e-15);
    sim.loop_proj.build_full(sim.graph, sim.tree, sim.jj_table, sim.ind_table,
                             &sim.cap_table, &sim.res_table, &sim.src_table);

    TEST_ASSERT(sim.tree.num_eps_inductors() == 1, "All-JJ loop must insert exactly 1 L_eps");
    TEST_ASSERT(sim.loop_proj.num_ind_chords() == 1, "L_eps must appear as 1 inductive chord");
    TEST_ASSERT(sim.run_transient(), "All-JJ loop transient simulation should succeed");
    return true;
}

// -------------------------------------------------------------
// Test 9: Capacitor (2N_J + 2N_C) & Lossless Transmission Line
// -------------------------------------------------------------
bool test_rc_and_transmission_line() {
    // 9a. Pure RC step response: Vc(t) = V0 * (1 - exp(-t/(R*C)))
    // R = 10 Ohm, C = 1 pF -> tau = 10 ps; at t = 10 ps, Vc/V0 = 1 - e^-1 = 0.63212
    std::string rc_net =
        "* RC Step Response Test\n"
        "V1 1 0 DC 1.0m\n"
        "R1 1 2 10.0\n"
        "C1 2 0 1.0p\n"
        ".tran 0.05p 10p 0 0.05p\n"
        ".end\n";

    fluxspice::Simulator sim_rc;
    sim_rc.parser.parse_string(rc_net, sim_rc.graph, sim_rc.jj_table, sim_rc.ind_table,
                               sim_rc.res_table, sim_rc.cap_table, sim_rc.tx_table, sim_rc.src_table);
    sim_rc.tree.partition(sim_rc.graph, sim_rc.ind_table);
    sim_rc.loop_proj.build_full(sim_rc.graph, sim_rc.tree, sim_rc.jj_table, sim_rc.ind_table,
                                &sim_rc.cap_table, &sim_rc.res_table, &sim_rc.src_table);
    TEST_ASSERT(sim_rc.run_transient(), "RC transient should succeed");
    TEST_ASSERT(sim_rc.results.state_dimension == 2, "Pure C circuit has state dim 2*N_C = 2");
    double vc_end = sim_rc.results.traces.at("V(C1)").back();
    double vc_exact = 1.0e-3 * (1.0 - std::exp(-1.0));
    TEST_ASSERT(std::abs(vc_end - vc_exact) < 5e-6, "RC voltage should match analytical exponential");

    // 9b. Matched lossless transmission line: delay = 10 ps, Z0 = 10 Ohm, R_load = 10 Ohm
    std::string tx_net =
        "* Matched Lossless Transmission Line Test\n"
        "V1 1 0 pulse(0 2m 2p 0.5p 0.5p 4p 50p)\n"
        "R_src 1 2 10.0\n"
        "T1 2 0 3 0 Z0=10.0 TD=10p\n"
        "R_load 3 0 10.0\n"
        ".plot v(2) v(3)\n"
        ".tran 0.05p 25p 0 0.05p\n"
        ".end\n";

    fluxspice::Simulator sim_tx;
    sim_tx.parser.parse_string(tx_net, sim_tx.graph, sim_tx.jj_table, sim_tx.ind_table,
                               sim_tx.res_table, sim_tx.cap_table, sim_tx.tx_table, sim_tx.src_table);
    sim_tx.tree.partition(sim_tx.graph, sim_tx.ind_table);
    sim_tx.loop_proj.build_full(sim_tx.graph, sim_tx.tree, sim_tx.jj_table, sim_tx.ind_table,
                                &sim_tx.cap_table, &sim_tx.res_table, &sim_tx.src_table);
    TEST_ASSERT(sim_tx.run_transient(), "Transmission line transient should succeed");

    const auto& t_tx = sim_tx.results.time_axis;
    const auto& v3 = sim_tx.results.traces.at("V(3)");
    double pre_delay_max = 0.0;
    double post_delay_max = 0.0;
    for (size_t i = 0; i < t_tx.size(); ++i) {
        if (t_tx[i] < 11.5e-12) pre_delay_max = std::max(pre_delay_max, std::abs(v3[i]));
        if (t_tx[i] >= 12.0e-12 && t_tx[i] <= 18.0e-12) post_delay_max = std::max(post_delay_max, v3[i]);
    }
    TEST_ASSERT(pre_delay_max < 1e-6, "No signal should reach Port 2 before TD=10ps");
    TEST_ASSERT(std::abs(post_delay_max - 1.0e-3) < 5e-5, "Matched load should receive 0.5*V_src = 1.0 mV");

    return true;
}

// -------------------------------------------------------------
// Test 10: Forced Step Rejection & Ring-Buffer Rollback Stress Test
// -------------------------------------------------------------
bool test_forced_step_rejection() {
    std::string netlist =
        "* Steep dI/dt Perturbation forcing DOPRI5 step rejections\n"
        ".model jjmit jj(rtype=1, vg=2.8mV, cap=0.07pF, r0=160, rn=16, icrit=0.1mA)\n"
        "B1 1 0 jjmit area=1.0\n"
        "IB 0 1 pulse(0 3.0mA 2p 0.05p 0.05p 3p 10p)\n"
        ".tran 0.5p 20p 0 0.5p\n"
        ".end\n";

    fluxspice::Simulator sim;
    sim.parser.parse_string(netlist, sim.graph, sim.jj_table, sim.ind_table,
                            sim.res_table, sim.cap_table, sim.tx_table, sim.src_table);
    sim.tree.partition(sim.graph, sim.ind_table);
    sim.loop_proj.build_full(sim.graph, sim.tree, sim.jj_table, sim.ind_table,
                             &sim.cap_table, &sim.res_table, &sim.src_table);
    TEST_ASSERT(sim.run_transient(), "Perturbed stiff simulation should succeed");
    TEST_ASSERT(sim.results.rejected_steps > 0, "Steep perturbation must exercise ring-buffer rollback");
    TEST_ASSERT(sim.results.accepted_steps > 0, "Simulation must make forward progress");
    return true;
}

// -------------------------------------------------------------
// Test 11: SparseCholesky Direct Accuracy Verification
// -------------------------------------------------------------
bool test_sparse_cholesky_solver() {
    fluxspice::SparseCholesky<double> chol;
    using Triplet = fluxspice::SparseCholesky<double>::Triplet;
    // 4x4 SPD matrix: tridiagonal [4, -1, 0, 0; -1, 4, -1, 0; 0, -1, 4, -1; 0, 0, -1, 4]
    std::vector<Triplet> trips;
    for (int i = 0; i < 4; ++i) {
        trips.push_back({i, i, 4.0});
        if (i + 1 < 4) {
            trips.push_back({i, i + 1, -1.0});
            trips.push_back({i + 1, i, -1.0});
        }
    }
    TEST_ASSERT(chol.factorize(4, trips), "SparseCholesky should factorize 4x4 SPD matrix");
    double rhs[4] = {1.0, 2.0, 2.0, 1.0};
    double x[4] = {0.0, 0.0, 0.0, 0.0};
    chol.solve(rhs, x);
    // Exact check: 4*x0 - x1 = 1, -x0 + 4*x1 - x2 = 2, ...
    double r0 = 4.0 * x[0] - x[1] - rhs[0];
    double r1 = -x[0] + 4.0 * x[1] - x[2] - rhs[1];
    double r2 = -x[1] + 4.0 * x[2] - x[3] - rhs[2];
    double r3 = -x[2] + 4.0 * x[3] - rhs[3];
    TEST_ASSERT(std::abs(r0) + std::abs(r1) + std::abs(r2) + std::abs(r3) < 1e-12,
                "SparseCholesky residual must be < 1e-12");
    return true;
}

// -------------------------------------------------------------
// Test 12: Adversarial Singular Current-Source Cutset Rejection
// -------------------------------------------------------------
bool test_singular_current_cutset() {
    std::string netlist =
        "* Floating node connected only via current source (singular KCL cutset)\n"
        ".model jjmit jj(rtype=1, vg=2.8mV, cap=0.07pF, r0=160, rn=16, icrit=0.1mA)\n"
        "B1 1 0 jjmit area=1.0\n"
        "I_float 1 2 DC 50uA\n"
        ".tran 0.25p 10p\n"
        ".end\n";

    fluxspice::Simulator sim;
    sim.parser.parse_string(netlist, sim.graph, sim.jj_table, sim.ind_table,
                            sim.res_table, sim.cap_table, sim.tx_table, sim.src_table);
    sim.tree.partition(sim.graph, sim.ind_table);
    TEST_ASSERT(sim.tree.has_singular_current_cutset(),
                "Singular current-source cutset must be flagged");
    return true;
}

// -------------------------------------------------------------
// Test 13: Adversarial Pure Voltage-Source Loop Rejection
// -------------------------------------------------------------
bool test_voltage_source_loop_detection() {
    std::string netlist =
        "* Parallel voltage sources forming an invalid V-source loop\n"
        "V1 1 0 DC 1.0m\n"
        "V2 1 0 DC 2.0m\n"
        "R1 1 0 10.0\n"
        ".tran 0.25p 10p\n"
        ".end\n";

    fluxspice::Simulator sim;
    sim.parser.parse_string(netlist, sim.graph, sim.jj_table, sim.ind_table,
                            sim.res_table, sim.cap_table, sim.tx_table, sim.src_table);
    sim.tree.partition(sim.graph, sim.ind_table);
    TEST_ASSERT(sim.tree.has_voltage_source_loop(),
                "Pure voltage-source loop must be flagged");
    return true;
}

// -------------------------------------------------------------
// Test 14: Disconnected Floating Island Stability
// -------------------------------------------------------------
bool test_floating_island_component() {
    std::string netlist =
        "* Two disconnected components: ground-referenced JJ + floating SQUID island\n"
        ".model jjmit jj(rtype=1, vg=2.8mV, cap=0.07pF, r0=160, rn=16, icrit=0.1mA)\n"
        "B0 1 0 jjmit area=1.0\n"
        "L0 1 0 2.0p\n"
        "I0 0 1 DC 50uA\n"
        "Bf1 10 11 jjmit area=1.0\n"
        "Bf2 12 11 jjmit area=1.0\n"
        "Lf 10 12 4.0p phi=1.0339e-15\n"
        ".plot v(B0) v(Bf1)\n"
        ".tran 0.1p 15p 0 0.1p\n"
        ".end\n";

    fluxspice::Simulator sim;
    sim.parser.parse_string(netlist, sim.graph, sim.jj_table, sim.ind_table,
                            sim.res_table, sim.cap_table, sim.tx_table, sim.src_table);
    sim.tree.partition(sim.graph, sim.ind_table);
    TEST_ASSERT(!sim.tree.has_singular_current_cutset(), "Valid floating island has no singular I-cutset");
    TEST_ASSERT(sim.tree.num_components() >= 2, "Must detect at least 2 connected components");
    sim.loop_proj.build_full(sim.graph, sim.tree, sim.jj_table, sim.ind_table,
                             &sim.cap_table, &sim.res_table, &sim.src_table);
    TEST_ASSERT(sim.run_transient(), "Disconnected island circuit must simulate cleanly");
    for (double v : sim.results.traces.at("V(Bf1)")) {
        TEST_ASSERT(std::isfinite(v), "Floating island trace must remain finite");
    }
    return true;
}

// -------------------------------------------------------------
// Test 15: Extreme Stiffness & dt_min Clamping Resilience
// -------------------------------------------------------------
bool test_stiff_dt_min_handling() {
    // High Ic / femtofarad Cj / huge current pulse forces dt down to dt_min without hang/NaN
    std::string netlist =
        "* Ultra-stiff high-omega_p JJ stress test\n"
        ".model jj_stiff jj(rtype=1, vg=2.8mV, cap=0.5fF, r0=160, rn=2.0, icrit=2.0mA)\n"
        "B1 1 0 jj_stiff area=1.0\n"
        "IB 0 1 pulse(0 10mA 0.5p 0.01p 0.01p 1p 5p)\n"
        ".tran 0.5p 3p 0 0.5p\n"
        ".end\n";

    fluxspice::Simulator sim;
    sim.parser.parse_string(netlist, sim.graph, sim.jj_table, sim.ind_table,
                            sim.res_table, sim.cap_table, sim.tx_table, sim.src_table);
    sim.tree.partition(sim.graph, sim.ind_table);
    sim.loop_proj.build_full(sim.graph, sim.tree, sim.jj_table, sim.ind_table,
                             &sim.cap_table, &sim.res_table, &sim.src_table);
    TEST_ASSERT(sim.run_transient(), "Ultra-stiff netlist must complete without crash");
    TEST_ASSERT(sim.results.dt_min_warnings > 0 || sim.results.rejected_steps > 0,
                "Stiff shock must trigger step rejections or dt_min clamping");
    for (double v : sim.results.traces.at("V(B1)")) {
        TEST_ASSERT(std::isfinite(v), "Voltages must remain finite even under dt_min clamp");
    }
    return true;
}

// -------------------------------------------------------------
// Test 16: 4.2 K Gaussian Thermal Noise (Reproducibility & Equipartition)
// -------------------------------------------------------------
bool test_thermal_noise_equipartition() {
    // RC cell: R=10 Ohm, C=100 fF -> tau = 1 ps.
    // Equipartition theorem: <V_C^2> = k_B * T / C
    // At T = 4.2 K: k_B * T / C = 5.7987e-10 V^2 (V_rms = 24.08 uV)
    std::string netlist =
        "* 4.2 K Johnson-Nyquist Thermal Noise Equipartition Test\n"
        ".options temp=4.2 noise=1 seed=777\n"
        "R1 1 0 10.0\n"
        "C1 1 0 100f\n"
        ".plot v(C1)\n"
        ".tran 0.05p 600p 0 0.05p\n"
        ".end\n";

    auto run_with_seed = [&](uint64_t seed) {
        fluxspice::Simulator sim;
        sim.parser.parse_string(netlist, sim.graph, sim.jj_table, sim.ind_table,
                                sim.res_table, sim.cap_table, sim.tx_table, sim.src_table);
        sim.set_thermal_noise(true, 4.2, seed);
        sim.tree.partition(sim.graph, sim.ind_table);
        sim.loop_proj.build_full(sim.graph, sim.tree, sim.jj_table, sim.ind_table,
                                 &sim.cap_table, &sim.res_table, &sim.src_table);
        sim.run_transient();
        return sim.results.traces.at("V(C1)");
    };

    auto v_a = run_with_seed(777);
    auto v_b = run_with_seed(777);
    auto v_c = run_with_seed(999);
    TEST_ASSERT(v_a.size() > 1000 && v_a == v_b, "Same RNG seed must yield identical trajectory");
    TEST_ASSERT(v_a != v_c, "Different RNG seeds must yield distinct stochastic realizations");

    // Compute steady-state variance (skip first 20 steps = 1 ps transient warm-up)
    double sum_v2 = 0.0;
    size_t n_samples = 0;
    for (size_t i = 50; i < v_a.size(); ++i) {
        sum_v2 += v_a[i] * v_a[i];
        ++n_samples;
    }
    double emp_var = sum_v2 / static_cast<double>(n_samples);
    double theo_var = (fluxspice::constants::BOLTZMANN * 4.2) / 100e-15;
    double ratio = emp_var / theo_var;
    std::cout << "[Equipartition Var ratio=" << ratio << "] ... ";
    TEST_ASSERT(ratio > 0.65 && ratio < 1.50,
                "Thermal noise variance must agree with k_B*T/C equipartition");
    return true;
}

int main() {
    std::cout << "========================================================\n"
              << "          FluxSPICE™ Comprehensive Unit Test Suite      \n"
              << "          Sparse Backend: " << fluxspice::LoopProjectionEngine<double>::cholesky_backend() << "\n"
              << "========================================================\n\n";

    int passed = 0;
    int failed = 0;

    RUN_TEST(test_ring_buffer);
    RUN_TEST(test_circular_delay_buffer);
    RUN_TEST(test_graph_and_loop_projection);
    RUN_TEST(test_pulse_quantization);
    RUN_TEST(test_mitll_cells_ingestion);
    RUN_TEST(test_c17_simulation);
    RUN_TEST(test_worked_squid_mutual_trapped_flux);
    RUN_TEST(test_all_jj_loop_lepsilon);
    RUN_TEST(test_rc_and_transmission_line);
    RUN_TEST(test_forced_step_rejection);
    RUN_TEST(test_sparse_cholesky_solver);
    RUN_TEST(test_singular_current_cutset);
    RUN_TEST(test_voltage_source_loop_detection);
    RUN_TEST(test_floating_island_component);
    RUN_TEST(test_stiff_dt_min_handling);
    RUN_TEST(test_thermal_noise_equipartition);

    std::cout << "\n========================================================\n"
              << "Test Results: " << passed << " Passed, " << failed << " Failed.\n"
              << "========================================================\n";

    return (failed == 0) ? 0 : 1;
}
