// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include "fluxspice/core/constants.hpp"
#include "fluxspice/core/ring_buffer.hpp"
#include "fluxspice/parser/spice_parser.hpp"
#include "fluxspice/graph/multigraph.hpp"
#include "fluxspice/graph/spanning_tree.hpp"
#include "fluxspice/graph/loop_projection.hpp"
#include "fluxspice/ode/ode_state.hpp"
#include "fluxspice/ode/rk45_dormand_prince.hpp"
#include <string>
#include <vector>
#include <unordered_map>
#include <chrono>

namespace fluxspice {

struct SimulationResults {
    std::vector<double> time_axis;
    std::unordered_map<std::string, std::vector<double>> traces; // variable_name -> vector of values
    
    // Performance metrics
    double wall_clock_seconds = 0.0;
    size_t total_steps = 0;
    size_t accepted_steps = 0;
    size_t rejected_steps = 0;
    size_t dt_min_warnings = 0;
    size_t state_dimension = 0;
};

class Simulator {
public:
    CircuitMultigraph graph;
    JJTable<double> jj_table;
    InductorTable<double> ind_table;
    ResistorTable<double> res_table;
    CapacitorTable<double> cap_table;
    TransmissionLineTable<double> tx_table;
    SourceTable<double> src_table;

    SpiceParser parser;
    SpanningTree tree;
    LoopProjectionEngine<double> loop_proj;

    SimulationResults results;
    int num_threads = 1;
    bool cli_override_noise = false;
    bool cli_enable_noise = false;
    bool cli_override_temp = false;
    double cli_temp_kelvin = constants::DEFAULT_TEMP_KELVIN;
    bool cli_override_seed = false;
    uint64_t cli_noise_seed = 42;

    void set_threads(int threads);
    void set_thermal_noise(bool enable, double temp_k = constants::DEFAULT_TEMP_KELVIN, uint64_t seed = 42);
    bool load_netlist(const std::string& filepath);
    bool run_transient();
    bool export_csv(const std::string& output_csv_path) const;
};

} // namespace fluxspice
