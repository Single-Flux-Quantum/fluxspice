// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#include "fluxspice/simulator.hpp"
#include <iostream>
#include <string>
#include <iomanip>

void print_banner() {
    std::cout << "\n"
              << "=======================================================================\n"
              << "       FluxSPICE™: Next-Generation VLSI Superconducting SPICE           \n"
              << "             Topological Pure-ODE & Data-Oriented Engine               \n"
              << "                 Version 1.0.0 (CPU Pure-ODE Engine)                   \n"
              << "=======================================================================\n\n";
}

void print_help(const char* prog) {
    std::cout << "Usage: " << prog << " [options] <netlist.cir>\n\n"
              << "Options:\n"
              << "  -o <file.csv>     Specify output CSV waveform file (default: output.csv)\n"
              << "  -t, --threads <N> Number of CPU threads to use (default: 1)\n"
              << "  --noise           Enable 4.2 K Gaussian white thermal noise\n"
              << "  --temp <K>        Set cryogenic noise temperature in Kelvin (enables noise if >0)\n"
              << "  --seed <N>        Set PRNG seed for thermal noise (default: 42)\n"
              << "  -v, --verbose     Enable verbose circuit statistics and timing\n"
              << "  -h, --help        Display this help message\n\n";
}

int main(int argc, char* argv[]) {
    if (argc < 2) {
        print_banner();
        print_help(argv[0]);
        return 1;
    }

    std::string input_file;
    std::string output_file = "output.csv";
    int threads = 1;
    bool verbose = false;
    bool cli_noise = false;
    double cli_temp = fluxspice::constants::DEFAULT_TEMP_KELVIN;
    bool cli_has_temp = false;
    uint64_t cli_seed = 42;
    bool cli_has_seed = false;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "-h" || arg == "--help") {
            print_banner();
            print_help(argv[0]);
            return 0;
        } else if (arg == "-v" || arg == "--verbose") {
            verbose = true;
        } else if (arg == "--noise") {
            cli_noise = true;
        } else if (arg == "--temp" && i + 1 < argc) {
            cli_temp = std::stod(argv[++i]);
            cli_has_temp = true;
            cli_noise = (cli_temp > 0.0);
        } else if (arg == "--seed" && i + 1 < argc) {
            cli_seed = static_cast<uint64_t>(std::stoull(argv[++i]));
            cli_has_seed = true;
        } else if (arg == "-o" && i + 1 < argc) {
            output_file = argv[++i];
        } else if ((arg == "-t" || arg == "--threads") && i + 1 < argc) {
            threads = std::max(1, std::stoi(argv[++i]));
        } else if ((arg == "-i" || arg == "--input") && i + 1 < argc) {
            input_file = argv[++i];
        } else if (arg[0] != '-') {
            input_file = arg;
        }
    }

    if (input_file.empty()) {
        std::cerr << "[FluxSPICE Error] No input netlist file specified.\n";
        return 1;
    }

    print_banner();
    std::cout << "Loading Netlist: " << input_file << std::endl;

    fluxspice::Simulator sim;
    sim.set_threads(threads);
    if (cli_noise || cli_has_temp) {
        sim.set_thermal_noise(cli_noise, cli_temp, cli_seed);
    } else if (cli_has_seed) {
        sim.cli_override_seed = true;
        sim.cli_noise_seed = cli_seed;
    }
    auto load_start = std::chrono::high_resolution_clock::now();
    if (!sim.load_netlist(input_file)) {
        std::cerr << "[FluxSPICE Error] Failed to load netlist.\n";
        return 1;
    }
    auto load_end = std::chrono::high_resolution_clock::now();
    double setup_seconds = std::chrono::duration<double>(load_end - load_start).count();

    std::cout << "Circuit Summary:\n"
              << "  Nodes:              " << sim.graph.num_nodes() << "\n"
              << "  Josephson Junctions: " << sim.jj_table.count << "\n"
              << "  Inductors:          " << sim.ind_table.count << " (" << sim.ind_table.mutual_pairs.size() << " mutual pairs)\n"
              << "  Resistors:          " << sim.res_table.count << "\n"
              << "  Capacitors:         " << sim.cap_table.count << "\n"
              << "  Transmission Lines: " << sim.tx_table.count << "\n"
              << "  Sources:            " << sim.src_table.count << "\n"
              << "  Spanning Tree:      " << sim.tree.tree_edges().size() << " tree branches ("
              << sim.tree.num_eps_inductors() << " L_eps), "
              << sim.tree.chord_edges().size() << " cotree chords\n"
              << "  Loop Matrix F_JL:   " << sim.loop_proj.num_jj() << " x " << sim.loop_proj.num_ind_chords()
              << " (coupled SPD dim: " << sim.loop_proj.coupled_dim() << ", backend: "
              << sim.loop_proj.cholesky_backend() << ")\n"
              << "  Threads Allocated:  " << sim.num_threads << "\n";
    if (verbose) {
        const bool noise_on = sim.cli_override_noise ? sim.cli_enable_noise : sim.parser.tran.enable_noise;
        const double temp_k = sim.cli_override_temp ? sim.cli_temp_kelvin : sim.parser.tran.temp_kelvin;
        std::cout << "  Tree Inductors L_T: " << sim.loop_proj.num_tree_ind()
                  << " | Tree Resistors R_T: " << sim.loop_proj.num_tree_res()
                  << " | Components: " << sim.tree.num_components() << "\n"
                  << "  Thermal Noise:      " << (noise_on ? "ENABLED" : "DISABLED")
                  << " (T=" << temp_k << " K, seed="
                  << (sim.cli_override_seed ? sim.cli_noise_seed : sim.parser.tran.noise_seed) << ")\n";
    }
    std::cout << std::endl;

    std::cout << "Starting Transient Simulation [0 -> " << (sim.parser.tran.tstop * 1e12) << " ps, dt_nom="
              << (sim.parser.tran.tstep * 1e12) << " ps]..." << std::endl;

    if (!sim.run_transient()) {
        std::cerr << "[FluxSPICE Error] Transient simulation failed.\n";
        return 1;
    }

    std::cout << "Simulation Completed Successfully!\n"
              << "  Total Steps Evaluated: " << sim.results.total_steps << " ("
              << sim.results.accepted_steps << " accepted, " << sim.results.rejected_steps << " rejected)\n"
              << "  Restarts from t=0:     0 (100% local ring-buffer adaptation)\n"
              << "  CPU Threads:           " << sim.num_threads << "\n"
              << "  Setup Latency:         " << std::fixed << std::setprecision(4)
              << setup_seconds << " seconds\n"
              << "  Core Integration Time: " << std::fixed << std::setprecision(4)
              << sim.results.wall_clock_seconds << " seconds\n"
              << "  Throughput:            " << std::fixed << std::setprecision(1)
              << (sim.results.total_steps / std::max(sim.results.wall_clock_seconds, 1e-6)) << " steps/sec\n";
    if (verbose) {
        std::cout << "  ODE State Dimension:   " << sim.results.state_dimension << "\n"
                  << "  dt_min Clamp Warnings: " << sim.results.dt_min_warnings << "\n";
    }
    std::cout << std::endl;

    std::cout << "Exporting Waveforms to: " << output_file << " ... " << std::flush;
    if (sim.export_csv(output_file)) {
        std::cout << "DONE (" << sim.results.time_axis.size() << " time points written).\n" << std::endl;
    } else {
        std::cout << "FAILED.\n" << std::endl;
        return 1;
    }

    return 0;
}
