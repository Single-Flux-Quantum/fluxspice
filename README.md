# FluxSPICE Open-Source Distribution (`v1.0.0-tasc`)

> **License:** [Apache License 2.0](LICENSE)  
> **Target:** Superconducting VLSI Circuits (RSFQ, ERSFQ, AQFP)  
> **Engine:** Pure-ODE Phase-State Formulation with Spanning-Tree Loop Projection, Data-Oriented SoA Tables, and Three-Slot Ring-Buffer Rollback  

---

## 1. Repository Structure

```text
release/
├── LICENSE                         # Apache License 2.0
├── CMakeLists.txt                  # C++20 CMake build script (Eigen3 / Native-Sparse-LDLT / optional CHOLMOD)
├── src/                            # FluxSPICE simulator & CLI C++20 implementation
├── include/fluxspice/              # Header-only graph, ODE stepper, device tables, & SPICE parser
├── tests/test_all.cpp              # 16 unit, analytical, topological, thermal-noise, & circuit tests
├── bin/
│   ├── fluxspice-cli.exe           # Pre-built Windows simulation binary (Eigen::SimplicialLLT + OpenMP)
│   ├── test_fluxspice.exe          # Pre-built Windows 16-test regression binary
│   └── libomp.dll                  # OpenMP multi-threading runtime (Windows)
├── circuits/                       # Exact 12 MIT-LL SFQ5ee benchmark decks + PDK cell library
│   ├── shift_register_left.cir     # 35 nodes, 12 JJs, 24 L
│   ├── gray_counter.cir            # 82 nodes, 35 JJs, 75 L
│   ├── c17.cir                     # 169 nodes, 81 JJs, 177 L
│   ├── carry_lookahead_4b.cir      # 199 nodes, 81 JJs, 200 L
│   ├── alu.cir                     # 231 nodes, 101 JJs, 208 L
│   ├── kogge_stone_4b.cir          # 407 nodes, 186 JJs, 426 L
│   ├── brent_kung_4b.cir           # 427 nodes, 201 JJs, 461 L
│   ├── kogge_stone_8b.cir          # 1,015 nodes, 478 JJs, 1,054 L
│   ├── brent_kung_8b.cir           # 1,051 nodes, 505 JJs, 1,117 L
│   ├── c432.cir                    # 15,586 nodes, 7,774 JJs, 16,047 L
│   ├── c880.cir                    # 16,114 nodes, 8,013 JJs, 17,030 L
│   ├── c6288.cir                   # 245,754 nodes, 122,860 JJs, 252,872 L
│   └── mitll_sfq5ee_cells.inc      # MIT-LL SFQ5ee subcircuit cell definitions
├── benchmarks/                     # Versioned paper reproducibility package (IEEE TAS)
│   ├── reproduce_benchmarks.py     # Automated runner across all 12 decks + validation cases
│   ├── paper_metrics_final.json    # Raw 1T/2T/4T/8T core & wall telemetry for Tables I–IV
│   ├── bench_12_release.json       # Release JoSIM v2.7.9e94f84 vs. FluxSPICE raw data (Table V)
│   ├── single_sfq.cir              # Single-SFQ 1-Phi0 action quantization deck
│   ├── worked_squid_lt.cir         # Section II-C worked 2-JJ + tree inductor L3 + mutual + trapped flux deck
│   └── c17_perturbed_shock.cir     # Fast 50 fs rise-time 12 mA dI/dt step-rejection stress deck
├── pdk/
│   ├── mitll_sfq5ee_cells.inc      # MIT-LL SFQ5ee PDK standard cell SPICE library
│   └── mitll_sfq5ee.json           # PDK electrical and process parameter deck
├── docs/
│   ├── REPORT.md                   # Detailed regression benchmark and simulation report
│   └── figures/                    # Multi-core scaling & throughput benchmark figures
├── run_samples.bat                 # Automated Windows sample simulation script
└── run_samples.sh                  # Automated Unix/Linux sample simulation script
```

---

## 2. Building from Source (C++20 / CMake)

FluxSPICE builds cleanly with any C++20 compiler (`clang++`, `g++`, or MSVC) and supports three sparse linear solver backends (`Eigen::SimplicialLLT` [default], built-in zero-dependency `Native-Sparse-LDLT`, and optional LGPL `SuiteSparse/CHOLMOD`):

```bash
# Default Release build (uses SuiteSparse/CHOLMOD if found, else Eigen::SimplicialLLT, else Native-Sparse-LDLT)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel

# Force built-in zero-dependency Native-Sparse-LDLT backend
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_DISABLE_FIND_PACKAGE_CHOLMOD=ON -DCMAKE_DISABLE_FIND_PACKAGE_Eigen3=ON
cmake --build build --parallel
```

---

## 3. Running Simulations & Reproducing Paper Results

### Run All 16 Verification & Topological Invariant Tests:
```cmd
.\bin\test_fluxspice.exe
```
Or from a fresh CMake build: `.\build\test_fluxspice.exe` (verifies all 16 checks: ring-buffer rollback, Hermite interpolation, spanning-tree partitioning, $1\,\Phi_0$ action quantization, MIT-LL SFQ5ee ingestion, ISCAS-85 `c17` solve, worked 2-JJ/$L_{\mathcal{T}}$ SQUID analytical check, singular cutset/V-loop rejection, floating-island decoupling, extreme $I_c/L$ stiffness $h_{\min}$ clamping, and 4.2 K Johnson–Nyquist equipartition).

### Reproduce Paper Benchmark Tables & Raw Telemetry:
```bash
python benchmarks/reproduce_benchmarks.py --threads 1 2 4 8
```
Pass `--josim /path/to/josim-cli` to run side-by-side wall-time comparison against Release JoSIM.

### Standalone CLI Usage:
```bash
./bin/fluxspice-cli -v -t 4 -o output.csv circuits/c17.cir
```
Options:
- `-o <file.csv>`: Specify output CSV waveform file (default: `output.csv`)
- `-t, --threads <N>`: Set number of OpenMP threads (default: `1`)
- `--noise`: Enable 4.2 K Johnson–Nyquist shunt thermal noise current sources
- `--temp <K>`: Noise temperature in Kelvin (default: `4.2`)
- `--seed <N>`: RNG seed for reproducible thermal noise trajectories
- `-v, --verbose`: Display full topology, spanning-tree/cotree partition, and step telemetry
- `-h, --help`: Print help banner and options
