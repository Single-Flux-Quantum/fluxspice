# FluxSPICE Open-Source Distribution (`v1.0.0`)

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
├── tests/test_all.cpp              # 27 unit, physics, noise, parser, & adversarial regression tests
├── bin/
│   ├── fluxspice-cli               # Pre-built Linux x86_64 simulation binary (Eigen::SimplicialLLT + OpenMP)
│   └── test_fluxspice              # Pre-built Linux x86_64 27-test regression binary
├── circuits/                       # 12 clean MIT-LL SFQ5ee benchmark decks + ColdFlux RSFQlib v2.1 PTL library
│   ├── shift_register_left.cir     # 225 nodes, 108 JJs, 192 L (500 ps)
│   ├── gray_counter.cir            # 227 nodes, 116 JJs, 196 L (500 ps)
│   ├── c17.cir                     # 523 nodes, 240 JJs, 474 L (500 ps)
│   ├── alu.cir                     # 1,268 nodes, 626 JJs, 1,119 L (500 ps)
│   ├── carry_lookahead_4b.cir      # 2,469 nodes, 1,079 JJs, 2,022 L (802 ps)
│   ├── brent_kung_4b.cir           # 2,769 nodes, 1,191 JJs, 2,258 L (722 ps)
│   ├── kogge_stone_4b.cir          # 3,303 nodes, 1,427 JJs, 2,701 L (802 ps)
│   ├── brent_kung_8b.cir           # 7,331 nodes, 3,175 JJs, 5,999 L (882 ps)
│   ├── kogge_stone_8b.cir          # 10,963 nodes, 4,773 JJs, 8,993 L (1,122 ps)
│   ├── c432.cir                    # 40,103 nodes, 20,258 JJs, 36,066 L (500 ps)
│   ├── c880.cir                    # 44,432 nodes, 21,816 JJs, 39,980 L (500 ps)
│   ├── c6288.cir                   # 630,899 nodes, 317,934 JJs, 565,163 L (500 ps)
│   └── mitll_sfq5ee_cells.inc      # ColdFlux RSFQlib v2.1 PTL subcircuit cell definitions
├── benchmarks/                     # Reproducibility package & measured telemetry
│   ├── reproduce_benchmarks.py     # Cross-platform runner across all 12 decks + validation cases
│   ├── paper_metrics_final.json    # Measured 1T/2T/4T/8T core/wall, RSS, 10 fs fidelity & batch telemetry
│   ├── bench_12_release.json       # Apples-to-apples JoSIM v2.7 vs. FluxSPICE raw data (matched probes)
│   ├── single_sfq.cir              # Single-SFQ 1-Phi0 action quantization deck (1.000000 Phi0)
│   ├── worked_squid_lt.cir         # Worked 2-JJ + tree inductor L3 + mutual coupling + trapped flux deck
│   └── c17_perturbed_shock.cir     # 12 mV, 50 fs rise-time voltage shock step-rejection stress deck
├── pdk/
│   ├── mitll_sfq5ee_cells.inc      # MIT-LL SFQ5ee PDK standard cell SPICE library
│   └── mitll_sfq5ee.json           # PDK electrical and process parameter deck
├── docs/
│   ├── REPORT.md                   # Detailed regression benchmark and simulation report
│   └── figures/                    # Runtime, RSS, multi-core scaling, throughput & waveform overlay figures
├── run_samples.bat                 # Automated Windows sample simulation script (uses build\ or bin\)
└── run_samples.sh                  # Automated Unix/Linux sample simulation script
```

---

## 2. Building from Source (C++20 / CMake)

FluxSPICE builds cleanly on Linux, macOS, and Windows with any C++20 compiler (`g++`, `clang++`, or MSVC) and supports three sparse linear solver backends (`Eigen::SimplicialLLT` [recommended default], built-in zero-dependency `Native-Sparse-LDLT`, and optional LGPL `SuiteSparse/CHOLMOD`):

```bash
# Default Release build (uses SuiteSparse/CHOLMOD if found, else Eigen::SimplicialLLT, else Native-Sparse-LDLT)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel

# Force built-in zero-dependency Native-Sparse-LDLT backend
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_DISABLE_FIND_PACKAGE_CHOLMOD=ON -DCMAKE_DISABLE_FIND_PACKAGE_Eigen3=ON
cmake --build build --parallel
```

> **Note on Pre-Built Binaries:** `bin/fluxspice-cli` and `bin/test_fluxspice` are stripped Linux x86_64 binaries compiled with `g++` + OpenMP + `Eigen::SimplicialLLT`. Windows and macOS users should compile natively using the CMake commands above (and then run `run_samples.bat` or `benchmarks/reproduce_benchmarks.py`, which automatically prefer `build/` binaries).

---

## 3. Running Simulations & Reproducing Benchmark Results

### Run All 27 Verification, Physics, Noise & Adversarial Tests
From inside the `release/` directory:
```bash
./bin/test_fluxspice
```
Or from a fresh CMake build:
```bash
./build/test_fluxspice
```
All **27 tests** verify: three-slot ring-buffer rollback, cubic Hermite delay-buffer interpolation, spanning-tree/cotree partitioning, $1\,\Phi_0$ single-SFQ action quantization, MIT-LL SFQ5ee library ingestion, ISCAS-85 `c17` solve, worked 2-JJ/$L_{\mathcal{T}}$ SQUID with mutual inductance and trapped flux, $L_\varepsilon$ all-JJ loop breaking, RC & lossless transmission-line dynamics, forced step rejection, sparse Cholesky solve, singular current-cutset and V-loop rejection, floating-island decoupling, stiff $h_{\min}$ clamping, non-finite (`NaN`/`Inf`) rejection, subcircuit `K` expansion & order-independent mutual binding, non-SPD multi-winding mutual rejection, tree-inductor mutual voltage drops, `P` phase sources & `V(a,b)`/`I(L/R/B/I)` probes, case-insensitive nodes & bare positional JJ area scaling, JoSIM `.print NODEV`/`DEVV`/`DEVI`/`PHASE` directives, short T-line $\Delta t_{\max}$ clamping & `tstart` gating, noiseless transmission-line ports, and 4.2 K Johnson–Nyquist equipartition across shunt, series, and subgap JJ quasiparticle conductances.

### Run Sample Verification Workflows
```bash
./run_samples.sh
```

### Reproduce Full 12-Deck Benchmark Telemetry
```bash
python3 benchmarks/reproduce_benchmarks.py --threads 1 2 4 8 --timeout 1800
```
Pass `--josim /path/to/josim-cli` to run apples-to-apples wall-time and peak RSS comparisons against Release JoSIM v2.7 with matched `.plot`/`.print` probe directives and matched timeouts. Full measured tables and waveform fidelity against a `10 fs` refined JoSIM reference are published in [`docs/REPORT.md`](docs/REPORT.md).

### Standalone CLI Usage
```bash
./bin/fluxspice-cli -v -t 4 -o output.csv circuits/c17.cir
```
Options:
- `-o <file.csv>`: Specify output CSV waveform file (default: `output.csv`)
- `-t, --threads <N>`: Set number of OpenMP threads (default: `1`)
- `--noise`: Enable 4.2 K Johnson–Nyquist thermal noise on physical resistors and dynamic JJ quasiparticle conductances $G_{\mathrm{qp}}(V)$
- `--temp <K>`: Noise temperature in Kelvin (default: `4.2`)
- `--seed <N>`: RNG seed for reproducible thermal noise trajectories
- `-v, --verbose`: Display full topology, spanning-tree/cotree partition, and step telemetry
- `-h, --help`: Print help banner and options

Supported SPICE / JoSIM netlist features include hierarchical `.subckt`, scoped `.param`, `.model` (`rtype=0/1`), `B`/`L`/`K`/`R`/`C`/`T`/`I`/`V`/`P` devices, case-insensitive node names, bare positional JJ area scaling, `.plot`/`.print` probes (`V(n)`, `V(n1,n2)`, `P(B)`, `I(L/R/B/I)`), and JoSIM `.print NODEV`/`DEVV`/`DEVI`/`PHASE` directives.
