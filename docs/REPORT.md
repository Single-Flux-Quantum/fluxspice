# FluxSPICE™ Open-Source Simulation & Regression Report (`v1.0.0-tasc`)
> **License:** Apache License 2.0 (`LICENSE`)  > **Test Suite Status:** **16/16 Unit & Adversarial Tests PASSED** (`Eigen::SimplicialLLT`, `Native-Sparse-LDLT`, `SuiteSparse/CHOLMOD`)  > **Baseline Engine:** Release JoSIM v2.7 (`v2.7.9e94f84`, commit `a7aaafc` baseline, `clang++ -O3 -DNDEBUG` with KLU)  > **Data Integrity:** **100% Measured Hardware Data** (Intel Core i7-1165G7, 4 cores / 8 threads, 64 GB DDR4-3200)

---
## 1. Executive Summary

- **Topological Pure-ODE Formulation:** Two-pass spanning-tree loop projection eliminates chord and promoted tree inductors $\mathcal{L}_{\mathcal{T}} \subset \mathcal{T}$ algebraically into $\tilde{\mathbf{L}}_L = \mathbf{B}^T \mathbf{L}_{\mathrm{all}} \mathbf{B} \succ 0$, reducing ODE dimension to $\dim(\mathbf{y}) = 2N_J + 2N_C + N_{R,\mathcal{T}}$ (strictly independent of $N_L$).
- **Zero-Restart Convergence:** Across all **13 benchmark runs** (12 nominal + perturbed `c17` shock), **27,228** evaluated steps (**26,247** accepted, **981** local rollbacks) complete with **0 global restarts from $t=0$**.
- **Measured Speedup & Memory vs. Release JoSIM v2.7:** Across the **11 finite JoSIM completions**, FluxSPICE achieves **6.69×** geometric-mean 1T core speedup (`2.33×` to `18.30×`), **2.39×** 1T wall speedup, and **2.62×** 4T wall speedup (up to **31.69×** on `c880` with **78.6×** lower RSS). On `c6288` (`122,860` JJs), FluxSPICE completes in `135.72 s` 1T core (`72.26 s` 4T wall, `317.1 MB` RSS) while JoSIM times out (`>180 s`, `9,349.3 MB` RSS).
- **Waveform Fidelity ($10\text{ fs}$ Reference):** Across all 9 benchmarks $\le 505$ JJs vs. $10\text{ fs}$ JoSIM, $V_{\mathrm{RMSE}} = 7.02\text{ to }13.98\text{ \textmu V}$, integrated flux error $\le 0.0035\,\Phi_0$ ($<0.004\%$), and mean peak timing offset $\Delta t = 0.0570\text{ to }0.0644\text{ ps}$.

---
## 2. Structural Complexity Across All 12 Unified Benchmarks

| Deck | Function / Tier | Nodes | JJs ($N_J$) | Inductors ($N_L$) | Resistors | Sources | Tree / Chords | $\mathbf{F}_{JL}$ |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| `shift_register_left.cir` | SFQ Shift Register (Tier 1 (Gate)) | 35 | 12 | 24 | 13 | 12 | 34 / 27 | 12 × 9 |
| `gray_counter.cir` | Gray Code Counter (Tier 1 (Control)) | 82 | 35 | 75 | 35 | 25 | 81 / 89 | 35 × 35 |
| `c17.cir` | ISCAS-85 c17 (Tier 1 (Logic)) | 169 | 81 | 177 | 83 | 51 | 168 / 224 | 81 × 98 |
| `carry_lookahead_4b.cir` | 4-bit CLA Adder (Tier 2 (Arithmetic)) | 199 | 81 | 200 | 82 | 55 | 198 / 220 | 81 × 86 |
| `alu.cir` | SFQ ALU Core (Tier 2 (Datapath)) | 231 | 101 | 208 | 109 | 58 | 230 / 246 | 101 × 93 |
| `kogge_stone_4b.cir` | 4-bit Kogge-Stone (Tier 2 (Prefix)) | 407 | 186 | 426 | 187 | 108 | 406 / 501 | 186 × 209 |
| `brent_kung_4b.cir` | 4-bit Brent-Kung (Tier 2 (Prefix)) | 427 | 201 | 461 | 202 | 113 | 426 / 551 | 201 × 239 |
| `kogge_stone_8b.cir` | 8-bit Kogge-Stone (Tier 2 (Prefix)) | 1,015 | 478 | 1,054 | 479 | 264 | 1,014 / 1,261 | 478 × 521 |
| `brent_kung_8b.cir` | 8-bit Brent-Kung (Tier 2 (Prefix)) | 1,051 | 505 | 1,117 | 506 | 273 | 1,050 / 1,351 | 505 × 575 |
| `c432.cir` | ISCAS-85 c432 (Tier 5 (Sign-Off)) | 15,586 | 7,774 | 16,047 | 7,781 | 4,007 | 15,585 / 20,024 | 7,774 × 8,280 |
| `c880.cir` | ISCAS-85 c880 (Tier 5 (Stress)) | 16,114 | 8,013 | 17,030 | 8,039 | 4,145 | 16,113 / 21,114 | 8,013 × 9,017 |
| `c6288.cir` | ISCAS-85 c6288 (Tier 5 (VLSI)) | 245,754 | 122,860 | 252,872 | 122,892 | 61,479 | 245,753 / 314,350 | 122,860 × 130,044 |
| **TOTAL (12 Decks)** | **Unified Benchmark Corpus** | **281,070** | **140,327** | **289,691** | **140,408** | **70,590** | **—** | **100% Verified** |

---
## 3. Multi-Core Core Integration Latency (1, 2, 4, 8 Threads, $500\text{ ps}$ Window)

| Benchmark | $N_J$ | Steps | $T_1$ [s] | $T_2$ [s] | $T_4$ [s] | $T_8$ [s] | $S_4$ | $S_8$ | Peak [steps/s] |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `shift_register_left` | 12 | 2,002 | 0.0175 | 0.0186 | 0.0188 | 0.0186 | 0.93× | 0.94× | 114,539.4 |
| `gray_counter` | 35 | 2,003 | 0.0283 | 0.0287 | 0.0290 | 0.0288 | 0.98× | 0.98× | 70,777.1 |
| `c17` | 81 | 2,006 | 0.0579 | 0.0658 | 0.0601 | 0.0584 | 0.96× | 0.99× | 34,661.6 |
| `carry_lookahead_4b` | 81 | 2,003 | 0.0576 | 0.0544 | 0.0625 | 0.0503 | 0.92× | 1.15× | 39,832.4 |
| `alu` | 101 | 2,004 | 0.0738 | 0.0629 | 0.0611 | 0.0627 | 1.21× | 1.18× | 32,800.4 |
| `kogge_stone_4b` | 186 | 2,006 | 0.1085 | 0.1030 | 0.1136 | 0.2326 | 0.96× | 0.47× | 19,473.6 |
| `brent_kung_4b` | 201 | 2,004 | 0.1266 | 0.1147 | 0.1312 | 0.1925 | 0.96× | 0.66× | 17,470.1 |
| `kogge_stone_8b` | 478 | 2,006 | 0.2580 | 0.2263 | 0.2733 | 0.8739 | 0.94× | 0.30× | 8,865.2 |
| `brent_kung_8b` | 505 | 2,004 | 0.3547 | 0.4169 | 0.2846 | 0.6118 | 1.25× | 0.58× | 7,041.5 |
| `c432` | 7,774 | 2,009 | 4.4954 | 3.1270 | 3.1383 | 3.3358 | 1.43× | 1.35× | 642.5 |
| `c880` | 8,013 | 2,003 | 4.0639 | 2.7174 | 2.2170 | 1.8984 | 1.83× | 2.14× | 1,055.1 |
| `c6288` | 122,860 | 2,949 | 135.7187 | 76.2570 | 70.4110 | 63.8942 | 1.93× | 2.12× | 46.2 |
| **Totals** | **140,327** | **24,999** | **145.3609** | **83.1927** | **76.8005** | **71.2580** | **1.89×** | **2.04×** | **114,539.4** |

---
## 4. Release JoSIM v2.7 Comparison & Peak Resident Memory (PSAPI RSS)

| Benchmark | $N_J$ | JoSIM Outcome / Wall [s] | JoSIM RSS | FluxSPICE RSS (Ratio) | 1T Speedup ($S_{\mathrm{core}}$ / $S_{\mathrm{wall}}$) | 4T Wall Speedup |
|:---|---:|:---|---:|---:|---:|---:|
| `shift_register_left` | 12 | OK (0.1296 s) | 11.1 MB | 6.1 MB (1.8×) | 7.41× / 1.46× | 1.40× |
| `gray_counter` | 35 | OK (0.3162 s) | 17.5 MB | 6.7 MB (2.6×) | 11.17× / 1.55× | 1.61× |
| `c17` | 81 | OK (0.1843 s) | 7.5 MB | 6.0 MB (1.2×) | 3.18× / 2.07× | 2.06× |
| `carry_lookahead_4b` | 81 | OK (0.7351 s) | 32.3 MB | 8.4 MB (3.8×) | 12.76× / 1.69× | 1.67× |
| `alu` | 101 | OK (0.2026 s) | 7.6 MB | 6.0 MB (1.3×) | 2.75× / 1.90× | 2.20× |
| `kogge_stone_4b` | 186 | OK (1.5122 s) | 60.9 MB | 12.1 MB (5.0×) | 13.94× / 1.48× | 1.49× |
| `brent_kung_4b` | 201 | OK (0.3312 s) | 8.2 MB | 6.1 MB (1.3×) | 2.62× / 2.20× | 2.09× |
| `kogge_stone_8b` | 478 | OK (4.2912 s) | 137.7 MB | 22.4 MB (6.2×) | 16.63× / 1.59× | 1.33× |
| `brent_kung_8b` | 505 | OK (0.8248 s) | 11.6 MB | 7.1 MB (1.6×) | 2.33× / 2.13× | 2.56× |
| `c432` | 7,774 | OK (22.6649 s) | 88.5 MB | 27.2 MB (3.2×) | 5.04× / 4.88× | 6.84× |
| `c880` | 8,013 | OK (74.3756 s) | 2137.9 MB | 27.2 MB (78.5×) | 18.30× / 17.73× | 31.69× |
| `c6288` | 122,860 | TIMEOUT(>180s) | 9349.3 MB | 317.1 MB (29.5×) | 135.72 s (1T) | 72.26 s (wall) |
| **Summary** | **12–122,860** | **11 OK / 1 T/O** | **7.5–9,349.3 MB** | **6.0–317.1 MB** | **GM 6.69× / 2.39×** | **GM 2.62×** |

---
## 5. Benchmark Figures

### 5.1 Runtime & Peak Resident Memory Scaling

![Runtime & Memory Scaling](figures/benchmark_runtime.png)

### 5.2 Tier 1 & Tier 2 Multi-Core Parallel Scaling

![Multi-Core Scaling](figures/multithreading_scaling.png)

### 5.3 Core Throughput vs. Junction Count

![Throughput Scaling](figures/throughput_scaling.png)

### 5.4 Single-SFQ Quantization & 10 fs Waveform Overlay

![SFQ Quantization & ALU Overlay](figures/sfq_pulse_waveform.png)

---
## 6. References

1. **JoSIM:** J. A. Delport et al., *"JoSIM—Superconductor SPICE Simulator,"* IEEE Trans. Appl. Supercond., vol. 29, no. 5, Aug. 2019, Art. no. 1300905.
2. **Pure-ODE Formulation:** X. Wang, D. Schult, and K. Segall, *"Simulation of Josephson Junction Circuits With Only Ordinary Differential Equations,"* IEEE Trans. Appl. Supercond., vol. 35, no. 2, Mar. 2025, Art. no. 1300708.
3. **Dormand–Prince RK:** J. R. Dormand and P. J. Prince, *"A family of embedded Runge-Kutta formulae,"* J. Comput. Appl. Math., vol. 6, no. 1, pp. 19–26, 1980.
4. **MIT-LL SFQ5ee Process:** S. K. Tolpygo et al., *"Advanced Fabrication Processes for Superconducting Very Large-Scale Integrated Circuits,"* IEEE Trans. Appl. Supercond., vol. 26, no. 3, Apr. 2016.
