# FluxSPICE™ Open-Source Simulation & Regression Report (`v1.0.0-tasc`)
> **License:** Apache License 2.0 (`LICENSE`)  > **Test Suite Status:** **16/16 Unit & Adversarial Tests PASSED** (`Eigen::SimplicialLLT`, `Native-Sparse-LDLT`, `SuiteSparse/CHOLMOD`)  > **Baseline Engine:** Release JoSIM v2.7 (`v2.7.9e94f84`, commit `a7aaafc` baseline, `clang++ -O3 -DNDEBUG` with KLU)  > **Cell Library:** Verified ColdFlux `RSFQlib v2.1` PTL topologies (`mitll_sfq5ee_cells.inc`)  > **Data Integrity:** **100% Measured Hardware Data** (Intel Core i7-1165G7, 4 cores / 8 threads, 64 GB DDR4-3200)

---
## 1. Executive Summary

- **Topological Pure-ODE Formulation:** Two-pass spanning-tree loop projection eliminates chord and promoted tree inductors $\mathcal{L}_{\mathcal{T}} \subset \mathcal{T}$ algebraically into $\tilde{\mathbf{L}}_L = \mathbf{B}^T \mathbf{L}_{\mathrm{all}} \mathbf{B} \succ 0$, reducing ODE dimension to $\dim(\mathbf{y}) = 2N_J + 2N_C + N_{R,\mathcal{T}}$ (strictly independent of $N_L$).
- **Zero-Restart Convergence:** Across all **13 benchmark runs** (12 nominal + perturbed `c17` shock), **32,914** evaluated steps (**30,466** accepted, **2,448** local rollbacks) complete with **0 global restarts from $t=0$**.
- **Measured Speedup & Memory vs. Release JoSIM v2.7:** Across the **11 finite JoSIM completions**, FluxSPICE achieves **5.59×** geometric-mean 1T core speedup (`2.39×` to `11.90×`), **1.94×** 1T wall speedup, and **2.24×** 4T wall speedup (up to **17.79×** on `c880` with **75.4×** lower RSS). On `c6288` (`317,934` JJs, `565,163` inductors), FluxSPICE completes in `278.12 s` 1T core (`173.43 s` 4T wall, `1,050.4 MB` RSS) while JoSIM times out (`>240 s`, `6,955.1 MB` RSS).
- **Waveform Fidelity ($10\text{ fs}$ Reference):** Across the $10\text{ fs}$-verified waveform-probed decks (`c17`, `alu`, `brent_kung_4b`, `brent_kung_8b`), worst-case $V_{\mathrm{RMSE}} = 5.41\text{ to }175.07\text{ \textmu V}$ (beating nominal $250\text{ fs}$ JoSIM\'s $5.94\text{ to }208.85\text{ \textmu V}$ against the same $10\text{ fs}$ truth grid), ALU output `V(n_58)` achieves $66.39\text{ \textmu V}$ RMSE, $0.043\text{ ps}$ median switching offset ($0.818\text{ ps}$ all-9-pulse mean), and $0.0106\,\Phi_0$ ($0.13\%$) integrated flux agreement; `c432` ($20,258$ JJs vs. $250\text{ fs}$ JoSIM) reaches $145.89\text{ \textmu V}$ RMSE ($0.409\text{ ps}$ mean $\Delta t$).

---
## 2. Structural Complexity Across All 12 Unified Benchmarks

| Deck | Function / Tier | Nodes | JJs ($N_J$) | Inductors ($N_L$) | Resistors | Sources | Tree / Chords | $\mathbf{F}_{JL}$ |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| `shift_register_left.cir` | SFQ Shift Register (Tier 1 (Gate)) | 68 | 30 | 51 | 34 | 18 | 67 / 66 | 30 × 24 |
| `gray_counter.cir` | Gray Code Counter (Tier 1 (Control)) | 199 | 100 | 168 | 110 | 49 | 198 / 229 | 100 × 86 |
| `c17.cir` | ISCAS-85 c17 (Tier 1 (Logic)) | 520 | 240 | 474 | 272 | 129 | 519 / 596 | 240 × 233 |
| `carry_lookahead_4b.cir` | 4-bit CLA Adder (Tier 2 (Arithmetic)) | 633 | 316 | 544 | 336 | 150 | 632 / 714 | 316 × 250 |
| `alu.cir` | SFQ ALU Core (Tier 2 (Datapath)) | 540 | 268 | 459 | 301 | 117 | 539 / 606 | 268 × 227 |
| `kogge_stone_4b.cir` | 4-bit Kogge-Stone (Tier 2 (Prefix)) | 1,160 | 586 | 1,024 | 636 | 273 | 1,159 / 1,360 | 586 × 503 |
| `brent_kung_4b.cir` | 4-bit Brent-Kung (Tier 2 (Prefix)) | 1,195 | 606 | 1,064 | 666 | 288 | 1,194 / 1,430 | 606 × 538 |
| `kogge_stone_8b.cir` | 8-bit Kogge-Stone (Tier 2 (Prefix)) | 2,760 | 1,410 | 2,448 | 1,536 | 633 | 2,759 / 3,268 | 1,410 × 1,227 |
| `brent_kung_8b.cir` | 8-bit Brent-Kung (Tier 2 (Prefix)) | 2,823 | 1,446 | 2,520 | 1,590 | 660 | 2,822 / 3,394 | 1,446 × 1,290 |
| `c432.cir` | ISCAS-85 c432 (Tier 5 (Sign-Off)) | 39,956 | 20,258 | 36,066 | 22,531 | 8,913 | 39,955 / 47,813 | 20,258 × 18,679 |
| `c880.cir` | ISCAS-85 c880 (Tier 5 (Stress)) | 44,120 | 21,816 | 39,980 | 24,502 | 10,224 | 44,119 / 52,403 | 21,816 × 20,424 |
| `c6288.cir` | ISCAS-85 c6288 (Tier 5 (VLSI)) | 628,515 | 317,934 | 565,163 | 354,297 | 138,685 | 628,514 / 747,565 | 317,934 × 290,979 |
| **TOTAL (12 Decks)** | **Unified Benchmark Corpus** | **722,489** | **365,010** | **649,961** | **406,811** | **160,139** | **—** | **100% Verified** |

---
## 3. Multi-Core Core Integration Latency (1, 2, 4, 8 Threads, $500\text{ ps}$ Window)

| Benchmark | $N_J$ | Steps | $T_1$ [s] | $T_2$ [s] | $T_4$ [s] | $T_8$ [s] | $S_4$ | $S_8$ | Peak [steps/s] |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `shift_register_left` | 30 | 2,003 | 0.0348 | 0.0473 | 0.0304 | 0.0291 | 1.14× | 1.20× | 68,948.9 |
| `gray_counter` | 100 | 2,111 | 0.0875 | 0.0718 | 0.0580 | 0.0707 | 1.51× | 1.24× | 36,413.0 |
| `c17` | 240 | 2,358 | 0.1630 | 0.1503 | 0.1536 | 0.1900 | 1.06× | 0.86× | 15,686.0 |
| `carry_lookahead_4b` | 316 | 2,344 | 0.1679 | 0.1499 | 0.1784 | 0.2056 | 0.94× | 0.82× | 15,635.9 |
| `alu` | 268 | 2,410 | 0.1700 | 0.1571 | 0.1577 | 0.1921 | 1.08× | 0.88× | 15,344.9 |
| `kogge_stone_4b` | 586 | 2,435 | 0.3129 | 0.2613 | 0.2788 | 0.3026 | 1.12× | 1.03× | 9,319.2 |
| `brent_kung_4b` | 606 | 2,402 | 0.3168 | 0.2944 | 0.2855 | 0.3195 | 1.11× | 0.99× | 8,414.6 |
| `kogge_stone_8b` | 1,410 | 2,435 | 0.7435 | 0.5660 | 0.5410 | 0.5321 | 1.37× | 1.40× | 4,576.4 |
| `brent_kung_8b` | 1,446 | 2,402 | 0.7439 | 0.5526 | 0.5346 | 0.5073 | 1.39× | 1.47× | 4,735.1 |
| `c432` | 20,258 | 2,854 | 16.6427 | 11.3912 | 10.0457 | 8.0121 | 1.66× | 2.08× | 356.2 |
| `c880` | 21,816 | 3,062 | 17.8728 | 11.7316 | 9.4750 | 7.0248 | 1.89× | 2.54× | 435.9 |
| `c6288` | 317,934 | 2,865 | 278.1199 | 189.4338 | 166.1484 | 171.1554 | 1.67× | 1.62× | 17.2 |
| **Totals** | **365,010** | **29,681** | **315.3757** | **214.8073** | **187.8871** | **188.5413** | **1.68×** | **1.67×** | **68,948.9** |

---
## 4. Release JoSIM v2.7 Comparison & Peak Resident Memory (PSAPI RSS)

| Benchmark | $N_J$ | JoSIM Outcome / Wall [s] | JoSIM RSS | FluxSPICE RSS (Ratio) | 1T Speedup ($S_{\mathrm{core}}$ / $S_{\mathrm{wall}}$) | 4T Wall Speedup |
|:---|---:|:---|---:|---:|---:|---:|
| `shift_register_left` | 30 | OK (0.3098 s) | 16.2 MB | 6.7 MB (2.4×) | 8.90× / 1.44× | 1.38× |
| `gray_counter` | 100 | OK (0.8110 s) | 33.1 MB | 10.6 MB (3.1×) | 9.27× / 1.14× | 1.40× |
| `c17` | 240 | OK (0.3893 s) | 9.1 MB | 6.7 MB (1.4×) | 2.39× / 1.90× | 1.93× |
| `carry_lookahead_4b` | 316 | OK (1.9414 s) | 93.4 MB | 23.7 MB (3.9×) | 11.56× / 1.14× | 1.07× |
| `alu` | 268 | OK (0.4205 s) | 9.2 MB | 6.7 MB (1.4×) | 2.47× / 1.97× | 1.99× |
| `kogge_stone_4b` | 586 | OK (3.6746 s) | 170.7 MB | 39.6 MB (4.3×) | 11.74× / 1.14× | 1.11× |
| `brent_kung_4b` | 606 | OK (0.8470 s) | 12.2 MB | 8.0 MB (1.5×) | 2.67× / 2.37× | 2.58× |
| `kogge_stone_8b` | 1,410 | OK (8.8499 s) | 385.1 MB | 86.6 MB (4.4×) | 11.90× / 1.12× | 1.13× |
| `brent_kung_8b` | 1,446 | OK (2.0589 s) | 20.9 MB | 10.7 MB (2.0×) | 2.77× / 2.58× | 3.46× |
| `c432` | 20,258 | OK (47.8974 s) | 218.0 MB | 75.9 MB (2.9×) | 2.88× / 2.80× | 4.55× |
| `c880` | 21,816 | OK (176.9696 s) | 6,029.1 MB | 79.9 MB (75.4×) | 9.90× / 9.65× | 17.79× |
| `c6288` | 317,934 | TIMEOUT (>240 s) | 6,955.1 MB | 1,050.4 MB (>6.6×) | 278.12 s (1T) | 173.43 s (wall) |
| **Summary** | **30–317,934** | **11 OK / 1 T/O** | **9.1 MB–6.96 GB** | **6.7–1,050.4 MB** | **GM 5.59× / 1.94×** | **GM 2.24×** |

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
