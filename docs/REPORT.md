# FluxSPICE Open-Source Simulation & Regression Report (`v1.0.0`)

> **License:** Apache License 2.0 (`LICENSE`)  
> **Test Suite Status:** **27/27 Unit, Physics, Noise & Adversarial Tests PASSED** (`Eigen::SimplicialLLT` & `Native-Sparse-LDLT`)  
> **Baseline Engine:** Release JoSIM v2.7 (`josim-cli -m`, matched `.plot`/`.print` probes & matched timeout `1800 s`)  
> **Benchmark Integrity:** All 12 MIT-LL SFQ5ee decks verified with **0 unconnected sources, 0 undriven inputs, 0 multi-driven nets, 0 unloaded outputs, and matched `.plot`/`.print` directives**  
> **Measured Hardware:** Intel(R) Xeon(R) Platinum 8163 CPU @ 2.50GHz (96 logical CPUs) (251 GiB RAM, Linux-5.14.0-611.45.1.el9_7.x86_64-x86_64-with-glibc2.34)

---
## 1. Executive Summary

- **Topological Pure-ODE Formulation:** Two-pass spanning-tree loop projection eliminates chord and promoted tree inductors $\mathcal{L}_{\mathcal{T}} \subset \mathcal{T}$ algebraically into $\tilde{\mathbf{L}}_L = \mathbf{B}^T \mathbf{L}_{\mathrm{all}} \mathbf{B} \succ 0$ (verified SPD via Cholesky), giving state dimension $\dim(\mathbf{y}) = 2N_J + 2N_C + N_{R,\mathcal{T}}$, independent of $N_L$.
- **Zero-Restart Convergence:** Across all **13 benchmark runs** (12 unified decks + perturbed `c17` 12 mV / 50 fs voltage shock), **38,757** evaluated steps (**36,980** accepted, **1,777** local ring-buffer rollbacks) complete with **0 global restarts from $t=0$** and **0 non-finite states**.
- **Fair Apples-to-Apples Performance vs. JoSIM v2.7 (Matched `.plot`/`.print` Probes):** Across all **12 finite JoSIM completions**, FluxSPICE achieves **1.09×** geometric-mean 1T wall speedup, **1.60×** 4T wall speedup (up to **4.09×**), **1.69×** 8T wall speedup (up to **5.10×**), and **1.39×** geometric-mean lower peak RSS (up to **2.45×** lower RSS).
- **Action Quantization & Waveform Fidelity:** Single-SFQ switching (`benchmarks/single_sfq.cir`) integrates to **`1.000000 Φ₀`**. Multi-gate output trajectories match JoSIM's `10 fs` refined reference cleanly (see Section 5).

---
## 2. Structural Complexity Across All 12 Clean Benchmarks

| Deck | Function / Tier | Window | Nodes | JJs ($N_J$) | Inductors ($N_L$) | Resistors | Sources | Tree / Chords | $\mathbf{F}_{JL}$ |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `shift_register_left.cir` | 8-bit SFQ Shift Register (Tier 1 (Gate)) | 500 ps | 225 | 108 | 192 | 138 | 55 | 224 / 269 | 108 × 108 |
| `gray_counter.cir` | 4-bit Gray Code Pipeline (Tier 1 (Control)) | 500 ps | 227 | 116 | 196 | 134 | 58 | 226 / 278 | 116 × 109 |
| `c17.cir` | ISCAS-85 c17 (Tier 1 (Logic)) | 500 ps | 523 | 240 | 474 | 272 | 129 | 522 / 593 | 240 × 230 |
| `alu.cir` | 2-bit SFQ ALU Core (Tier 2 (Datapath)) | 500 ps | 1,268 | 626 | 1,119 | 724 | 316 | 1,267 / 1,518 | 626 × 582 |
| `carry_lookahead_4b.cir` | 4-bit CLA Adder (Tier 2 (Arithmetic)) | 802 ps | 2,469 | 1,079 | 2,022 | 1,379 | 616 | 2,468 / 2,628 | 1,079 × 1,007 |
| `brent_kung_4b.cir` | 4-bit Brent-Kung (Tier 2 (Prefix)) | 722 ps | 2,769 | 1,191 | 2,258 | 1,551 | 696 | 2,768 / 2,928 | 1,191 × 1,115 |
| `kogge_stone_4b.cir` | 4-bit Kogge-Stone (Tier 2 (Prefix)) | 802 ps | 3,303 | 1,427 | 2,701 | 1,845 | 828 | 3,302 / 3,499 | 1,427 × 1,334 |
| `brent_kung_8b.cir` | 8-bit Brent-Kung (Tier 2 (Prefix)) | 882 ps | 7,331 | 3,175 | 5,999 | 4,093 | 1,832 | 7,330 / 7,769 | 3,175 × 2,964 |
| `kogge_stone_8b.cir` | 8-bit Kogge-Stone (Tier 2 (Prefix)) | 1122 ps | 10,963 | 4,773 | 8,993 | 6,103 | 2,722 | 10,962 / 11,629 | 4,773 × 4,446 |
| `c432.cir` | ISCAS-85 c432 (Tier 5 (Sign-Off)) | 500 ps | 40,103 | 20,258 | 36,066 | 22,531 | 8,913 | 40,102 / 47,666 | 20,258 × 18,532 |
| `c880.cir` | ISCAS-85 c880 (Tier 5 (Stress)) | 500 ps | 44,432 | 21,816 | 39,980 | 24,528 | 10,224 | 44,431 / 52,117 | 21,816 × 20,138 |
| `c6288.cir` | ISCAS-85 c6288 (Tier 5 (VLSI)) | 500 ps | 630,899 | 317,934 | 565,163 | 354,297 | 138,685 | 630,898 / 745,181 | 317,934 × 288,595 |
| **TOTAL (12 Decks)** | **100% Connected & Probed Corpus** | **500–1,122 ps** | **744,512** | **372,743** | **665,163** | **417,595** | **165,074** | **—** | **0 Defects** |

---
## 3. Multi-Core Integration Latency (1, 2, 4, 8 OpenMP Threads)

| Benchmark | $N_J$ | Steps (Acc / Rej) | $T_1$ [s] | $T_2$ [s] | $T_4$ [s] | $T_8$ [s] | $S_4$ | $S_8$ | Peak [steps/s] |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `shift_register_left` | 108 | 2,114 (2,077/37) | 0.2391 | 0.2483 | 0.2427 | 0.2381 | 0.99× | 1.00× | 8,876.8 |
| `gray_counter` | 116 | 2,176 (2,105/71) | 0.2483 | 0.2475 | 0.2474 | 0.2516 | 1.00× | 0.99× | 8,795.0 |
| `c17` | 240 | 2,263 (2,159/104) | 0.4349 | 0.3966 | 0.4601 | 0.5197 | 0.95× | 0.84× | 5,705.8 |
| `alu` | 626 | 2,659 (2,405/254) | 0.9404 | 0.7760 | 0.9070 | 0.9577 | 1.04× | 0.98× | 3,426.5 |
| `carry_lookahead_4b` | 1,079 | 3,304 (3,261/43) | 2.2245 | 2.0357 | 1.5562 | 1.5625 | 1.43× | 1.42× | 2,123.1 |
| `brent_kung_4b` | 1,191 | 2,967 (2,934/33) | 2.1455 | 1.6213 | 1.4538 | 1.4347 | 1.48× | 1.50× | 2,068.0 |
| `kogge_stone_4b` | 1,427 | 3,296 (3,259/37) | 2.9203 | 2.4040 | 1.9681 | 1.8837 | 1.48× | 1.55× | 1,749.7 |
| `brent_kung_8b` | 3,175 | 3,646 (3,594/52) | 7.5850 | 5.1304 | 4.9727 | 3.9475 | 1.53× | 1.92× | 923.6 |
| `kogge_stone_8b` | 4,773 | 4,682 (4,596/86) | 14.9263 | 9.9578 | 7.9173 | 6.9878 | 1.89× | 2.14× | 670.0 |
| `c432` | 20,258 | 2,828 (2,685/143) | 27.8915 | 17.8556 | 13.7612 | 10.7422 | 2.03× | 2.60× | 263.3 |
| `c880` | 21,816 | 2,996 (2,783/213) | 33.2928 | 21.0018 | 15.1001 | 12.4088 | 2.20× | 2.68× | 241.4 |
| `c6288` | 317,934 | 2,662 (2,569/93) | 1064.2384 | 587.6853 | 335.4123 | 311.0316 | 3.17× | 3.42× | 8.6 |
| `c17_perturbed_shock` | 240 | 3,164 (2,553/611) | 0.5458 | — | — | — | — | — | 5,797.3 |
| **12-Deck Totals** | **372,743** | **35,593** | **1157.0870** | **649.3603** | **383.9989** | **351.9659** | **3.01×** | **3.29×** | **8,876.8** |

---
## 4. Apples-to-Apples Comparison vs. Release JoSIM v2.7 (Matched `.plot`/`.print` & Timeout)

Every deck includes explicit `.plot`/`.print` directives so both simulators serialize the exact same probed signals (preventing JoSIM's default all-node dump or FluxSPICE's `N_J > 2048` zero-trace fallback from skewing wall time or RSS).

| Benchmark | $N_J$ | JoSIM Wall [s] | FluxSPICE 1T / 4T / 8T Wall [s] | JoSIM RSS | FluxSPICE RSS (Ratio) | 1T / 4T / 8T Wall Speedup |
|:---|---:|---:|---:|---:|---:|---:|
| `shift_register_left` | 108 | 0.3025 | 0.2910 / 0.2826 / 0.2825 | 7.7 MB | 7.7 MB (1.01×) | 1.04× / 1.07× / 1.07× |
| `gray_counter` | 116 | 0.3227 | 0.2825 / 0.2822 / 0.2826 | 7.7 MB | 7.7 MB (1.00×) | 1.14× / 1.14× / 1.14× |
| `c17` | 240 | 0.6033 | 0.4839 / 0.5033 / 0.5632 | 7.7 MB | 7.7 MB (1.00×) | 1.25× / 1.20× / 1.07× |
| `alu` | 626 | 1.5270 | 1.0049 / 0.9847 / 1.0250 | 8.1 MB | 7.7 MB (1.05×) | 1.52× / 1.55× / 1.49× |
| `carry_lookahead_4b` | 1,079 | 1.8281 | 2.3373 / 1.6678 / 1.6875 | 14.2 MB | 17.0 MB (0.84×) | 0.78× / 1.10× / 1.08× |
| `brent_kung_4b` | 1,191 | 1.8879 | 2.2690 / 1.5671 / 1.5469 | 15.8 MB | 17.0 MB (0.93×) | 0.83× / 1.20× / 1.22× |
| `kogge_stone_4b` | 1,427 | 2.4506 | 3.0517 / 2.1090 / 2.0293 | 18.6 MB | 17.0 MB (1.09×) | 0.80× / 1.16× / 1.21× |
| `brent_kung_8b` | 3,175 | 5.9006 | 7.8439 / 5.2407 / 4.2181 | 36.6 MB | 17.0 MB (2.15×) | 0.75× / 1.13× / 1.40× |
| `kogge_stone_8b` | 4,773 | 11.3409 | 15.3212 / 8.3379 / 7.3926 | 55.1 MB | 22.5 MB (2.45×) | 0.74× / 1.36× / 1.53× |
| `c432` | 20,258 | 61.2629 | 29.1015 / 14.9942 / 12.0027 | 189.5 MB | 84.3 MB (2.25×) | 2.11× / 4.09× / 5.10× |
| `c880` | 21,816 | 66.9474 | 34.5917 / 16.4162 / 13.7550 | 207.9 MB | 92.1 MB (2.26×) | 1.94× / 4.08× / 4.87× |
| `c6288` | 317,934 | 1091.7640 | 1083.8650 / 354.8557 / 330.3001 | 2,875.2 MB | 1,285.1 MB (2.24×) | 1.01× / 3.08× / 3.31× |
| **Geometric Mean (12 Finite)** | **108–317,934** | **—** | **—** | **—** | **1.39× (up to 2.45×)** | **1.09× / 1.60× / 1.69×** |

---
## 5. Waveform Fidelity Against 10 fs Refined JoSIM Reference

| Deck | Probed Output | FluxSPICE RMSE vs 10 fs [µV] | JoSIM 250 fs RMSE vs 10 fs [µV] | FluxSPICE Action [$\Phi_0$] | 10 fs Ref Action [$\Phi_0$] |
|:---|:---|---:|---:|---:|---:|
| `shift_register_left` | `V(Q_7)` | 1.63 | 11.18 | 8.915 | 8.915 |
| `gray_counter` | `V(G_0)` | 2.49 | 6.76 | 20.351 | 20.351 |
| `c17` | `V(N_18)` | 8.40 | 159.66 | 60.897 | 60.883 |
| `alu` | `V(ALU_SUM0)` | 1.56 | 3.96 | 11.554 | 11.551 |
| `brent_kung_4b` | `V(PO_OUT_0)` | 0.17 | 1.28 | 1.259 | 1.259 |

---
## 6. Benchmark Figures

### 6.1 Wall-Clock Runtime & Peak Resident Memory Scaling

![Runtime & Memory Scaling](figures/benchmark_runtime.png)

### 6.2 Tier 1 Batch & Tier 2 Intra-Step Multi-Core Scaling

![Multi-Core Scaling](figures/multithreading_scaling.png)

### 6.3 Core Throughput vs. Junction Count

![Throughput Scaling](figures/throughput_scaling.png)

### 6.4 Single-SFQ Action Quantization & Multi-Gate Waveform Overlay

![SFQ Quantization & Waveform Overlay](figures/sfq_pulse_waveform.png)

---
## 7. References

1. **JoSIM:** J. A. Delport, K. Jackman, P. Le Roux, and C. J. Fourie, *"JoSIM—Superconductor SPICE Simulator,"* IEEE Trans. Appl. Supercond., vol. 29, no. 5, Aug. 2019, Art. no. 1300905.
2. **Pure-ODE Formulation:** X. Wang, D. Schult, and K. Segall, *"Simulation of Josephson Junction Circuits With Only Ordinary Differential Equations,"* IEEE Trans. Appl. Supercond., vol. 35, no. 2, Mar. 2025, Art. no. 1300708.
3. **Dormand–Prince RK:** J. R. Dormand and P. J. Prince, *"A family of embedded Runge-Kutta formulae,"* J. Comput. Appl. Math., vol. 6, no. 1, pp. 19–26, 1980.
4. **MIT-LL SFQ5ee Process:** S. K. Tolpygo et al., *"Advanced Fabrication Processes for Superconducting Very Large-Scale Integrated Circuits,"* IEEE Trans. Appl. Supercond., vol. 26, no. 3, Apr. 2016.
