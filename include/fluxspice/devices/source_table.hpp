// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include "fluxspice/core/constants.hpp"
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>

namespace fluxspice {

enum class WaveformType : uint8_t {
    DC,
    PWL,
    PULSE,
    SINUSOID
};

template <typename T = double>
struct SourceWaveform {
    WaveformType type = WaveformType::DC;
    T dc_value = 0.0;

    // PWL points (time, value)
    std::vector<T> pwl_time;
    std::vector<T> pwl_val;

    // PULSE parameters: v1, v2, td, tr, tf, pw, per
    T v1 = 0.0, v2 = 0.0;
    T td = 0.0, tr = 1e-12, tf = 1e-12, pw = 10e-12, per = 50e-12;

    // SIN parameters: vo, va, freq, td, theta, phase_deg
    T vo = 0.0, va = 0.0, freq = 1e9, theta = 0.0, phase_rad = 0.0;

    [[nodiscard]] T evaluate(T t) const noexcept {
        switch (type) {
            case WaveformType::DC:
                return dc_value;

            case WaveformType::PWL: {
                if (pwl_time.empty()) return 0.0;
                if (t <= pwl_time.front()) return pwl_val.front();
                if (t >= pwl_time.back()) return pwl_val.back();

                // Binary search for interval [t_i, t_{i+1}]
                auto it = std::upper_bound(pwl_time.begin(), pwl_time.end(), t);
                size_t idx2 = std::distance(pwl_time.begin(), it);
                size_t idx1 = idx2 - 1;

                T t1 = pwl_time[idx1];
                T t2 = pwl_time[idx2];
                T dt = t2 - t1;
                if (dt <= 0.0) return pwl_val[idx2];

                T frac = (t - t1) / dt;
                return pwl_val[idx1] + frac * (pwl_val[idx2] - pwl_val[idx1]);
            }

            case WaveformType::PULSE: {
                if (t < td) return v1;
                T rel_t = t - td;
                if (per > 0.0) {
                    rel_t = std::fmod(rel_t, per);
                    if (rel_t < 0.0) rel_t += per;
                }

                if (rel_t < tr) {
                    // Rise time
                    return (tr > 0.0) ? v1 + (v2 - v1) * (rel_t / tr) : v2;
                }
                rel_t -= tr;

                if (rel_t < pw) {
                    // High pulse width
                    return v2;
                }
                rel_t -= pw;

                if (rel_t < tf) {
                    // Fall time
                    return (tf > 0.0) ? v2 + (v1 - v2) * (rel_t / tf) : v1;
                }
                return v1;
            }

            case WaveformType::SINUSOID: {
                if (t < td) return vo;
                T rel_t = t - td;
                T damping = (theta > 0.0) ? std::exp(-theta * rel_t) : 1.0;
                return vo + va * damping * std::sin(constants::TWO_PI * freq * rel_t + phase_rad);
            }
        }
        return 0.0;
    }

    // Analytical time derivative d(waveform)/dt (for exact Phase sources and L_T * dI/dt reconstruction)
    [[nodiscard]] T evaluate_derivative(T t) const noexcept {
        switch (type) {
            case WaveformType::DC:
                return T(0);

            case WaveformType::PWL: {
                if (pwl_time.size() < 2) return T(0);
                if (t < pwl_time.front() || t >= pwl_time.back()) return T(0);
                auto it = std::upper_bound(pwl_time.begin(), pwl_time.end(), t);
                if (it == pwl_time.begin() || it == pwl_time.end()) return T(0);
                size_t idx2 = static_cast<size_t>(std::distance(pwl_time.begin(), it));
                size_t idx1 = idx2 - 1;
                T dt = pwl_time[idx2] - pwl_time[idx1];
                return (dt > T(0)) ? (pwl_val[idx2] - pwl_val[idx1]) / dt : T(0);
            }

            case WaveformType::PULSE: {
                if (t < td) return T(0);
                T rel_t = t - td;
                if (per > T(0)) {
                    rel_t = std::fmod(rel_t, per);
                    if (rel_t < T(0)) rel_t += per;
                }
                if (rel_t < tr) {
                    return (tr > T(0)) ? (v2 - v1) / tr : T(0);
                }
                rel_t -= tr;
                if (rel_t < pw) {
                    return T(0);
                }
                rel_t -= pw;
                if (rel_t < tf) {
                    return (tf > T(0)) ? (v1 - v2) / tf : T(0);
                }
                return T(0);
            }

            case WaveformType::SINUSOID: {
                if (t < td) return T(0);
                T rel_t = t - td;
                T w = static_cast<T>(constants::TWO_PI) * freq;
                T damping = (theta > T(0)) ? std::exp(-theta * rel_t) : T(1);
                T arg = w * rel_t + phase_rad;
                return va * damping * (w * std::cos(arg) - theta * std::sin(arg));
            }
        }
        return T(0);
    }

    // Analytical time integral int_0^t waveform(tau) dtau (for Voltage source flux Phi_E(t))
    [[nodiscard]] T integrate_flux(T t) const noexcept {
        if (t <= 0.0) return 0.0;
        switch (type) {
            case WaveformType::DC:
                return dc_value * t;

            case WaveformType::PWL: {
                if (pwl_time.empty()) return 0.0;
                if (pwl_time.size() == 1) return pwl_val[0] * t;
                T area = 0.0;
                if (pwl_time[0] > 0.0) {
                    T seg_end = std::min(t, pwl_time[0]);
                    area += pwl_val[0] * seg_end;
                    if (t <= pwl_time[0]) return area;
                }
                for (size_t i = 0; i + 1 < pwl_time.size(); ++i) {
                    T t1 = pwl_time[i];
                    T t2 = pwl_time[i + 1];
                    if (t <= t1) break;
                    if (t2 <= 0.0) continue;
                    T a = std::max<T>(t1, 0.0);
                    T b = std::min<T>(t, t2);
                    if (b > a) {
                        T dt_seg = t2 - t1;
                        T v_a = (dt_seg > 0.0) ? pwl_val[i] + (pwl_val[i + 1] - pwl_val[i]) * ((a - t1) / dt_seg) : pwl_val[i + 1];
                        T v_b = (dt_seg > 0.0) ? pwl_val[i] + (pwl_val[i + 1] - pwl_val[i]) * ((b - t1) / dt_seg) : pwl_val[i + 1];
                        area += 0.5 * (v_a + v_b) * (b - a);
                    }
                    if (t <= t2) return area;
                }
                if (t > pwl_time.back()) {
                    T start_tail = std::max<T>(pwl_time.back(), 0.0);
                    area += pwl_val.back() * (t - start_tail);
                }
                return area;
            }

            case WaveformType::PULSE: {
                if (t <= td) return v1 * t;
                T area = (td > 0.0) ? v1 * td : 0.0;
                T rel_total = t - std::max<T>(td, 0.0);

                auto integrate_single_period = [&](T len) -> T {
                    if (len <= 0.0) return 0.0;
                    T res = 0.0;
                    T rem = len;
                    // Rise
                    if (tr > 0.0) {
                        T seg = std::min(rem, tr);
                        T v_end = v1 + (v2 - v1) * (seg / tr);
                        res += 0.5 * (v1 + v_end) * seg;
                        rem -= seg;
                    }
                    if (rem <= 0.0) return res;
                    // High plateau
                    if (pw > 0.0) {
                        T seg = std::min(rem, pw);
                        res += v2 * seg;
                        rem -= seg;
                    }
                    if (rem <= 0.0) return res;
                    // Fall
                    if (tf > 0.0) {
                        T seg = std::min(rem, tf);
                        T v_end = v2 + (v1 - v2) * (seg / tf);
                        res += 0.5 * (v2 + v_end) * seg;
                        rem -= seg;
                    }
                    if (rem <= 0.0) return res;
                    // Low plateau
                    res += v1 * rem;
                    return res;
                };

                if (per > 0.0) {
                    T n_full = std::floor(rel_total / per);
                    T rem = rel_total - n_full * per;
                    if (n_full > 0.0) {
                        area += n_full * integrate_single_period(per);
                    }
                    area += integrate_single_period(rem);
                } else {
                    area += integrate_single_period(rel_total);
                }
                return area;
            }

            case WaveformType::SINUSOID: {
                if (t <= td) return vo * t;
                T t_start = std::max<T>(td, 0.0);
                T area = vo * t;
                T w = constants::TWO_PI * freq;
                auto eval_antideriv = [&](T tau) -> T {
                    T rel = tau - td;
                    if (theta <= 0.0) {
                        if (w == 0.0) return va * std::sin(phase_rad) * rel;
                        return -(va / w) * std::cos(w * rel + phase_rad);
                    }
                    T denom = theta * theta + w * w;
                    if (denom == 0.0) return 0.0;
                    return -va * std::exp(-theta * rel)
                           * (theta * std::sin(w * rel + phase_rad) + w * std::cos(w * rel + phase_rad)) / denom;
                };
                area += eval_antideriv(t) - eval_antideriv(t_start);
                return area;
            }
        }
        return 0.0;
    }
};

template <typename T = double>
struct SourceTable {
    size_t count = 0;

    std::vector<std::string> labels;
    std::vector<char> source_kind; // 'I' for current, 'V' for voltage, 'P' for phase
    std::vector<NodeId> node_pos;
    std::vector<NodeId> node_neg;
    std::vector<SourceWaveform<T>> waveforms;

    void add_source(std::string label, char kind, NodeId pos, NodeId neg, SourceWaveform<T> wf) {
        labels.push_back(std::move(label));
        source_kind.push_back(kind);
        node_pos.push_back(pos);
        node_neg.push_back(neg);
        waveforms.push_back(std::move(wf));
        ++count;
    }
};

} // namespace fluxspice
