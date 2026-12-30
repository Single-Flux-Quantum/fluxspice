// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include "fluxspice/core/ring_buffer.hpp"
#include <vector>
#include <cmath>
#include <algorithm>

namespace fluxspice {

template <typename T = double>
class RK45DormandPrince {
private:
    size_t dim_ = 0;

    // Butcher Tableau Work Vectors k1 ... k7
    std::vector<T> k1_, k2_, k3_, k4_, k5_, k6_, k7_;
    std::vector<T> y_stage_;
    std::vector<T> y_err_;

    // Tolerances
    T rtol_ = 1e-4;
    T atol_ = 1e-6;

    // Safety and scaling factors
    T safety_ = 0.9;
    T min_scale_ = 0.2;
    T max_scale_ = 5.0;
    bool has_fsal_ = false;

public:
    explicit RK45DormandPrince(size_t dim, T rtol = 1e-4, T atol = 1e-6)
        : dim_(dim), rtol_(rtol), atol_(atol) {
        allocate(dim);
    }

    void reset_fsal() noexcept { has_fsal_ = false; }

    void allocate(size_t dim) {
        dim_ = dim;
        k1_.assign(dim, 0.0);
        k2_.assign(dim, 0.0);
        k3_.assign(dim, 0.0);
        k4_.assign(dim, 0.0);
        k5_.assign(dim, 0.0);
        k6_.assign(dim, 0.0);
        k7_.assign(dim, 0.0);
        y_stage_.assign(dim, 0.0);
        y_err_.assign(dim, 0.0);
        has_fsal_ = false;
    }

    template <typename Evaluator>
    bool step(
        const Evaluator& eval,
        StateRingBuffer<T>& ring,
        T& t,
        T& dt,
        T dt_min,
        T dt_max)
    {
        size_t rej = 0;
        bool clamped = false;
        return step(eval, ring, t, dt, dt_min, dt_max, rej, clamped);
    }

    template <typename Evaluator>
    bool step(
        const Evaluator& eval,
        StateRingBuffer<T>& ring,
        T& t,
        T& dt,
        T dt_min,
        T dt_max,
        size_t& out_rejections,
        bool& out_clamped_at_dt_min,
        bool use_fsal = true,
        T noise_temp_k = T(0),
        uint64_t* noise_rng = nullptr)
    {
        out_rejections = 0;
        out_clamped_at_dt_min = false;
        if (dim_ == 0) return true;

        const T* y0 = ring.current_state();
        T* y_next = ring.candidate_state();

        if (noise_temp_k > T(0) && noise_rng != nullptr) {
            eval.sample_step_noise(noise_temp_k, dt, *noise_rng, y0);
            has_fsal_ = false;
        }

        // Stage 1: k1 = f(t, y0) (reuses k7 from previous accepted step when FSAL is valid)
        if (!use_fsal || !has_fsal_) {
            eval.evaluate_rhs(t, y0, k1_.data());
        }

        while (true) {
            // Stage 2: c2 = 1/5
#if defined(_OPENMP)
            #pragma omp parallel for if(dim_ >= 1024) schedule(static)
#endif
            for (size_t i = 0; i < dim_; ++i) {
                y_stage_[i] = y0[i] + dt * (0.2 * k1_[i]);
            }
            eval.evaluate_rhs(t + 0.2 * dt, y_stage_.data(), k2_.data());

            // Stage 3: c3 = 3/10
#if defined(_OPENMP)
            #pragma omp parallel for if(dim_ >= 1024) schedule(static)
#endif
            for (size_t i = 0; i < dim_; ++i) {
                y_stage_[i] = y0[i] + dt * ((3.0 / 40.0) * k1_[i] + (9.0 / 40.0) * k2_[i]);
            }
            eval.evaluate_rhs(t + 0.3 * dt, y_stage_.data(), k3_.data());

            // Stage 4: c4 = 4/5
#if defined(_OPENMP)
            #pragma omp parallel for if(dim_ >= 1024) schedule(static)
#endif
            for (size_t i = 0; i < dim_; ++i) {
                y_stage_[i] = y0[i] + dt * ((44.0 / 45.0) * k1_[i] - (56.0 / 15.0) * k2_[i] + (32.0 / 9.0) * k3_[i]);
            }
            eval.evaluate_rhs(t + 0.8 * dt, y_stage_.data(), k4_.data());

            // Stage 5: c5 = 8/9
#if defined(_OPENMP)
            #pragma omp parallel for if(dim_ >= 1024) schedule(static)
#endif
            for (size_t i = 0; i < dim_; ++i) {
                y_stage_[i] = y0[i] + dt * ((19372.0 / 6561.0) * k1_[i] - (25360.0 / 2187.0) * k2_[i] 
                                          + (64448.0 / 6561.0) * k3_[i] - (212.0 / 729.0) * k4_[i]);
            }
            eval.evaluate_rhs(t + (8.0 / 9.0) * dt, y_stage_.data(), k5_.data());

            // Stage 6: c6 = 1
#if defined(_OPENMP)
            #pragma omp parallel for if(dim_ >= 1024) schedule(static)
#endif
            for (size_t i = 0; i < dim_; ++i) {
                y_stage_[i] = y0[i] + dt * ((9017.0 / 3168.0) * k1_[i] - (355.0 / 33.0) * k2_[i] 
                                          + (46732.0 / 5247.0) * k3_[i] + (49.0 / 176.0) * k4_[i] 
                                          - (5103.0 / 18656.0) * k5_[i]);
            }
            eval.evaluate_rhs(t + dt, y_stage_.data(), k6_.data());

            // 5th Order Solution Candidate:
#if defined(_OPENMP)
            #pragma omp parallel for if(dim_ >= 1024) schedule(static)
#endif
            for (size_t i = 0; i < dim_; ++i) {
                y_next[i] = y0[i] + dt * ((35.0 / 384.0) * k1_[i] + (500.0 / 1113.0) * k3_[i] 
                                        + (125.0 / 192.0) * k4_[i] - (2187.0 / 6784.0) * k5_[i] 
                                        + (11.0 / 84.0) * k6_[i]);
            }

            // Stage 7: FSAL (First Same As Last) evaluation for error estimate
            eval.evaluate_rhs(t + dt, y_next, k7_.data());

            // 4th Order Embedded Error: err = dt * sum(e_i * k_i)
            T max_err_ratio = 0.0;
            bool has_nonfinite = false;
#if defined(_OPENMP)
            #pragma omp parallel for reduction(max:max_err_ratio) reduction(||:has_nonfinite) if(dim_ >= 1024) schedule(static)
#endif
            for (size_t i = 0; i < dim_; ++i) {
                T diff = dt * ((71.0 / 57600.0) * k1_[i] - (71.0 / 16695.0) * k3_[i] 
                             + (71.0 / 1920.0) * k4_[i] - (17253.0 / 339200.0) * k5_[i] 
                             + (22.0 / 525.0) * k6_[i] - (1.0 / 40.0) * k7_[i]);
                if (!std::isfinite(y_next[i]) || !std::isfinite(diff) || !std::isfinite(k7_[i])) {
                    has_nonfinite = true;
                    continue;
                }
                T tol = atol_ + rtol_ * std::max(std::abs(y0[i]), std::abs(y_next[i]));
                T ratio = std::abs(diff) / std::max<T>(tol, 1e-15);
                if (!std::isfinite(ratio)) {
                    has_nonfinite = true;
                } else if (ratio > max_err_ratio) {
                    max_err_ratio = ratio;
                }
            }

            if (has_nonfinite) {
                ++out_rejections;
                ring.rollback_step();
                has_fsal_ = false;
                if (dt <= dt_min) {
                    // Never commit a NaN/Inf state: fail cleanly
                    return false;
                }
                T dt_new = std::max(dt * T(0.25), dt_min);
                if (noise_temp_k > T(0) && dt_new < dt) {
                    eval.rescale_step_noise(dt, dt_new);
                    eval.evaluate_rhs(t, y0, k1_.data());
                }
                dt = dt_new;
                continue;
            }

            // Adaptive step size adjustment
            T scale = 1.0;
            if (max_err_ratio > 0.0) {
                scale = safety_ * std::pow(1.0 / max_err_ratio, 0.2);
            }
            scale = std::clamp(scale, min_scale_, max_scale_);

            if (max_err_ratio <= 1.0) {
                // Step Accepted! Commit state and preserve FSAL k7 -> k1
                ring.commit_step(t + dt);
                t += dt;
                if (use_fsal) {
                    k1_.swap(k7_);
                    has_fsal_ = true;
                } else {
                    has_fsal_ = false;
                }
                dt = std::clamp(dt * scale, dt_min, dt_max);
                return true;
            } else {
                // Step Rejected! Rollback instantaneously in O(1) time
                ++out_rejections;
                ring.rollback_step();
                if (dt <= dt_min) {
                    // Already at minimum step floor (finite state): advance with warning to prevent hang
                    out_clamped_at_dt_min = true;
                    ring.commit_step(t + dt);
                    t += dt;
                    has_fsal_ = false;
                    return true;
                }
                T dt_new = std::max(dt * T(0.5) * std::pow(1.0 / max_err_ratio, 0.2), dt_min);
                if (noise_temp_k > T(0) && dt_new < dt) {
                    eval.rescale_step_noise(dt, dt_new);
                    eval.evaluate_rhs(t, y0, k1_.data());
                }
                dt = dt_new;
            }
        }
    }
};

} // namespace fluxspice
