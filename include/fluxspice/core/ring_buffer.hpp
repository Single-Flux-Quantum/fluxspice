// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include <vector>
#include <array>
#include <cmath>
#include <cassert>
#include <algorithm>

namespace fluxspice {

/**
 * @brief 3-Slot State Checkpoint Ring Buffer for zero-cost local step backtracking.
 * Allows time-stepping algorithms to reject a step and rollback state in O(1) time
 * without reallocating memory or restarting from t=0.
 */
template <typename T = double>
class StateRingBuffer {
private:
    std::array<std::vector<T>, 3> buffers_;
    size_t state_dimension_ = 0;
    size_t active_slot_ = 0; // Index of the committed state t_n
    std::array<T, 3> time_points_{0.0, 0.0, 0.0};

public:
    StateRingBuffer() = default;

    explicit StateRingBuffer(size_t state_dim, T initial_val = 0.0) 
        : state_dimension_(state_dim) {
        for (auto& buf : buffers_) {
            buf.assign(state_dim, initial_val);
        }
    }

    void resize(size_t state_dim, T initial_val = 0.0) {
        state_dimension_ = state_dim;
        for (auto& buf : buffers_) {
            buf.assign(state_dim, initial_val);
        }
        active_slot_ = 0;
        time_points_ = {0.0, 0.0, 0.0};
    }

    [[nodiscard]] size_t dimension() const noexcept { return state_dimension_; }

    // Committed current state t_n
    [[nodiscard]] const T* current_state() const noexcept { 
        return buffers_[active_slot_].data(); 
    }
    [[nodiscard]] T* current_state() noexcept { 
        return buffers_[active_slot_].data(); 
    }
    [[nodiscard]] T current_time() const noexcept { 
        return time_points_[active_slot_]; 
    }

    // Previous committed state t_{n-1}
    [[nodiscard]] const T* previous_state() const noexcept {
        size_t prev_slot = (active_slot_ + 2) % 3;
        return buffers_[prev_slot].data();
    }
    [[nodiscard]] T previous_time() const noexcept {
        size_t prev_slot = (active_slot_ + 2) % 3;
        return time_points_[prev_slot];
    }

    // Candidate next state buffer t_{n+1} for trial evaluations
    [[nodiscard]] T* candidate_state() noexcept {
        size_t next_slot = (active_slot_ + 1) % 3;
        return buffers_[next_slot].data();
    }
    [[nodiscard]] const T* candidate_state() const noexcept {
        size_t next_slot = (active_slot_ + 1) % 3;
        return buffers_[next_slot].data();
    }

    // Commit candidate step t_{n+1} into current state t_n
    void commit_step(T new_time) noexcept {
        active_slot_ = (active_slot_ + 1) % 3;
        time_points_[active_slot_] = new_time;
    }

    // Local step rejection: Rollback candidate state instantly (O(1))
    void rollback_step() noexcept {
        // Discard candidate slot by leaving active_slot_ untouched.
        // Candidate slot will be overwritten by next trial step with smaller dt.
    }
};

/**
 * @brief Fixed-size Circular Delay Buffer for Lossless Transmission Lines.
 * Memory complexity is strictly O(k) = O(Td / dt) rather than O(TotalSteps).
 * Evaluates fractional delay using Cubic Hermite Spline Interpolation.
 */
template <typename T = double>
class CircularDelayBuffer {
private:
    std::vector<T> buffer_;
    size_t capacity_ = 0;
    size_t head_ = 0; // Points to most recently inserted sample
    size_t count_ = 0;

public:
    CircularDelayBuffer() = default;

    explicit CircularDelayBuffer(size_t capacity, T initial_val = 0.0)
        : buffer_(std::max<size_t>(capacity, 8), initial_val), 
          capacity_(std::max<size_t>(capacity, 8)) {}

    void resize(size_t capacity, T initial_val = 0.0) {
        capacity_ = std::max<size_t>(capacity, 8);
        buffer_.assign(capacity_, initial_val);
        head_ = 0;
        count_ = 0;
    }

    void push(T value) noexcept {
        head_ = (head_ + 1) % capacity_;
        buffer_[head_] = value;
        if (count_ < capacity_) {
            ++count_;
        }
    }

    // Get historical sample at integer delay k (0 = current, 1 = 1 step ago, etc.)
    [[nodiscard]] T get_delayed(size_t k) const noexcept {
        if (count_ == 0) return 0.0;
        if (k >= count_) k = count_ - 1;
        size_t idx = (head_ + capacity_ - (k % capacity_)) % capacity_;
        return buffer_[idx];
    }

    // Cubic Hermite Spline Interpolation for fractional delay k_frac = T_d / dt
    [[nodiscard]] T get_interpolated(double k_frac) const noexcept {
        if (count_ < 4) return get_delayed(static_cast<size_t>(std::round(k_frac)));
        
        double k_floor_d = std::floor(k_frac);
        size_t k0 = static_cast<size_t>(k_floor_d);
        double s = k_frac - k_floor_d; // fractional part in [0, 1)

        // 4 surrounding historical points: y_{-1}, y_0, y_1, y_2
        T ym1 = (k0 > 0) ? get_delayed(k0 - 1) : buffer_[head_];
        T y0  = get_delayed(k0);
        T y1  = get_delayed(k0 + 1);
        T y2  = get_delayed(k0 + 2);

        // Catmull-Rom / Hermite cubic spline coefficients
        T a0 = -0.5 * ym1 + 1.5 * y0 - 1.5 * y1 + 0.5 * y2;
        T a1 = ym1 - 2.5 * y0 + 2.0 * y1 - 0.5 * y2;
        T a2 = -0.5 * ym1 + 0.5 * y1;
        T a3 = y0;

        return ((a0 * s + a1) * s + a2) * s + a3;
    }
};

/**
 * @brief Adaptive-Timestep Circular Delay Buffer for Lossless Transmission Lines.
 * Stores (time, value) pairs in a ring buffer sized to the delay window Td
 * (dynamically growing only if adaptive sub-steps exceed initial capacity while
 * remaining within retention_window_), and evaluates value(t_query) using
 * binary search + cubic Hermite spline interpolation.
 */
template <typename T = double>
class TimeSeriesDelayBuffer {
private:
    std::vector<T> times_;
    std::vector<T> values_;
    size_t capacity_ = 0;
    size_t max_capacity_ = (1u << 20);
    size_t head_ = 0;   // Next write index
    size_t count_ = 0;  // Number of valid samples stored
    T retention_window_ = T(0);

    [[nodiscard]] size_t logical_to_physical(size_t logical_idx) const noexcept {
        size_t start = (count_ == capacity_) ? head_ : 0;
        return (start + logical_idx) % capacity_;
    }

    void grow() {
        size_t new_cap = std::min(capacity_ * 2, max_capacity_);
        if (new_cap <= capacity_) return;
        std::vector<T> new_times(new_cap, T(0));
        std::vector<T> new_vals(new_cap, T(0));
        for (size_t i = 0; i < count_; ++i) {
            size_t phys = logical_to_physical(i);
            new_times[i] = times_[phys];
            new_vals[i] = values_[phys];
        }
        times_.swap(new_times);
        values_.swap(new_vals);
        capacity_ = new_cap;
        head_ = count_ % capacity_;
    }

public:
    TimeSeriesDelayBuffer() = default;

    explicit TimeSeriesDelayBuffer(size_t capacity, T initial_val = 0.0, T retention_window = T(0)) {
        resize(capacity, initial_val, retention_window);
    }

    void resize(size_t capacity, T /*initial_val*/ = 0.0, T retention_window = T(0)) {
        capacity_ = std::max<size_t>(capacity, 16);
        times_.assign(capacity_, 0.0);
        values_.assign(capacity_, 0.0);
        head_ = 0;
        count_ = 0;
        retention_window_ = retention_window;
    }

    void push(T t, T val) {
        if (capacity_ == 0) resize(64);
        // Avoid duplicate timestamp entries if step dt was tiny
        if (count_ > 0) {
            size_t last_idx = (head_ + capacity_ - 1) % capacity_;
            if (t <= times_[last_idx]) {
                values_[last_idx] = val;
                return;
            }
        }
        // If full and oldest sample is still inside the required delay window, grow capacity
        if (count_ == capacity_ && retention_window_ > T(0) && capacity_ < max_capacity_) {
            T oldest_t = times_[logical_to_physical(0)];
            if ((t - oldest_t) <= retention_window_) {
                grow();
            }
        }
        times_[head_] = t;
        values_[head_] = val;
        head_ = (head_ + 1) % capacity_;
        if (count_ < capacity_) ++count_;
    }

    [[nodiscard]] T sample_at(T t_query) const noexcept {
        if (count_ == 0) {
            return T(0);
        }
        size_t first_phys = logical_to_physical(0);
        if (t_query <= times_[first_phys]) {
            return (times_[first_phys] <= T(0)) ? T(0) : values_[first_phys];
        }
        size_t last_phys = logical_to_physical(count_ - 1);
        if (t_query >= times_[last_phys]) {
            return values_[last_phys];
        }

        // Binary search in logical index space [0, count_ - 1]
        size_t lo = 0;
        size_t hi = count_ - 1;
        while (lo + 1 < hi) {
            size_t mid = lo + (hi - lo) / 2;
            if (times_[logical_to_physical(mid)] <= t_query) {
                lo = mid;
            } else {
                hi = mid;
            }
        }

        size_t p1 = logical_to_physical(lo);
        size_t p2 = logical_to_physical(hi);
        T t1 = times_[p1];
        T t2 = times_[p2];
        T dt = t2 - t1;
        if (dt <= 0.0) return values_[p1];

        T y1 = values_[p1];
        T y2 = values_[p2];
        T theta = (t_query - t1) / dt;

        // Estimate slopes dy/dt at p1 and p2 for cubic Hermite spline
        T m1 = (y2 - y1) / dt;
        if (lo > 0) {
            size_t p0 = logical_to_physical(lo - 1);
            T dt0 = t2 - times_[p0];
            if (dt0 > 0.0) m1 = (y2 - values_[p0]) / dt0;
        }
        T m2 = (y2 - y1) / dt;
        if (hi + 1 < count_) {
            size_t p3 = logical_to_physical(hi + 1);
            T dt3 = times_[p3] - t1;
            if (dt3 > 0.0) m2 = (values_[p3] - y1) / dt3;
        }

        T theta2 = theta * theta;
        T theta3 = theta2 * theta;
        T h00 = 2.0 * theta3 - 3.0 * theta2 + 1.0;
        T h10 = theta3 - 2.0 * theta2 + theta;
        T h01 = -2.0 * theta3 + 3.0 * theta2;
        T h11 = theta3 - theta2;

        return h00 * y1 + h10 * dt * m1 + h01 * y2 + h11 * dt * m2;
    }
};

} // namespace fluxspice
