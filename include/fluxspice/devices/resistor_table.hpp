// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include "fluxspice/core/types.hpp"
#include "fluxspice/core/constants.hpp"
#include <vector>
#include <string>
#include <cmath>

namespace fluxspice {

template <typename T = double>
struct ResistorTable {
    size_t count = 0;

    std::vector<std::string> labels;
    std::vector<NodeId> node_pos;
    std::vector<NodeId> node_neg;

    std::vector<T> resistance;      // Resistance [Ohm]
    std::vector<T> conductance;     // Conductance G = 1/R [S]
    std::vector<T> noise_amplitude; // Spectral amplitude sqrt(4*kB*T / R)
    std::vector<uint8_t> is_noiseless; // 1 for fictitious Norton ports (e.g., lossless T-lines)

    void add_resistor(
        std::string label,
        NodeId pos,
        NodeId neg,
        T val,
        T temp_k = constants::DEFAULT_TEMP_KELVIN,
        bool noiseless = false)
    {
        labels.push_back(std::move(label));
        node_pos.push_back(pos);
        node_neg.push_back(neg);
        resistance.push_back(val);
        conductance.push_back(val > 0.0 ? 1.0 / val : 0.0);

        const bool no_noise = noiseless || (temp_k <= 0.0);
        is_noiseless.push_back(no_noise ? 1 : 0);

        // Johnson-Nyquist thermal noise spectral density S_I = 4 * kB * T / R
        T noise_amp = (!no_noise && val > 0.0 && temp_k > 0.0)
            ? std::sqrt((4.0 * constants::BOLTZMANN * temp_k) / val)
            : 0.0;
        noise_amplitude.push_back(noise_amp);

        ++count;
    }
};

} // namespace fluxspice
