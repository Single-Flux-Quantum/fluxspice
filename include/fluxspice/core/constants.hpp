// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include <cmath>
#include <numbers>

namespace fluxspice {

namespace constants {

// Magnetic Flux Quantum Phi_0 = h / (2e) ~ 2.067833848e-15 Wb (V*s)
inline constexpr double PHI_0 = 2.0678338484615535e-15;

// Reduced Planck constant hbar ~ 1.054571817e-34 J*s
inline constexpr double HBAR = 1.0545718176461565e-34;

// Elementary charge e ~ 1.602176634e-19 C
inline constexpr double ELEMENTARY_CHARGE = 1.602176634e-19;

// Boltzmann constant k_B ~ 1.380649e-23 J/K
inline constexpr double BOLTZMANN = 1.380649e-23;

// Pi constant
inline constexpr double PI = std::numbers::pi_v<double>;

// 2 * Pi
inline constexpr double TWO_PI = 2.0 * std::numbers::pi_v<double>;

// Conversion factor: Phase to Voltage: V = (PHI_0 / (2*PI)) * (dphi/dt)
// dphi/dt = (2*PI / PHI_0) * V
inline constexpr double TWO_PI_OVER_PHI0 = TWO_PI / PHI_0;
inline constexpr double PHI0_OVER_TWO_PI = PHI_0 / TWO_PI;

// JoSIM sigma parameter (hbar / 2e) = PHI_0 / (2*PI)
inline constexpr double SIGMA = PHI0_OVER_TWO_PI;

// Standard Superconducting Operating Temperature (Liquid Helium)
inline constexpr double DEFAULT_TEMP_KELVIN = 4.2;

} // namespace constants

} // namespace fluxspice
