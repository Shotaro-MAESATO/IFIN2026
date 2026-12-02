#pragma once

namespace ana::carbon12 {

// Geometry and masses follow univ/work/simulation/alpha_12C_scatt_gamma_decay_with_detector.cpp.
// Beam energy is at the reaction point. Measured energy is the full scattered-alpha kinetic energy.
inline constexpr double beam_energy_mev = 25.0;
inline constexpr double detector_z_mm = 40.0;
inline constexpr double alpha_mass_mev = 3727.379;
inline constexpr double carbon_mass_mev = 11174.862;

// Histogram axis in MeV. Negative values are retained to diagnose calibration offsets.
inline constexpr int excitation_bins = 1500;
inline constexpr double excitation_min_mev = -5.0;
inline constexpr double excitation_max_mev = 25.0;

// Kinematics axes: laboratory angle in degrees and scattered-alpha energy in MeV.
inline constexpr int theta_bins = 200;
inline constexpr double theta_min_deg = 30.0;
inline constexpr double theta_max_deg = 50.0;
inline constexpr int kinetic_energy_bins = 500;
inline constexpr double kinetic_energy_min_mev = 0.0;
inline constexpr double kinetic_energy_max_mev = 25.0;

// Replace this body with the desired Amax-versus-energy particle-identification condition.
// amax_soft is NaN when waveform analysis is unavailable. amax_hard is user_info[0].
// Apply explicit finite-value checks if the future condition requires soft Amax.
inline bool accepts_alpha(double energy_mev, double amax_soft, double amax_hard)
{
    return true;
}

} // namespace ana::carbon12
