#pragma once

#include <array>
#include <cmath>
#include <TCutG.h>
#include <string>

namespace ana::carbon12 {

// Empty path disables polygon acceptance: no particles pass the alpha gate.
// Select the alpha polygon ROOT file here. Paths are relative to the analysis directory.
inline const std::string alpha_cut_file = "cutg/amax_cuts_run0184.root";
inline constexpr double yield_excitation_center_mev = 4.44;
inline constexpr double yield_excitation_half_width_mev = 0.4;

// Beam-count axis expands automatically when its initial range is exceeded.
inline constexpr int beam_count_bins = 1000;
inline constexpr double beam_count_initial_max = 1000000.0;

// Geometry and masses follow univ/work/simulation/alpha_12C_scatt_gamma_decay_with_detector.cpp.
// Beam energy is at the reaction point. Measured energy is the full scattered-alpha kinetic energy.
inline constexpr double beam_energy_mev = 25.0;
// Silicon center relative to the reaction point. Upstream view: +x right, +y up.
// Positive z is downstream; the silicon plane is perpendicular to the beam.
// Provisional offset fitted to the 4.44 MeV peak in run0116, split 0000.
inline constexpr double detector_x_mm = 1.33;
inline constexpr double detector_y_mm = -1.63;
inline constexpr double detector_z_mm = 40.0;
inline constexpr double alpha_mass_mev = 3727.379;
inline constexpr double carbon_mass_mev = 11174.862;

// Histogram axis in MeV. Negative values are retained to diagnose calibration offsets.
inline constexpr int excitation_bins = 1500;
inline constexpr double excitation_min_mev = -5.0;
inline constexpr double excitation_max_mev = 25.0;

// Kinematics axes: laboratory angle in degrees and scattered-alpha energy in MeV.
inline constexpr int junction_ring_count = 16;
inline constexpr double theta_min_deg = 30.0;
inline constexpr double theta_max_deg = 50.0;
inline constexpr int kinetic_energy_bins = 500;
inline constexpr double kinetic_energy_min_mev = 0.0;
inline constexpr double kinetic_energy_max_mev = 25.0;

// Vertical gates on both kinema plots: |E_J - E_theory(theta)| <= half_width_mev.
struct KinematicGate {
    const char* state;       // Matches the suffix of kinema/alpha_12C_<state>.txt.
    double half_width_mev;
};
inline constexpr std::array<KinematicGate, 4> kinematic_gates{{
    {"g.s", 0.3},
    {"4.44", 0.3},
    {"7.65", 0.3},
    {"9.65", 0.3},
}};
// Category 0: All reconstructed Junction particles. Category 1: Junction waveform present.
inline constexpr std::array<const char*, 2> waveform_suffix{"", "_with_waveform"};
using GateFlags = std::array<std::array<bool, kinematic_gates.size()>, waveform_suffix.size()>;

// The caller selects cut_seg<seg>_ch<ch> for the leading Junction strip.
// Polygon axes match make_amax_cuts.C: X=energy_hard [MeV], Y=soft Amax.
// Missing polygons, missing waveforms, and nonfinite values reject the hit.
// amax_hard is user_info[0], retained for future hardware-based PID conditions.
inline bool accepts_alpha(double energy_mev, double amax_soft, double amax_hard,
                          const TCutG* alpha_cut)
{
    return alpha_cut && std::isfinite(energy_mev) && std::isfinite(amax_soft)
        && alpha_cut->IsInside(energy_mev, amax_soft);
}

} // namespace ana::carbon12
