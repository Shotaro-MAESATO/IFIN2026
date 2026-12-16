#pragma once

#include "detector_type.hpp"

#include <cstdint>
#include <limits>
#include <vector>

namespace ana {

inline constexpr double missing_value = std::numeric_limits<double>::quiet_NaN();

// Indices refer to the current event's silicon hit branches, not input tree entries.
struct ReconstructedParticle {
    int junction_index = -1;
    int junction_neighbor_index = -1;
    int ohmic_index = -1;
    int ohmic_neighbor_index = -1;
    bool junction_merged = false;
    bool ohmic_merged = false;
    bool energy_from_ohmic = false;
    bool recovered = false; // Isolated pair from an incompletely matched segment.
    int leading_junction_index = -1;
    int module = -1;
    int input_channel = -1;
    int segment = -1;
    int channel = -1;
    double energy_mev = missing_value; // Junction sum, or Ohmic sum when Junction is merged.
    double junction_energy_mev = missing_value;
    double ohmic_energy_mev = missing_value;
    double leading_energy_mev = missing_value; // Single-strip energy for the alpha PID model.
    double radius_mm = missing_value;
    double phi_rad = missing_value; // Detector-centered, right-handed azimuth in [0, 2*pi).
    double theta_deg = missing_value;
    double phi_deg = missing_value; // Target-centered RH azimuth, [0, 360); +X left toward +Y up.
    double excitation_mev = missing_value;
    double ts_corr_ns = missing_value; // Leading Junction strip.
    double timing_ns = missing_value;  // CFD relative to that waveform.
    double amax_soft = missing_value;
    double amax_hard = missing_value;
    bool has_waveform = false;
    double amax_alpha = missing_value; // Signed distance to the alpha band in fitted sigmas.
    bool alpha_gate = false;
    std::vector<bool> kinema_gates; // Ordered like carbon12::kinematic_gates.
};

struct SiliconHitData {
    int module;
    int input_channel;
    int segment;
    int channel;
    std::uint16_t adc;
    double energy_mev;
    double ts_ns;
    double ts_corr_ns;
    double timing_ns;
    double amax_soft;
    double amax_hard;
    bool has_waveform;
    bool adjacent_dead;
    bool adjacent_noisy;
};

struct ScintillatorHit {
    DetectorType detector_type;
    int module;
    int input_channel;
    int detector_id;
    int segment;
    int channel;
    std::uint16_t adc;
    double energy_mev;
    double ts_ns;
    double ts_corr_ns;
    bool bgo_coin;
};

struct ReferenceHit {
    int module;
    int input_channel;
    bool present;
    bool duplicate;
    double ts_ns;
    double ts_corr_ns;
    double timing_ns;
};

// A read-only snapshot returned by EventAnalysis::analyze; valid until its next call.
struct EventData {
    bool built = false;
    int trigger_index = -1; // Index in silicon_hits; -1 if unavailable.
    double time_ns = missing_value; // Representative raw timestamp used for beam normalization.
    double elapsed_seconds = 0;
    double beam_pulses = 0;
    bool ref_all1 = false;
    bool has_alpha = false;
    std::vector<bool> kinema_gates; // Event OR over alpha-selected particles.
    std::vector<SiliconHitData> silicon_hits; // Shares indices with the silicon tree branches.
    std::vector<ReconstructedParticle> silicon_particles;
    std::vector<ScintillatorHit> rosphere_hits;
    std::vector<ScintillatorHit> bgo_hits;
    std::vector<ReferenceHit> references;
};

} // namespace ana
