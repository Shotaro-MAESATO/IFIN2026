#pragma once

namespace ana {

// Positive values move the reference signals earlier before event building.
inline constexpr double reference_time_advance_ns = 600.0;

// CFD parameters for reference waveforms.
inline constexpr double reference_cfd_fraction = 0.20;
inline constexpr int reference_cfd_delay_samples = 20;
inline constexpr double reference_cfd_arm_threshold_adc = 100.0;

}
