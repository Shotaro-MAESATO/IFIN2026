#pragma once

namespace ana {

// Sample period for silicon and reference waveforms recorded at 500 MHz.
inline constexpr double waveform_sample_period_ns = 2.0;

// Positive values move the reference signals earlier before event building.
inline constexpr double reference_time_advance_ns = 400.0;

// Previous reference CFD settings:
// inline constexpr double reference_cfd_fraction = 0.20;
// inline constexpr int reference_cfd_delay_samples = 20;
// inline constexpr double reference_cfd_arm_threshold_adc = 100.0;

// Tuned using the reference waveforms from run0061.
inline constexpr double reference_cfd_fraction = 0.90;
inline constexpr int reference_cfd_delay_samples = 4;
inline constexpr double reference_cfd_arm_threshold_adc = 100.0;

// CFD histogram axis in samples.
inline constexpr int reference_cfd_histogram_bins = 500;
inline constexpr double reference_cfd_histogram_min = 500.0;
inline constexpr double reference_cfd_histogram_max = 1000.0;

}
