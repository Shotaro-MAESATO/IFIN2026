#pragma once

namespace ana::beam_config {
// ORTEC 439 range in nC per recorded pulse. Zero displays Hz until configured.
// 1.0e-10 C per pulse equals 0.1 nC per pulse.
inline constexpr double charge_per_pulse_nc = 0.1;
inline constexpr double beam_charge_state = 2.0;
inline constexpr double bin_seconds = 1.0;
inline constexpr int elapsed_display_bins = 100;
}
