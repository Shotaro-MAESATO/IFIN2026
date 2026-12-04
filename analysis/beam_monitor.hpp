#pragma once

namespace ana::beam_config {
// ORTEC 439 range in nC per recorded pulse. Zero displays Hz until configured.
inline constexpr double charge_per_pulse_nc = 1.0e-10;
inline constexpr double beam_charge_state = 2.0;
inline constexpr double bin_seconds = 1.0;
inline constexpr int elapsed_display_bins = 100;
}
