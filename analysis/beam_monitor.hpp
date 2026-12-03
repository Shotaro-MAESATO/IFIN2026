#pragma once

namespace ana::beam_config {
// Shift range: 1e-10 C/pulse = 0.1 nC/pulse.
// ORTEC 439 range in nC per recorded pulse. Zero displays Hz until configured.
inline constexpr double charge_per_pulse_nc = 0.1;
inline constexpr double beam_charge_state = 2.0;
inline constexpr double bin_seconds = 1.0;
}
