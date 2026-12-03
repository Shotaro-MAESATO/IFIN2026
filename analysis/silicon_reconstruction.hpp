#pragma once

namespace ana::si_reco {

// Starting gates from run0079 alpha-source data (approximately 5-6 MeV).
// Residuals are Junction sum minus Ohmic energy and Junction minus Ohmic time.
struct Gate {
    double low;
    double high;
    bool contains(double value) const { return value >= low && value <= high; }
};
inline constexpr Gate single_energy_mev{-0.09, 0.09};
inline constexpr Gate shared_junction_energy_mev{-0.12, 0.12};
// Half-width around sum(E_J) = sum(E_O), in MeV. Initial values for Ohmic sharing.
inline constexpr double j1_o2_half_width_mev = 0.12;
inline constexpr double j2_o2_half_width_mev = 0.12;
inline constexpr Gate timestamp_ns{-13., 10.};
inline constexpr Gate cfd_time_ns{-13., 9.};

// Largest corrected timestamp separation of the 3279 adjacent J2-O1 pairs in run0079.
inline constexpr double junction_neighbor_time_ns = 32.0;

// Leave unusually busy events unresolved rather than spending unbounded time online.
inline constexpr unsigned max_strips = 16;
inline constexpr unsigned max_search_steps = 4096;

} // namespace ana::si_reco
