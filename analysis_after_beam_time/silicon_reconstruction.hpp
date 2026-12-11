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
// Maximum resolved particles per Junction segment. A shared cluster has at most two strips.
inline constexpr unsigned max_particles_per_segment = 3;
inline constexpr unsigned max_candidates_per_segment = 4096;
inline constexpr double merged_energy_half_width_mev = 0.12;

} // namespace ana::si_reco

#include <TH1D.h>
#include <TH2D.h>
#include <TH2Poly.h>
#include <memory>
#include <TProfile.h>
#include <array>
#include <vector>

namespace ana::si_reco {

struct Strip {
    int segment;
    int channel;
    double energy;
    double timestamp_ns;
    double timing_ns;
};

struct Particle {
    int junction, neighbor, ohmic; // Indices into the event's Strip vector; -1 means no neighbor.
    double energy_mev, radius_mm, phi_rad;
    int ohmic_neighbor = -1;
    bool junction_merged = false; // Multiple particles contribute to this Junction cluster.
    bool ohmic_merged = false; // Multiple particles contribute to this Ohmic cluster.
    bool energy_from_ohmic = false;
};

enum class Status { Unmatched, Unique, Ambiguous, UnsupportedSharing, Busy, Invalid };

struct Result {
    Status status = Status::Unmatched;
    std::vector<Particle> particles;
    std::array<Status, 4> segment_status{}; // Segments 1-4; empty segments remain Unmatched.
};

class Reconstruction {
public:
    Reconstruction();
    Result analyze(const std::vector<Strip>& strips);

    template<class Visitor>
    void visit_histograms(Visitor visit)
    {
        visit("analysis", match_success);
        visit("analysis", match_failure);
        for (auto* hist : histograms()) visit("silicon/reconstruction", *hist);
    }

private:
    std::array<TH1*, 12> histograms();
    TH2D energy_11, energy_21, energy_12, energy_22;
    TH2D junction_fraction, ohmic_fraction;
    TH1D single_energy_difference, timestamp_difference, cfd_difference, outcome, energy;
    std::unique_ptr<TH2Poly> position;
    TProfile match_success, match_failure;
};

} // namespace ana::si_reco
