#pragma once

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
    double energy_mev, radius_mm, phi_rad; // energy_mev is the summed Junction energy.
};

enum class Status { Unmatched, Unique, Ambiguous, UnsupportedSharing, Busy, Invalid };

struct Result {
    Status status = Status::Unmatched;
    std::vector<Particle> particles;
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
