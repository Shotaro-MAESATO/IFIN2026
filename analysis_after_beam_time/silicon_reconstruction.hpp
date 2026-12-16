#pragma once

#include "analysis_config.hpp"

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
// Common Junction-minus-Ohmic window, including timestamp-only pairs.
inline constexpr Gate timestamp_ns{-8., 8.};
inline constexpr Gate cfd_time_ns{-8., 8.};

// Optional legacy channel/energy scheme, selected only when the pattern scheme is disabled.
inline constexpr bool use_fitted_single_pair_gate = true;
// Active production scheme: one Gaussian gate per segment and observed J/O counts.
inline constexpr bool use_segment_pattern_gate = true;
inline constexpr double energy_sigma_multiplier = 4.0;
inline constexpr const char* segment_pattern_energy_model_file =
    ana::analysis_config::silicon_pattern_gates;
inline constexpr double single_pair_sigma_multiplier = energy_sigma_multiplier;
inline constexpr Gate fitted_single_pair_cfd_time_ns = cfd_time_ns;
inline constexpr const char* single_pair_energy_model_file =
    "calib/silicon/param/run0307/junction_ohmic_energy_gate_current.tsv";

// Largest corrected timestamp separation of the 3279 adjacent J2-O1 pairs in run0079.
inline constexpr double junction_neighbor_time_ns = 32.0;

// Leave unusually busy events unresolved rather than spending unbounded time online.
inline constexpr unsigned max_strips = 16;
inline constexpr unsigned max_search_steps = 4096;
// Maximum resolved particles per Junction segment. A shared cluster has at most two strips.
// False treats every observed strip as a separate particle candidate, regardless of adjacency.
inline constexpr bool allow_charge_sharing = false;
// Rescue one time-isolated J1-O1 pair only from unsolved J2-O1 or J1-O2 segments.
inline constexpr bool recover_isolated_pairs = true;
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
#include <functional>
#include <string>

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
    double energy_mev, radius_mm, phi_rad; // phi_rad uses the right-handed detector frame.
    int ohmic_neighbor = -1;
    bool junction_merged = false; // Multiple particles contribute to this Junction cluster.
    bool ohmic_merged = false; // Multiple particles contribute to this Ohmic cluster.
    bool energy_from_ohmic = false;
    bool recovered = false;
};

enum class Status { Unmatched, Unique, Ambiguous, UnsupportedSharing, Busy, Invalid };

struct Result {
    Status status = Status::Unmatched;
    std::vector<Particle> particles;
    std::array<Status, 4> segment_status{}; // Segments 1-4; empty segments remain Unmatched.
};

// Optional policies permit controlled comparisons using the same reconstruction algorithm.
// An empty energy predicate preserves the fixed single-strip energy gate.
struct ReconstructionOptions {
    bool recover_isolated = false; // Enabled by configured_options for production.
    // One CFD window is used for all candidate topologies.
    Gate pair_cfd_time_ns = cfd_time_ns;
    // Arguments: segment (1-4), observed J count, observed O count, sum(E_J)-sum(E_O) [MeV].
    std::function<bool(int, int, int, double)> pattern_energy_match;
    std::function<bool(int, int, int, double)> sector_energy_match;
    std::function<bool(const Strip&, const Strip&)> single_pair_energy_match;
    // Null second-strip pointers denote an unshared face; merged-particle candidates are excluded.
    std::function<bool(const Strip&, const Strip*, const Strip&, const Strip*)> shared_pair_energy_match;
    // Index vectors refer to input strips for hypotheses with multiple particles on one face.
    std::function<bool(const std::vector<Strip>&, const std::vector<int>&, const std::vector<int>&)> merged_pair_energy_match;
};

// Validate the model against the actual ADC-to-energy calibration before using it.
ReconstructionOptions configured_options(const std::string& calibration_path,
                                          bool use_pattern_model = use_segment_pattern_gate);

// One entry per occupied two-sided segment. Indices 0..8 denote J1-O1 through J3-O3.
class StageHistograms {
public:
    explicit StageHistograms(const std::string& stage);
    void fill(int nj, int no, double ej, double eo, const Strip& j, const Strip& o);

    template<class Visitor>
    void visit(Visitor visitor)
    {
        for (auto& hist : correlation) visitor(directory.c_str(), *hist);
        for (auto& hist : difference) visitor(directory.c_str(), *hist);
        visitor(directory.c_str(), *timestamp);
        visitor(directory.c_str(), *cfd);
    }

private:
    std::string directory;
    std::array<std::unique_ptr<TH2D>, 9> correlation;
    std::array<std::unique_ptr<TH1D>, 9> difference;
    std::unique_ptr<TH1D> timestamp, cfd;
};

// A built event contributes at most once to each occupied segment.
struct SegmentActivity {
    std::array<bool, 4> junction{};
    std::array<bool, 4> ohmic{};
    std::array<bool, 4> matched{};

    void observe_hit(int segment, int channel)
    {
        if (channel < 0 || channel >= 16) return;
        if (segment >= 1 && segment <= 4) junction[segment - 1] = true;
        if (segment == 5) ohmic[channel / 4] = true;
    }

    void observe_particle(int junction_segment)
    {
        matched.at(junction_segment - 1) = true;
    }
};

// A profile of 0 or 100 gives the event fraction in percent.
// GetBinEntries(segment) holds each denominator, including failed attempts.
struct SegmentMatchRates {
    TProfile both_sides{"si_match_by_segment",
        "Reconstruction with both sides hit;Segment;Reconstructed events [%]", 4, 0.5, 4.5};
    TProfile ohmic{"si_match_by_segment_ohmic",
        "Reconstruction with Ohmic hit;Segment;Reconstructed events [%]", 4, 0.5, 4.5};
    TH1D matched{"si_matched_events_by_segment",
        "At least one reconstructed particle;Segment;Events", 4, 0.5, 4.5};

    SegmentMatchRates()
    {
        matched.SetDirectory(nullptr);
        for (auto* rate : {&both_sides, &ohmic}) {
            rate->SetDirectory(nullptr);
            rate->SetMinimum(0.);
            rate->SetMaximum(100.);
            rate->SetStats(false);
            rate->SetOption("HIST TEXT");
            rate->GetXaxis()->SetNdivisions(4, false);
        }
        for (int bin = 1; bin <= 4; ++bin) {
            const auto label = "Seg" + std::to_string(bin);
            both_sides.GetXaxis()->SetBinLabel(bin, label.c_str());
            ohmic.GetXaxis()->SetBinLabel(bin, label.c_str());
            matched.GetXaxis()->SetBinLabel(bin, label.c_str());
        }
    }

    void fill(const SegmentActivity& event)
    {
        for (int i = 0; i < 4; ++i) {
            if (!event.ohmic[i]) continue;
            const double percent = event.matched[i] ? 100.0 : 0.0;
            ohmic.Fill(i + 1, percent);
            if (!event.junction[i]) continue;
            both_sides.Fill(i + 1, percent);
            if (event.matched[i]) matched.Fill(i + 1);
        }
    }

    template<class Visitor>
    void visit(Visitor visitor)
    {
        visitor("analysis", both_sides);
        visitor("analysis", ohmic);
        visitor("silicon/reconstruction", matched);
    }
};

class Reconstruction {
public:
    explicit Reconstruction(ReconstructionOptions options = {});
    Result analyze(const std::vector<Strip>& strips);

    template<class Visitor>
    void visit_histograms(Visitor visit)
    {
        visit("analysis", match_success);
        visit("analysis", match_failure);
        segment_rates.visit(visit);
        visit("silicon/reconstruction", outcome);
        visit("silicon/reconstruction", energy);
        visit("silicon/reconstruction", *position);
        visit("silicon/reconstruction", recovered_energy);
        if (allow_charge_sharing) {
            visit("silicon/reconstruction", junction_fraction);
            visit("silicon/reconstruction", ohmic_fraction);
        }
        before_gate.visit(visit);
        after_time.visit(visit);
        after_energy.visit(visit);
    }

private:
    ReconstructionOptions options_;
    StageHistograms before_gate{"before_gate"};
    StageHistograms after_time{"after_time_gate"};
    StageHistograms after_energy{"after_energy_gate"};
    TH2D junction_fraction, ohmic_fraction;
    TH1D recovered_energy, outcome, energy;
    std::unique_ptr<TH2Poly> position;
    TProfile match_success, match_failure;
    SegmentMatchRates segment_rates;
};

} // namespace ana::si_reco
