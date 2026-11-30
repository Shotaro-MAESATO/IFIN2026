#include "inc/reference_analysis.hpp"
#include "inc/detector_type.hpp"
#include "reference_signal.hpp"
#include "inc/TWaveformAnalysis.hpp"

#include <TDirectory.h>
#include <TH1I.h>
#include <THttpServer.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

namespace ana {
namespace {

constexpr int first_cfd_channel = 30;
constexpr int second_cfd_channel = 31;
constexpr int cfd_difference_bins = 2000;
constexpr double cfd_difference_limit_ns = 1000.0;
constexpr double missing_timing = std::numeric_limits<double>::quiet_NaN();

struct ReferenceTimingPair {
    std::array<double, 2> timing_ns{missing_timing, missing_timing};
    std::unique_ptr<TH1I> difference;
};

} // namespace

struct ReferenceAnalysis::State {
    explicit State(const std::set<int>& modules)
        : board_slots(modules.empty() ? 1 : static_cast<std::size_t>(*modules.rbegin()) + 1),
          module_numbers(modules),
          waveforms(board_slots),
          timing_ns(board_slots),
          timestamp(board_slots),
          timestamp_corrected(board_slots),
          seen(board_slots),
          duplicate(std::make_unique<Bool_t[]>(board_slots)),
          signals(board_slots),
          events_with_multiple(board_slots)
    {
    }

    const std::size_t board_slots;
    const std::set<int> module_numbers;
    std::map<ModuleChannel, unsigned int> reference_counts;
    art::WaveformAnalyzer waveform_analyzer;
    std::map<int, std::unique_ptr<TH1I>> timing_histograms;
    std::map<int, ReferenceTimingPair> timing_pairs;
    std::unique_ptr<TH1I> event_status;
    std::vector<std::vector<Short_t>> waveforms;
    std::vector<std::vector<double>> waveform_bsub, waveform_ma, waveform_cfd;
    std::vector<double> timing_ns;
    std::vector<double> timestamp;
    std::vector<double> timestamp_corrected;
    std::vector<bool> seen;
    std::unique_ptr<Bool_t[]> duplicate;
    std::vector<Long64_t> signals;
    std::vector<Long64_t> events_with_multiple;
    bool ref_all1 = false;

    double extract_timing_samples(const std::vector<Short_t>& waveform, int board, bool save)
    {
        const auto& config = waveform_analyzer.GetConfig();
        if (waveform.size() <= static_cast<std::size_t>(config.baselineEnd)) {
            return missing_timing;
        }
        auto baseline_subtracted = waveform_analyzer.subtract_baseline(waveform);
        auto smoothed = waveform_analyzer.applyMovingFilter(baseline_subtracted);
        const double timing = waveform_analyzer.extractCfdTiming(
            smoothed, save ? &waveform_cfd[board] : nullptr);
        if (save) {
            waveform_bsub[board] = std::move(baseline_subtracted);
            waveform_ma[board] = std::move(smoothed);
        }
        return timing;
    }

    template <typename Visitor>
    void visit_timing_histograms(Visitor visit) const
    {
        for (const auto& [board, histogram] : timing_histograms) {
            visit(*histogram);
        }
        for (const auto& [board, pair] : timing_pairs) {
            visit(*pair.difference);
        }
    }

    void update_event_status_title()
    {
        const double total = event_status->GetEntries();
        if (total == 0.0) {
            event_status->SetTitle("Reference status - Good: n/a (0/0)");
            return;
        }
        const double good = event_status->GetBinContent(2);
        char title[128];
        std::snprintf(title, sizeof(title), "Reference status - Good: %.2f%% (%.0f/%.0f)",
                      100.0 * good / total, good, total);
        event_status->SetTitle(title);
    }
};

ReferenceAnalysis::ReferenceAnalysis(const std::set<int>& modules, const DetectorLut& lut)
    : state(std::make_unique<State>(modules))
{
    for (const auto& [module_channel, address] : lut) {
        if (address.detector_type == static_cast<int>(DetectorType::ReferenceSignal)) {
            const auto [module, channel] = module_channel;
            if (address.detector_seg != module || address.detector_ch != channel) {
                throw std::runtime_error("Invalid reference signal address for module "
                                         + std::to_string(module) + ", channel "
                                         + std::to_string(channel));
            }
            state->reference_counts.emplace(module_channel, 0);
        }
    }

    auto config = state->waveform_analyzer.GetConfig();
    config.cfdFraction = reference_cfd_fraction;
    config.cfdDelay = reference_cfd_delay_samples;
    config.cfdArmThreshold = reference_cfd_arm_threshold_adc;
    state->waveform_analyzer.SetConfig(config);
    for (int board : state->module_numbers) {
        const auto name = "board" + std::to_string(board);
        const auto title = "Reference CFD timing - Board " + std::to_string(board)
            + ";CFD timing (samples);Signals";
        auto& histogram = state->timing_histograms[board];
        histogram = std::make_unique<TH1I>(
            name.c_str(), title.c_str(), reference_cfd_histogram_bins,
            reference_cfd_histogram_min, reference_cfd_histogram_max);
        histogram->SetDirectory(nullptr);

        if (state->reference_counts.count({board, first_cfd_channel})
            && state->reference_counts.count({board, second_cfd_channel})) {
            const auto pair_name = name + "_ch30_minus_ch31";
            const auto pair_title = "Board " + std::to_string(board)
                + " CFD difference;CFD Ch30 - Ch31 [ns];Events";
            auto& pair = state->timing_pairs[board];
            pair.difference = std::make_unique<TH1I>(
                pair_name.c_str(), pair_title.c_str(), cfd_difference_bins,
                -cfd_difference_limit_ns, cfd_difference_limit_ns);
            pair.difference->SetDirectory(nullptr);
        }
    }
    state->event_status = std::make_unique<TH1I>(
        "ref_event_status", "Reference signals per built event;;Events", 3, -0.5, 2.5);
    state->event_status->SetDirectory(nullptr);
    state->event_status->SetStats(false);
    auto* axis = state->event_status->GetXaxis();
    axis->SetBinLabel(1, "0");
    axis->SetBinLabel(2, "1");
    axis->SetBinLabel(3, "2");
    state->update_event_status_title();
    clear_event();
}

ReferenceAnalysis::~ReferenceAnalysis() = default;

void ReferenceAnalysis::add_branches(TTree& tree, bool save_processed_waveforms)
{
    const auto extent = "[" + std::to_string(state->board_slots) + "]";
    if (!tree.Branch("ref_all1", &state->ref_all1, "ref_all1/O")
        || !tree.Branch("duplicate_ref", state->duplicate.get(), ("duplicate_ref" + extent + "/O").c_str())
        || !tree.Branch("ts_ns_ref", state->timestamp.data(), ("ts_ns_ref" + extent + "/D").c_str())
        || !tree.Branch("ts_corr_ns_ref", state->timestamp_corrected.data(),
                        ("ts_corr_ns_ref" + extent + "/D").c_str())
        || !tree.Branch("timing_ns_ref", state->timing_ns.data(), ("timing_ns_ref" + extent + "/D").c_str())
        || !tree.Branch("waveform_ref", &state->waveforms)) {
        throw std::runtime_error("Cannot create reference output branches");
    }
    if (save_processed_waveforms) {
        state->waveform_bsub.resize(state->board_slots);
        state->waveform_ma.resize(state->board_slots);
        state->waveform_cfd.resize(state->board_slots);
        if (!tree.Branch("waveform_bsub_ref", &state->waveform_bsub)
            || !tree.Branch("waveform_ma_ref", &state->waveform_ma)
            || !tree.Branch("waveform_cfd_ref", &state->waveform_cfd)) {
            throw std::runtime_error("Cannot create processed reference waveform branches");
        }
    }
}

void ReferenceAnalysis::clear_event()
{
    for (auto& waveform : state->waveforms) {
        waveform.clear();
    }
    for (auto* waveforms : {&state->waveform_bsub, &state->waveform_ma, &state->waveform_cfd}) {
        for (auto& waveform : *waveforms) {
            waveform.clear();
        }
    }
    const double missing = std::numeric_limits<double>::quiet_NaN();
    std::fill(state->timing_ns.begin(), state->timing_ns.end(), missing);
    std::fill(state->timestamp.begin(), state->timestamp.end(), missing);
    std::fill(state->timestamp_corrected.begin(), state->timestamp_corrected.end(), missing);
    std::fill(state->seen.begin(), state->seen.end(), false);
    state->ref_all1 = false;
    for (auto& [address, count] : state->reference_counts) {
        count = 0;
    }
    std::fill_n(state->duplicate.get(), state->board_slots, false);
    for (auto& [board, pair] : state->timing_pairs) {
        pair.timing_ns.fill(missing_timing);
    }
}

void ReferenceAnalysis::analyze(int board, int channel, double timestamp_ns, double corrected_ns,
                                const std::vector<Short_t>& waveform)
{
    auto& count = state->reference_counts.at({board, channel});
    ++count;
    ++state->signals.at(board);
    if (count > 1 && !state->duplicate[board]) {
        state->duplicate[board] = true;
        ++state->events_with_multiple[board];
    }

    const bool first_on_board = !state->seen[board];
    const auto pair = state->timing_pairs.find(board);
    const bool first_on_pair_channel = pair != state->timing_pairs.end() && count == 1
        && (channel == first_cfd_channel || channel == second_cfd_channel);
    if (!first_on_board && !first_on_pair_channel) {
        return;
    }

    const bool save_waveforms = first_on_board && !state->waveform_cfd.empty();
    const double timing = state->extract_timing_samples(waveform, board, save_waveforms);
    const double timing_ns = timing >= 0.0 ? timing * waveform_sample_period_ns : timing;
    if (first_on_pair_channel) {
        pair->second.timing_ns[channel - first_cfd_channel] = timing_ns;
    }

    // Retain the first reference payload for each board in the output branches.
    if (first_on_board) {
        state->seen[board] = true;
        state->waveforms[board] = waveform;
        state->timestamp[board] = timestamp_ns;
        state->timestamp_corrected[board] = corrected_ns;
        state->timing_ns[board] = timing_ns;
        if (timing >= 0.0) {
            state->timing_histograms.at(board)->Fill(timing);
        }
    }
}

bool ReferenceAnalysis::finalize_event(bool build_events)
{
    bool missing = state->reference_counts.empty();
    bool duplicate = false;
    for (const auto& [address, count] : state->reference_counts) {
        missing |= count == 0;
        duplicate |= count > 1;
    }
    state->ref_all1 = !missing && !duplicate;
    if (build_events) {
        for (const auto& [board, pair] : state->timing_pairs) {
            const auto [first_ns, second_ns] = pair.timing_ns;
            if (state->reference_counts.at({board, first_cfd_channel}) == 1
                && state->reference_counts.at({board, second_cfd_channel}) == 1
                && std::isfinite(first_ns) && first_ns >= 0.0
                && std::isfinite(second_ns) && second_ns >= 0.0) {
                pair.difference->Fill(first_ns - second_ns);
            }
        }

        // Count duplicates as Multi even if another board is missing.
        int status = 0;
        if (duplicate) {
            status = 2;
        } else if (state->ref_all1) {
            status = 1;
        }
        state->event_status->Fill(status);
        state->update_event_status_title();
    }
    return state->ref_all1;
}

double ReferenceAnalysis::corrected_time_ns(int board) const
{
    if (board < 0 || static_cast<std::size_t>(board) >= state->board_slots || !state->seen[board]
        || !(state->timing_ns[board] >= 0.0)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return state->timestamp_corrected[board] + state->timing_ns[board];
}

void ReferenceAnalysis::print_summary(bool build_events) const
{
    for (int board : state->module_numbers) {
        std::cout << "Reference board " << board << ": " << state->signals[board]
                  << (build_events ? " packed signals, " : " analyzed signals, ")
                  << state->events_with_multiple[board]
                  << " events with multiple reference signals\n";
    }
}

void ReferenceAnalysis::register_histograms(THttpServer& server) const
{
    if (!server.Register("reference", state->event_status.get())) {
        throw std::runtime_error("Cannot register reference event status histogram");
    }
    state->visit_timing_histograms([&](TH1I& histogram) {
        if (!server.Register("reference/timing_cfd", &histogram)) {
            throw std::runtime_error(std::string("Cannot register reference CFD histogram: ")
                                     + histogram.GetName());
        }
    });
}

void ReferenceAnalysis::write_histograms(TDirectory& output) const
{
    auto* directory = output.mkdir("reference/timing_cfd", "", true);
    if (!directory) {
        throw std::runtime_error("Cannot create reference/timing_cfd directory");
    }
    if (directory->GetMotherDir()->WriteTObject(state->event_status.get()) <= 0) {
        throw std::runtime_error("Cannot write reference event status histogram");
    }
    state->visit_timing_histograms([&](TH1I& histogram) {
        if (directory->WriteTObject(&histogram) <= 0) {
            throw std::runtime_error(std::string("Cannot write reference CFD histogram: ")
                                     + histogram.GetName());
        }
    });
}

void ReferenceAnalysis::reset_histograms()
{
    state->event_status->Reset();
    state->update_event_status_title();
    state->visit_timing_histograms([](TH1I& histogram) { histogram.Reset(); });
}

}
