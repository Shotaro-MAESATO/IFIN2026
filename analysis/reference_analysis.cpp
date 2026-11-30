#include "inc/reference_analysis.hpp"
#include "reference_signal.hpp"
#include "inc/TWaveformAnalysis.hpp"

#include <TDirectory.h>
#include <TH1I.h>
#include <THttpServer.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cstdio>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace ana {

struct ReferenceAnalysis::State {
    art::WaveformAnalyzer waveform_analyzer;
    std::array<std::unique_ptr<TH1I>, board_count> timing_histograms;
    std::unique_ptr<TH1I> event_status;
    std::vector<std::vector<Short_t>> waveforms =
        std::vector<std::vector<Short_t>>(board_count);
    std::array<double, board_count> timing_ns{};
    std::array<double, board_count> timestamp{};
    std::array<double, board_count> timestamp_corrected{};
    std::array<bool, board_count> seen{};
    bool ref_111 = false;
    std::array<bool, board_count> duplicate{};
    std::array<Long64_t, board_count> signals{};
    std::array<Long64_t, board_count> events_with_multiple{};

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

ReferenceAnalysis::ReferenceAnalysis() : state(std::make_unique<State>())
{
    auto config = state->waveform_analyzer.GetConfig();
    config.cfdFraction = reference_cfd_fraction;
    config.cfdDelay = reference_cfd_delay_samples;
    config.cfdArmThreshold = reference_cfd_arm_threshold_adc;
    state->waveform_analyzer.SetConfig(config);
    for (int board = 0; board < board_count; ++board) {
        const auto name = "board" + std::to_string(board);
        const auto title = "Reference CFD timing - Board " + std::to_string(board)
            + ";CFD timing (samples);Signals";
        auto& histogram = state->timing_histograms[board];
        histogram = std::make_unique<TH1I>(
            name.c_str(), title.c_str(), reference_cfd_histogram_bins,
            reference_cfd_histogram_min, reference_cfd_histogram_max);
        histogram->SetDirectory(nullptr);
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

void ReferenceAnalysis::add_branches(TTree& tree)
{
    const auto extent = "[" + std::to_string(board_count) + "]";
    if (!tree.Branch("ref_111", &state->ref_111, "ref_111/O")
        || !tree.Branch("duplicate_ref", state->duplicate.data(), ("duplicate_ref" + extent + "/O").c_str())
        || !tree.Branch("ts_ns_ref", state->timestamp.data(), ("ts_ns_ref" + extent + "/D").c_str())
        || !tree.Branch("ts_corr_ns_ref", state->timestamp_corrected.data(),
                        ("ts_corr_ns_ref" + extent + "/D").c_str())
        || !tree.Branch("timing_ns_ref", state->timing_ns.data(), ("timing_ns_ref" + extent + "/D").c_str())
        || !tree.Branch("waveform_ref", &state->waveforms)) {
        throw std::runtime_error("Cannot create reference output branches");
    }
}

void ReferenceAnalysis::clear_event()
{
    for (auto& waveform : state->waveforms) {
        waveform.clear();
    }
    const double missing = std::numeric_limits<double>::quiet_NaN();
    state->timing_ns.fill(missing);
    state->timestamp.fill(missing);
    state->timestamp_corrected.fill(missing);
    state->seen.fill(false);
    state->ref_111 = false;
    state->duplicate.fill(false);
}

void ReferenceAnalysis::analyze(int board, double timestamp_ns, double corrected_ns,
                                const std::vector<Short_t>& waveform)
{
    ++state->signals.at(board);
    if (state->seen[board]) {
        if (!state->duplicate[board]) {
            state->duplicate[board] = true;
            ++state->events_with_multiple[board];
        }
        return;
    }

    state->seen[board] = true;
    state->waveforms[board] = waveform;
    state->timestamp[board] = timestamp_ns;
    state->timestamp_corrected[board] = corrected_ns;

    auto& analyzer = state->waveform_analyzer;
    const auto& config = analyzer.GetConfig();
    if (waveform.size() > static_cast<std::size_t>(config.baselineEnd)) {
        const auto baseline_subtracted = analyzer.subtract_baseline(waveform);
        const auto smoothed = analyzer.applyMovingFilter(baseline_subtracted);
        const double timing = analyzer.extractCfdTiming(smoothed);
        state->timing_ns[board] = timing >= 0.0 ? timing * waveform_sample_period_ns : timing;
        if (timing >= 0.0) {
            state->timing_histograms[board]->Fill(timing);
        }
    }
}

bool ReferenceAnalysis::finalize_event(bool build_events)
{
    const bool missing = std::any_of(state->seen.begin(), state->seen.end(),
        [](bool seen) { return !seen; });
    const bool duplicate = std::any_of(state->duplicate.begin(), state->duplicate.end(),
        [](bool duplicated) { return duplicated; });
    state->ref_111 = !missing && !duplicate;
    if (build_events) {
        // Count duplicates as Multi even if another board is missing.
        int status = 0;
        if (duplicate) {
            status = 2;
        } else if (state->ref_111) {
            status = 1;
        }
        state->event_status->Fill(status);
        state->update_event_status_title();
    }
    return state->ref_111;
}

double ReferenceAnalysis::corrected_time_ns(int board) const
{
    if (board < 0 || board >= board_count || !state->seen[board]
        || !(state->timing_ns[board] >= 0.0)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return state->timestamp_corrected[board] + state->timing_ns[board];
}

void ReferenceAnalysis::print_summary(bool build_events) const
{
    for (int board = 0; board < board_count; ++board) {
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
    for (const auto& histogram : state->timing_histograms) {
        if (!server.Register("reference/timing_cfd", histogram.get())) {
            throw std::runtime_error(std::string("Cannot register reference CFD histogram: ")
                                     + histogram->GetName());
        }
    }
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
    for (const auto& histogram : state->timing_histograms) {
        if (directory->WriteTObject(histogram.get()) <= 0) {
            throw std::runtime_error(std::string("Cannot write reference CFD histogram: ")
                                     + histogram->GetName());
        }
    }
}

void ReferenceAnalysis::reset_histograms()
{
    state->event_status->Reset();
    state->update_event_status_title();
    for (const auto& histogram : state->timing_histograms) {
        histogram->Reset();
    }
}

}
