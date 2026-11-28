#include "inc/reference_analysis.hpp"
#include "reference_signal.hpp"
#include "inc/TWaveformAnalysis.hpp"

#include <TDirectory.h>
#include <TH1I.h>
#include <THttpServer.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace ana {

struct ReferenceAnalysis::State {
    art::WaveformAnalyzer waveform_analyzer;
    std::array<std::unique_ptr<TH1I>, board_count> timing_histograms;
    std::vector<std::vector<Short_t>> waveforms =
        std::vector<std::vector<Short_t>>(board_count);
    std::array<double, board_count> timing_cfd{};
    std::array<double, board_count> timestamp{};
    std::array<double, board_count> timestamp_corrected{};
    std::array<bool, board_count> seen{};
    std::array<bool, board_count> duplicate{};
    std::array<Long64_t, board_count> signals{};
    std::array<Long64_t, board_count> events_with_multiple{};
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
    clear_event();
}

ReferenceAnalysis::~ReferenceAnalysis() = default;

void ReferenceAnalysis::add_branches(TTree& tree)
{
    if (!tree.Branch("waveform_ref", &state->waveforms)) {
        throw std::runtime_error("Cannot create reference waveform branch");
    }

    const auto extent = "[" + std::to_string(board_count) + "]";
    if (!tree.Branch("timing_ref", state->timing_cfd.data(), ("timing_ref" + extent + "/D").c_str())
        || !tree.Branch("timestamp_ns_ref", state->timestamp.data(), ("timestamp_ns_ref" + extent + "/D").c_str())
        || !tree.Branch("timestamp_corrected_ns_ref", state->timestamp_corrected.data(),
                        ("timestamp_corrected_ns_ref" + extent + "/D").c_str())
        || !tree.Branch("duplicate_ref", state->duplicate.data(), ("duplicate_ref" + extent + "/O").c_str())) {
        throw std::runtime_error("Cannot create reference timing or duplicate branches");
    }
}

void ReferenceAnalysis::clear_event()
{
    for (auto& waveform : state->waveforms) {
        waveform.clear();
    }
    const double missing = std::numeric_limits<double>::quiet_NaN();
    state->timing_cfd.fill(missing);
    state->timestamp.fill(missing);
    state->timestamp_corrected.fill(missing);
    state->seen.fill(false);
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
        state->timing_cfd[board] = timing;
        if (timing >= 0.0) {
            state->timing_histograms[board]->Fill(timing);
        }
    }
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
    for (const auto& histogram : state->timing_histograms) {
        TH1I snapshot(*histogram);
        snapshot.SetDirectory(nullptr);
        const int first = snapshot.FindFirstBinAbove(0.0);
        const int last = snapshot.FindLastBinAbove(0.0);
        if (first > 0 && last >= first) {
            constexpr int display_margin_bins = 10;
            snapshot.GetXaxis()->SetRange(std::max(1, first - display_margin_bins),
                                          std::min(snapshot.GetNbinsX(), last + display_margin_bins));
        }
        if (directory->WriteTObject(&snapshot) <= 0) {
            throw std::runtime_error(std::string("Cannot write reference CFD histogram: ")
                                     + histogram->GetName());
        }
    }
}

void ReferenceAnalysis::reset_histograms()
{
    for (const auto& histogram : state->timing_histograms) {
        histogram->Reset();
    }
}

}
