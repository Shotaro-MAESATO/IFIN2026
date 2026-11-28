#include "inc/reference_analysis.hpp"
#include "reference_signal.hpp"
#include "inc/TWaveformAnalysis.hpp"

#include <TTree.h>

#include <array>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace ana {

struct ReferenceAnalysis::State {
    art::WaveformAnalyzer waveform_analyzer;
    std::array<std::vector<Short_t>, board_count> waveforms;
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
    clear_event();
}

ReferenceAnalysis::~ReferenceAnalysis() = default;

void ReferenceAnalysis::add_branches(TTree& tree)
{
    for (int board = 0; board < board_count; ++board) {
        const auto name = "waveform_ref" + std::to_string(board);
        if (!tree.Branch(name.c_str(), &state->waveforms[board])) {
            throw std::runtime_error("Cannot create reference waveform branch: " + name);
        }
    }

    const auto extent = "[" + std::to_string(board_count) + "]";
    if (!tree.Branch("timing_cfd_ref", state->timing_cfd.data(), ("timing_cfd_ref" + extent + "/D").c_str())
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
        state->timing_cfd[board] = analyzer.extractCfdTiming(smoothed);
    }
}

void ReferenceAnalysis::print_summary() const
{
    for (int board = 0; board < board_count; ++board) {
        std::cout << "Reference board " << board << ": " << state->signals[board]
                  << " packed signals, " << state->events_with_multiple[board]
                  << " events with multiple reference signals\n";
    }
}

}
