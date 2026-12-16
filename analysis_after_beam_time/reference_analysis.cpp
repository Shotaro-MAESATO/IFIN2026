#include "inc/histogram_directory.hpp"
#include "inc/reference_analysis.hpp"
#include "inc/run_title.hpp"
#include "inc/detector_type.hpp"
#include "reference_signal.hpp"
#include "inc/TWaveformAnalysis.hpp"

#include <TDirectory.h>
#include <TH1I.h>
#include <THttpServer.h>
#include <TTree.h>

#include <algorithm>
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

constexpr double missing_timing = std::numeric_limits<double>::quiet_NaN();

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
          input_channel(board_slots, -1),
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
    std::unique_ptr<TH1I> event_status;
    std::vector<std::vector<Short_t>> waveforms;
    std::vector<std::vector<double>> waveform_bsub, waveform_ma, waveform_cfd;
    std::vector<double> timing_ns;
    std::vector<double> timestamp;
    std::vector<double> timestamp_corrected;
    std::vector<bool> seen;
    std::vector<int> input_channel;
    std::unique_ptr<Bool_t[]> duplicate;
    std::vector<Long64_t> signals;
    std::vector<Long64_t> events_with_multiple;
    bool ref_all1 = false;
    bool refall_labr = false;
    // Counts include every reference channel on a board serving LaBr or CeBr.
    std::map<int, unsigned int> labr_board_ref_counts;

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
    }

    RunTitle run_title;

    void update_event_status_title()
    {
        const double total = event_status->GetEntries();
        if (total == 0.0) {
            run_title.set(*event_status, "Reference status - Good: n/a (0/0)");
            return;
        }
        const double good = event_status->GetBinContent(2);
        char title[128];
        std::snprintf(title, sizeof(title), "Reference status - Good: %.2f%% (%.0f/%.0f)",
                      100.0 * good / total, good, total);
        run_title.set(*event_status, title);
    }
};

ReferenceAnalysis::ReferenceAnalysis(const std::set<int>& modules, const DetectorLut& lut)
    : state(std::make_unique<State>(modules))
{
    for (const auto& [module_channel, address] : lut) {
        const auto type = static_cast<DetectorType>(address.detector_type);
        if (type == DetectorType::LaBr || type == DetectorType::CeBr) {
            state->labr_board_ref_counts.try_emplace(module_channel.first, 0);
        }
        if (type == DetectorType::ReferenceSignal) {
            const auto [module, channel] = module_channel;
            // Reference channels are counted by the physical module/channel key.
            // detector_ch is a LUT label and need not equal the input channel.
            if (address.detector_seg != module) {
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

void ReferenceAnalysis::add_branches(TTree& tree, bool save_processed_waveforms, bool save_waveforms)
{
    const auto extent = "[" + std::to_string(state->board_slots) + "]";
    if (!tree.Branch("ref_all1", &state->ref_all1, "ref_all1/O")
        || !tree.Branch("refall_labr", &state->refall_labr, "refall_labr/O")
        || !tree.Branch("duplicate_ref", state->duplicate.get(), ("duplicate_ref" + extent + "/O").c_str())
        || !tree.Branch("channel_ref", state->input_channel.data(), ("channel_ref" + extent + "/I").c_str())
        || !tree.Branch("ts_ns_ref", state->timestamp.data(), ("ts_ns_ref" + extent + "/D").c_str())
        || !tree.Branch("ts_corr_ns_ref", state->timestamp_corrected.data(),
                        ("ts_corr_ns_ref" + extent + "/D").c_str())
        || !tree.Branch("timing_ns_ref", state->timing_ns.data(), ("timing_ns_ref" + extent + "/D").c_str())
        || (save_waveforms && !tree.Branch("waveform_ref", &state->waveforms))) {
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
    std::fill(state->input_channel.begin(), state->input_channel.end(), -1);
    state->ref_all1 = false;
    state->refall_labr = false;
    for (auto& item : state->labr_board_ref_counts) item.second = 0;
    for (auto& [address, count] : state->reference_counts) {
        count = 0;
    }
    std::fill_n(state->duplicate.get(), state->board_slots, false);
}

void ReferenceAnalysis::analyze(int board, int channel, double timestamp_ns, double corrected_ns,
                                const std::vector<Short_t>& waveform)
{
    auto& count = state->reference_counts.at({board, channel});
    ++count;
    auto labr_board = state->labr_board_ref_counts.find(board);
    if (labr_board != state->labr_board_ref_counts.end()) ++labr_board->second;
    ++state->signals.at(board);
    if (count > 1 && !state->duplicate[board]) {
        state->duplicate[board] = true;
        ++state->events_with_multiple[board];
    }

    if (state->seen[board]) {
        return;
    }

    const bool save_waveforms = !state->waveform_cfd.empty();
    const double timing = state->extract_timing_samples(waveform, board, save_waveforms);
    const double timing_ns = timing >= 0.0 ? timing * waveform_sample_period_ns : timing;

    // Retain the first reference payload for each board in the output branches.
    state->seen[board] = true;
    state->input_channel[board] = channel;
    state->waveforms[board] = waveform;
    state->timestamp[board] = timestamp_ns;
    state->timestamp_corrected[board] = corrected_ns;
    state->timing_ns[board] = timing_ns;
    if (timing >= 0.0) {
        state->timing_histograms.at(board)->Fill(timing);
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
    const auto& counts = state->labr_board_ref_counts;
    state->refall_labr = !counts.empty() && std::all_of(counts.begin(), counts.end(),
        [](const auto& board) { return board.second == 1; });
    if (build_events) {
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

double ReferenceAnalysis::corrected_timestamp_ns(int board) const
{
    if (board < 0 || static_cast<std::size_t>(board) >= state->board_slots || !state->seen[board])
        return std::numeric_limits<double>::quiet_NaN();
    return state->timestamp_corrected[board];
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

void ReferenceAnalysis::apply_run_title(const RunTitle& title)
{
    state->run_title = title;
    state->update_event_status_title();
    state->visit_timing_histograms(title);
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
    auto* directory = &ana::histogram_directory(output, "reference/timing_cfd");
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

std::vector<ana::ReferenceHit> ana::ReferenceAnalysis::event_hits() const
{
    std::vector<ReferenceHit> hits;
    for (int board : state->module_numbers) {
        hits.push_back({board, state->input_channel[board], state->seen[board], state->duplicate[board],
            state->timestamp[board], state->timestamp_corrected[board], state->timing_ns[board]});
    }
    return hits;
}
