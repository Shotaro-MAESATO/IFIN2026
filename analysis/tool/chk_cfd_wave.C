#include "../inc/TWaveformAnalysis.hpp"

#include <TBranch.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TLeaf.h>
#include <TMarker.h>
#include <TMultiGraph.h>
#include <TTree.h>
#include <TUUID.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace {

// Waveform processing settings used by this macro.
constexpr int baseline_start = 0;
constexpr int baseline_end = 101;
constexpr int moving_average_half_window = 20;
constexpr double cfd_fraction = 0.20;
constexpr int cfd_delay_samples = 20;
constexpr double cfd_arm_threshold_adc = 100.0;

template <typename Sample>
void add_waveform(TMultiGraph& graph, const std::vector<Sample>& waveform, Color_t color)
{
    if (waveform.empty()) {
        return;
    }
    auto* trace = new TGraph(static_cast<int>(waveform.size()));
    for (std::size_t sample = 0; sample < waveform.size(); ++sample) {
        trace->SetPoint(static_cast<int>(sample), sample, waveform[sample]);
    }
    trace->SetLineColor(color);
    graph.Add(trace, "L");
}

} // namespace

// For repeated calls in one ROOT session, load once with .L tool/chk_cfd_wave.C.
// Then call chk_cfd_wave(run_num, event_count, module, channel).
void chk_cfd_wave(int run_num, int event_count, int module, int channel)
{
    if (run_num < 0 || run_num > 9999 || event_count < 1 || module < 0 || channel < 0) {
        throw std::invalid_argument("Expected run 0-9999, a positive event count, and nonnegative module/channel");
    }

    std::ostringstream filename;
    filename << "run" << std::setfill('0') << std::setw(4) << run_num << ".root";
    const auto analysis_dir = std::filesystem::absolute(__FILE__).parent_path().parent_path();
    const auto input_path = analysis_dir / "data" / filename.str();
    TFile input(input_path.c_str(), "READ");
    if (input.IsZombie()) {
        throw std::runtime_error("Cannot open " + input_path.string());
    }
    auto* tree = input.Get<TTree>("tree");
    if (!tree) {
        tree = input.Get<TTree>("event");
    }
    if (!tree) {
        throw std::runtime_error("Expected input TTree named tree or event");
    }

    auto* module_leaf = tree->GetLeaf("module");
    auto* channel_leaf = tree->GetLeaf("channel");
    if (!module_leaf || !channel_leaf) {
        module_leaf = tree->GetLeaf("Mod");
        channel_leaf = tree->GetLeaf("Ch");
    }
    auto* waveform_branch = tree->GetBranch("analog_probe1");
    std::vector<Short_t> samples;
    auto* waveform = &samples;
    if (!module_leaf || !channel_leaf || !waveform_branch
        || tree->SetBranchAddress("analog_probe1", &waveform) < 0) {
        throw std::runtime_error("Expected module/channel and analog_probe1 branches");
    }

    art::WaveformAnalyzer analyzer;
    auto config = analyzer.GetConfig();
    config.baselineStart = baseline_start;
    config.baselineEnd = baseline_end;
    config.movingAverageWindow = moving_average_half_window;
    config.cfdFraction = cfd_fraction;
    config.cfdDelay = cfd_delay_samples;
    config.cfdArmThreshold = cfd_arm_threshold_adc;
    analyzer.SetConfig(config);

    const std::array<const char*, 4> titles{
        "Raw waveform;Sample;ADC",
        "Baseline-subtracted waveform;Sample;ADC",
        "Moving average;Sample;ADC",
        "CFD signal;Sample;CFD [ADC]",
    };
    std::array<std::unique_ptr<TMultiGraph>, titles.size()> graphs;
    for (std::size_t stage = 0; stage < graphs.size(); ++stage) {
        graphs[stage] = std::make_unique<TMultiGraph>();
        graphs[stage]->SetTitle(titles[stage]);
    }
    auto timings = std::make_unique<TGraph>();
    timings->SetTitle("CFD timing;Waveform number;CFD timing [samples]");
    timings->SetMarkerStyle(20);
    const std::array<Color_t, 7> colors{kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1,
                                         kOrange + 7, kCyan + 2, kBlack};
    std::vector<Color_t> timing_colors;

    int drawn = 0;
    for (Long64_t entry = 0; entry < tree->GetEntries() && drawn < event_count; ++entry) {
        if (module_leaf->GetBranch()->GetEntry(entry) <= 0 || channel_leaf->GetBranch()->GetEntry(entry) <= 0) {
            throw std::runtime_error("Cannot read input module/channel at entry " + std::to_string(entry));
        }
        if (module_leaf->GetValue() != module || channel_leaf->GetValue() != channel) {
            continue;
        }
        if (waveform_branch->GetEntry(entry) <= 0) {
            throw std::runtime_error("Cannot read waveform at entry " + std::to_string(entry));
        }
        if (waveform->empty()) {
            continue;
        }

        const auto color = colors[drawn % colors.size()];
        add_waveform(*graphs[0], *waveform, color);
        ++drawn;
        if (waveform->size() <= static_cast<std::size_t>(config.baselineEnd)) {
            continue;
        }
        const auto baseline_subtracted = analyzer.subtract_baseline(*waveform);
        const auto smoothed = analyzer.applyMovingFilter(baseline_subtracted);
        std::vector<double> cfd;
        const double timing = analyzer.extractCfdTiming(smoothed, &cfd);
        add_waveform(*graphs[1], baseline_subtracted, color);
        add_waveform(*graphs[2], smoothed, color);
        add_waveform(*graphs[3], cfd, color);
        if (std::isfinite(timing) && timing >= 0.0) {
            timings->SetPoint(timings->GetN(), drawn, timing);
            timing_colors.push_back(color);
        }
    }

    std::cout << filename.str() << " module " << module << " channel " << channel
              << ": " << drawn << " waveforms, " << timings->GetN() << " valid CFD times"
              << " (arm " << config.cfdArmThreshold << " ADC, delay " << config.cfdDelay
              << " samples, fraction " << config.cfdFraction << ")\n";
    if (drawn == 0) {
        return;
    }

    const std::string title = filename.str() + " module " + std::to_string(module)
        + " channel " + std::to_string(channel);
    const TUUID canvas_id;
    const auto canvas_name = std::string("chk_cfd_wave_") + canvas_id.AsString();
    auto* canvas = new TCanvas(canvas_name.c_str(), title.c_str(), 1350, 900);
    canvas->Divide(2, 3);
    for (std::size_t stage = 0; stage < graphs.size(); ++stage) {
        canvas->cd(static_cast<int>(stage) + 1);
        if (graphs[stage]->GetListOfGraphs()) {
            graphs[stage]->SetBit(kCanDelete);
            graphs[stage].release()->Draw("A");
        }
    }
    if (timings->GetN() > 0) {
        canvas->cd(4);
        for (int point = 0; point < timings->GetN(); ++point) {
            auto* crossing = new TMarker(timings->GetPointY(point), 0.0, 20);
            crossing->SetMarkerColor(timing_colors[point]);
            crossing->SetBit(kCanDelete);
            crossing->Draw();
        }
        const auto* times = timings->GetY();
        const auto [first, last] = std::minmax_element(times, times + timings->GetN());
        const double lower_edge = std::floor(*first) - 0.5;
        const double upper_edge = std::ceil(*last) + 0.5;
        const int bins = std::clamp(static_cast<int>((upper_edge - lower_edge) * 2), 5, 200);
        const auto histogram_name = canvas_name + "_timing";
        auto* distribution = new TH1D(histogram_name.c_str(),
            "CFD timing distribution;CFD timing [samples];Waveforms", bins, lower_edge, upper_edge);
        distribution->SetDirectory(nullptr);
        distribution->SetBit(kCanDelete);
        for (int point = 0; point < timings->GetN(); ++point) {
            distribution->Fill(times[point]);
        }

        canvas->cd(5);
        timings->SetBit(kCanDelete);
        timings.release()->Draw("AP");
        canvas->cd(6);
        distribution->Draw("HIST");
    }
    canvas->Modified();
    canvas->Update();
}
