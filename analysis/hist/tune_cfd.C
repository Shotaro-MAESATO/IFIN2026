#include "../inc/TWaveformAnalysis.hpp"

#include <TBranch.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLeaf.h>
#include <TLine.h>
#include <TPad.h>
#include <TTree.h>

#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void draw_cfd_trace(const std::vector<double>& samples, const char* title,
                    Color_t color, double guide, double crossing)
{
    TGraph graph(static_cast<int>(samples.size()));
    graph.SetTitle(title);
    graph.SetLineColor(color);
    for (std::size_t i = 0; i < samples.size(); ++i) {
        graph.SetPoint(i, i, samples[i]);
    }
    if (guide < graph.GetHistogram()->GetMinimum()) graph.SetMinimum(guide);
    if (guide > graph.GetHistogram()->GetMaximum()) graph.SetMaximum(guide);
    graph.DrawClone("AL");
    gPad->Update();

    TLine horizontal(0, guide, samples.size() - 1, guide);
    horizontal.SetLineStyle(2);
    horizontal.DrawClone();
    if (crossing >= 0) {
        TLine marker(crossing, gPad->GetUymin(), crossing, gPad->GetUymax());
        marker.SetLineColor(kRed + 1);
        marker.SetLineWidth(2);
        marker.DrawClone();
    }
}

}

void tune_cfd(int target_module = 0, int target_channel = 7,
              double fraction = art::ProcessingConfig{}.cfdFraction,
              int delay = art::ProcessingConfig{}.cfdDelay,
              double arm_threshold = art::ProcessingConfig{}.cfdArmThreshold,
              const char* input_path = "")
{
    if (target_module < 0 || target_channel < 0 || !(fraction > 0 && fraction < 1) || delay < 1
        || !std::isfinite(arm_threshold) || arm_threshold < 0) {
        throw std::invalid_argument("Expected nonnegative module/channel, 0 < fraction < 1, positive delay and nonnegative threshold");
    }

    const auto path = *input_path ? std::filesystem::path(input_path)
        : std::filesystem::absolute(__FILE__).parent_path().parent_path() / "rawdata/run0020.root";
    TFile input(path.c_str(), "READ");
    if (input.IsZombie()) throw std::runtime_error("Cannot open " + path.string());
    auto* tree = input.Get<TTree>("event");
    if (!tree) tree = input.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Cannot find the raw input tree");

    auto* module = tree->GetLeaf("module");
    auto* channel = tree->GetLeaf("channel");
    if (!module || !channel) throw std::runtime_error("Expected input leaves module and channel");
    tree->SetBranchStatus("*", false);
    for (auto name : {"module", "channel", "analog_probe1"}) tree->SetBranchStatus(name, true);
    std::vector<Short_t> waveform_samples;
    auto* waveform = &waveform_samples;
    if (tree->SetBranchAddress("analog_probe1", &waveform) < 0) {
        throw std::runtime_error("Cannot read input waveform branch analog_probe1");
    }

    art::WaveformAnalyzer analyzer;
    auto config = analyzer.GetConfig();
    config.cfdFraction = fraction;
    config.cfdDelay = delay;
    config.cfdArmThreshold = arm_threshold;
    analyzer.SetConfig(config);

    std::vector<double> smoothed;
    double crossing = -1;
    const Long64_t end = tree->GetEntries();
    Long64_t selected = 0;
    for (; selected < end; ++selected) {
        if (module->GetBranch()->GetEntry(selected) <= 0 || channel->GetBranch()->GetEntry(selected) <= 0) {
            throw std::runtime_error("Cannot read input module/channel");
        }
        if (module->GetValue() != target_module || channel->GetValue() != target_channel) continue;
        if (tree->GetBranch("analog_probe1")->GetEntry(selected) <= 0) {
            throw std::runtime_error("Cannot read selected waveform");
        }
        if (waveform->size() <= static_cast<std::size_t>(std::max(config.baselineEnd, delay))) continue;
        smoothed = analyzer.applyMovingFilter(analyzer.subtract_baseline(*waveform));
        crossing = analyzer.extractCfdTiming(smoothed);
        break;
    }
    if (selected == end) throw std::runtime_error("No usable waveform for the requested module/channel");

    const auto signal = analyzer.makeCfdSignal(smoothed);
    const auto label = "Input entry " + std::to_string(selected)
        + ", module " + std::to_string(static_cast<int>(module->GetValue()))
        + ", channel " + std::to_string(static_cast<int>(channel->GetValue()));
    auto* canvas = new TCanvas("cfd_tuning", label.c_str(), 1100, 750);
    canvas->Divide(1, 2);
    canvas->cd(1);
    draw_cfd_trace(smoothed, (label + ";Sample;Smoothed amplitude [ADC]").c_str(),
                   kBlue + 1, arm_threshold, crossing);
    canvas->cd(2);
    draw_cfd_trace(signal, "CFD signal;Sample;CFD amplitude [ADC]", kBlack, 0, crossing);
    canvas->Modified();
    canvas->Update();
    tree->ResetBranchAddresses();

    std::cout << label << ", fraction=" << fraction << ", delay=" << delay
              << " samples, arm threshold=" << arm_threshold << " ADC, CFD timing=" << crossing
              << (crossing >= 0 ? " samples\n" : " (no crossing)\n");
}
