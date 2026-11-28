#include "../inc/TWaveformAnalysis.hpp"
#include "../inc/detector_id_lookup.hpp"

#include <TBranch.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLeaf.h>
#include <TTree.h>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>

namespace {

using Channel = ana::ModuleChannel;
using Waveforms = std::map<Channel, std::vector<std::vector<double>>>;

struct ScanPoint {
    art::ProcessingConfig config;
    double efficiency;
    double width;
    std::size_t measured_channels;
};

ScanPoint evaluate_cfd(art::WaveformAnalyzer& analyzer, const art::ProcessingConfig& config,
                       const Waveforms& waveforms, TDirectory* output = nullptr)
{
    analyzer.SetConfig(config);
    std::vector<double> widths;
    std::size_t total = 0;
    std::size_t found = 0;
    for (const auto& [address, traces] : waveforms) {
        std::vector<double> times;
        total += traces.size();
        for (const auto& trace : traces) {
            const double time = analyzer.extractCfdTiming(trace);
            if (time >= 0) times.push_back(time);
        }
        found += times.size();
        std::sort(times.begin(), times.end());
        if (times.size() >= 20 && times.size() * 10 >= traces.size() * 9) {
            const auto quantile = [&](double fraction) {
                const double index = fraction * (times.size() - 1);
                const auto lower = static_cast<std::size_t>(index);
                return times[lower] + (index - lower) * (times[lower + 1] - times[lower]);
            };
            widths.push_back(quantile(0.84) - quantile(0.16));
        }
        if (output) {
            const auto name = "cfd_m" + std::to_string(address.first) + "_ch" + std::to_string(address.second);
            const auto samples = std::max_element(traces.begin(), traces.end(), [](const auto& a, const auto& b) {
                return a.size() < b.size();
            })->size();
            TH1D histogram(name.c_str(), "CFD timing;Timing [samples];Signals", samples, 0, samples);
            histogram.SetDirectory(nullptr);
            for (double time : times) histogram.Fill(time);
            if (output->WriteTObject(&histogram) <= 0) throw std::runtime_error("Cannot write CFD histogram");
        }
    }
    std::sort(widths.begin(), widths.end());
    const auto middle = widths.size() / 2;
    const double width = widths.empty() ? std::numeric_limits<double>::infinity()
        : (widths[middle] + widths[(widths.size() - 1) / 2]) / 2;
    return {config, static_cast<double>(found) / total, width, widths.size()};
}

}

void scan_cfd(int max_waveforms_per_channel = 96, const char* input_path = "",
              const char* output_prefix = "", int target_module = -1, int target_channel = -1,
              Long64_t first_entry = 0)
{
    if (max_waveforms_per_channel < 20 || target_module < -1 || target_channel < -1 || first_entry < 0) {
        throw std::invalid_argument("Expected at least 20 waveforms per channel and valid module/channel and first entry");
    }
    namespace fs = std::filesystem;
    const auto directory = fs::absolute(__FILE__).parent_path();
    const auto analysis = directory.parent_path();
    const fs::path input_name = *input_path ? fs::path(input_path) : analysis / "rawdata/run0020.root";
    const fs::path prefix = *output_prefix ? fs::path(output_prefix)
        : directory / (input_name.stem().string() + "_cfd_scan");
    const auto lut = ana::load_all_module_luts(analysis / "lut/modules.txt");
    TFile input(input_name.c_str(), "READ");
    auto* tree = input.Get<TTree>("event");
    if (!tree) tree = input.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Cannot find raw input tree");
    tree->SetBranchStatus("*", false);
    for (const auto* name : {"module", "channel", "energy", "analog_probe1"}) {
        if (!tree->GetBranch(name)) throw std::runtime_error(std::string("Missing input branch: ") + name);
        tree->SetBranchStatus(name, true);
    }
    auto* module = tree->GetLeaf("module");
    auto* channel = tree->GetLeaf("channel");
    auto* adc = tree->GetLeaf("energy");
    auto* wave_branch = tree->GetBranch("analog_probe1");
    std::vector<Short_t> waveform_samples;
    auto* waveform = &waveform_samples;
    if (!module || !channel || !adc || tree->SetBranchAddress("analog_probe1", &waveform) < 0) {
        throw std::runtime_error("Cannot bind raw waveform input");
    }

    Waveforms traces;
    for (const auto& [address, detector] : lut) {
        if (detector.detector_id == 0 && (target_module < 0 || address.first == target_module)
            && (target_channel < 0 || address.second == target_channel)) {
            traces.try_emplace(address);
        }
    }
    art::WaveformAnalyzer analyzer;
    const auto current = analyzer.GetConfig();
    auto pending = traces.size();
    for (Long64_t i = first_entry; i < tree->GetEntries() && pending > 0; ++i) {
        if (module->GetBranch()->GetEntry(i) <= 0 || channel->GetBranch()->GetEntry(i) <= 0) {
            throw std::runtime_error("Cannot read module/channel in scan");
        }
        auto match = traces.find({module->GetValue(), channel->GetValue()});
        if (match == traces.end() || match->second.size() >= static_cast<std::size_t>(max_waveforms_per_channel)) continue;
        if (adc->GetBranch()->GetEntry(i) <= 0) throw std::runtime_error("Cannot read ADC in scan");
        if (adc->GetValue() < 500 || adc->GetValue() >= 6000) continue;
        if (wave_branch->GetEntry(i) <= 0) throw std::runtime_error("Cannot read waveform in scan");
        if (waveform->size() <= static_cast<std::size_t>(current.baselineEnd)) continue;
        match->second.push_back(analyzer.applyMovingFilter(analyzer.subtract_baseline(*waveform)));
        if (match->second.size() == static_cast<std::size_t>(max_waveforms_per_channel)) --pending;
    }
    tree->ResetBranchAddresses();
    for (auto it = traces.begin(); it != traces.end();) {
        if (it->second.size() < 20) it = traces.erase(it);
        else ++it;
    }
    if (traces.empty()) throw std::runtime_error("No selected silicon channels have 20 usable waveforms");

    const auto baseline = evaluate_cfd(analyzer, current, traces);
    auto best = baseline;
    std::ofstream report(prefix.string() + ".tsv");
    if (!report) throw std::runtime_error("Cannot create CFD scan table");
    report << "# First input entry: " << first_entry << "\n"
           << "# Raw ADC selection: 500 <= adc < 6000. Width is median channel P84-P16 [samples].\n"
           << "fraction\tdelay_samples\tarm_adc\tefficiency\twidth_samples\tchannels\n";
    const auto log = [&](const ScanPoint& point) {
        report << point.config.cfdFraction << '\t' << point.config.cfdDelay << '\t'
               << point.config.cfdArmThreshold << '\t' << point.efficiency << '\t'
               << point.width << '\t' << point.measured_channels << '\n';
    };
    log(baseline);
    for (double fraction : {0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60}) {
        for (int delay : {8, 12, 16, 20, 24, 32, 40, 48, 56, 64}) {
            for (double threshold : {50., 100., 150., 200.}) {
                auto config = current;
                config.cfdFraction = fraction;
                config.cfdDelay = delay;
                config.cfdArmThreshold = threshold;
                const auto point = evaluate_cfd(analyzer, config, traces);
                log(point);
                if (point.efficiency >= baseline.efficiency - 0.01
                    && point.measured_channels >= baseline.measured_channels && point.width < best.width) {
                    best = point;
                }
            }
        }
    }

    TFile output((prefix.string() + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot create CFD histogram file");
    auto* current_directory = output.mkdir("current");
    auto* best_directory = output.mkdir("recommended");
    if (!current_directory || !best_directory) throw std::runtime_error("Cannot create CFD histogram directories");
    evaluate_cfd(analyzer, current, traces, current_directory);
    evaluate_cfd(analyzer, best.config, traces, best_directory);
    output.Close();
    report.flush();
    if (!report || output.TestBit(TFile::kWriteError)) throw std::runtime_error("Cannot finish writing CFD scan");
    std::cout << "Current (" << baseline.config.cfdFraction << ", " << baseline.config.cfdDelay
              << ", " << baseline.config.cfdArmThreshold << "): " << baseline.width
              << " samples, efficiency " << baseline.efficiency << ", " << baseline.measured_channels << " channels\n"
              << "Recommended (" << best.config.cfdFraction << ", " << best.config.cfdDelay
              << ", " << best.config.cfdArmThreshold << "): " << best.width
              << " samples, efficiency " << best.efficiency << ", " << best.measured_channels << " channels\n";
}
