#include "inc/scintillator_analysis.hpp"

#include <TDirectory.h>
#include <TH1I.h>
#include <THttpServer.h>
#include <TTree.h>

#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

constexpr int adc_bins = 1000;
constexpr double adc_min = 0.0;
constexpr double adc_max = 16000.0;
constexpr int energy_bins = 1000;
constexpr double energy_min = 0.0;
constexpr double energy_max = 20.0;

struct Spectra {
    std::unique_ptr<TH1I> adc;
    std::unique_ptr<TH1I> energy;
};

}

namespace ana {

struct ScintillatorAnalysis::State {
    State(std::string directory, std::string suffix)
        : directory(std::move(directory)), suffix(std::move(suffix))
    {
    }

    const std::string directory;
    const std::string suffix;
    int size = 0;
    std::vector<int> detector, module, channel;
    std::vector<double> ts, ts_corr, energy;
    std::vector<UShort_t> adc;
    std::map<int, Spectra> spectra;

    template <typename Visitor>
    void visit(Visitor visitor) const
    {
        for (const auto& [id, spectrum] : spectra) {
            visitor(directory + "/adc", *spectrum.adc);
            visitor(directory + "/energy", *spectrum.energy);
        }
    }
};

ScintillatorAnalysis::ScintillatorAnalysis(std::string directory, std::string suffix,
                                           const std::set<int>& detector_ids)
    : state(std::make_unique<State>(std::move(directory), std::move(suffix)))
{
    for (int detector : detector_ids) {
        const auto number = std::to_string(detector);
        const auto adc_name = state->suffix + "_adc_" + number;
        const auto energy_name = state->suffix + "_energy_" + number;
        const auto title = state->directory + " " + number;
        auto& spectrum = state->spectra[detector];
        spectrum.adc = std::make_unique<TH1I>(
            adc_name.c_str(), (title + " ADC;ADC;Counts").c_str(), adc_bins, adc_min, adc_max);
        spectrum.adc->SetDirectory(nullptr);
        spectrum.energy = std::make_unique<TH1I>(
            energy_name.c_str(), (title + " calibrated energy;Energy [MeV];Counts").c_str(),
            energy_bins, energy_min, energy_max);
        spectrum.energy->SetDirectory(nullptr);
    }
}

ScintillatorAnalysis::~ScintillatorAnalysis() = default;

void ScintillatorAnalysis::add_branches(TTree& tree)
{
    const auto suffix = "_" + state->suffix;
    const auto size_name = "event_size" + suffix;
    if (!tree.Branch(size_name.c_str(), &state->size, (size_name + "/I").c_str())
        || !tree.Branch(("module" + suffix).c_str(), &state->module)
        || !tree.Branch(("channel" + suffix).c_str(), &state->channel)
        || !tree.Branch(("id" + suffix).c_str(), &state->detector)
        || !tree.Branch(("ts_ns" + suffix).c_str(), &state->ts)
        || !tree.Branch(("ts_corr_ns" + suffix).c_str(), &state->ts_corr)
        || !tree.Branch(("adc" + suffix).c_str(), &state->adc)
        || !tree.Branch(("energy" + suffix).c_str(), &state->energy)) {
        throw std::runtime_error("Cannot create " + state->directory + " output branches");
    }
}

void ScintillatorAnalysis::clear_event()
{
    state->size = 0;
    state->detector.clear();
    state->module.clear();
    state->channel.clear();
    state->ts.clear();
    state->ts_corr.clear();
    state->adc.clear();
    state->energy.clear();
}

void ScintillatorAnalysis::analyze(int detector, int module, int channel, double ts, double ts_corr, UShort_t adc)
{
    const auto spectrum = state->spectra.find(detector);
    if (spectrum == state->spectra.end()) {
        throw std::runtime_error("Invalid " + state->directory + " detector_seg: "
                                 + std::to_string(detector));
    }
    state->detector.push_back(detector);
    state->module.push_back(module);
    state->channel.push_back(channel);
    state->ts.push_back(ts);
    state->ts_corr.push_back(ts_corr);
    state->adc.push_back(adc);
    state->energy.push_back(std::numeric_limits<double>::quiet_NaN());
    ++state->size;
    spectrum->second.adc->Fill(adc);
}

int ScintillatorAnalysis::size() const
{
    return state->size;
}

void ScintillatorAnalysis::write(TDirectory& output) const
{
    state->visit([&](const std::string& path, TH1I& histogram) {
        auto* directory = output.GetDirectory(path.c_str());
        if (!directory) {
            directory = output.mkdir(path.c_str());
        }
        if (!directory || directory->WriteTObject(&histogram) <= 0) {
            throw std::runtime_error("Cannot write scintillator spectrum in " + path);
        }
    });
}

void ScintillatorAnalysis::register_histograms(THttpServer& server) const
{
    state->visit([&](const std::string& path, TH1I& histogram) {
        if (!server.Register(path.c_str(), &histogram)) {
            throw std::runtime_error("Cannot register scintillator spectrum in " + path);
        }
    });
}

void ScintillatorAnalysis::reset_histograms()
{
    state->visit([](const std::string&, TH1I& histogram) { histogram.Reset(); });
}

}
