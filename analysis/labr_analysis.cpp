#include "inc/labr_analysis.hpp"

#include <TDirectory.h>
#include <TH1I.h>
#include <THttpServer.h>
#include <TTree.h>

#include <array>
#include <stdexcept>
#include <string>

namespace {

constexpr int detector_count = 25;
constexpr int adc_bins = 1024;
constexpr double adc_min = 0.0;
constexpr double adc_max = 65536.0;
constexpr int energy_bins = 1000;
constexpr double energy_min = 0.0;
constexpr double energy_max = 20.0;

struct Spectra {
    std::unique_ptr<TH1I> adc;
    std::unique_ptr<TH1I> energy;
};

}

namespace ana {

struct LaBrAnalysis::State {
    int size = 0;
    std::vector<int> detector, module, channel;
    std::vector<double> ts, ts_corr, energy;
    std::vector<UShort_t> adc;
    std::array<Spectra, detector_count> spectra;

    template <typename Visitor>
    void visit(Visitor visitor) const
    {
        for (const auto& spectrum : spectra) {
            visitor("LaBr/adc", *spectrum.adc);
            visitor("LaBr/energy", *spectrum.energy);
        }
    }
};

LaBrAnalysis::LaBrAnalysis() : state(std::make_unique<State>())
{
    for (int detector = 0; detector < detector_count; ++detector) {
        const auto number = std::to_string(detector);
        const auto adc_name = "labr_adc_" + number;
        const auto energy_name = "labr_energy_" + number;
        const auto title = "LaBr " + number;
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

LaBrAnalysis::~LaBrAnalysis() = default;

void LaBrAnalysis::add_branches(TTree& tree)
{
    if (!tree.Branch("event_size_labr", &state->size, "event_size_labr/I")
        || !tree.Branch("module_labr", &state->module)
        || !tree.Branch("channel_labr", &state->channel)
        || !tree.Branch("id_labr", &state->detector)
        || !tree.Branch("ts_ns_labr", &state->ts)
        || !tree.Branch("ts_corr_ns_labr", &state->ts_corr)
        || !tree.Branch("adc_labr", &state->adc)
        || !tree.Branch("energy_labr", &state->energy)) {
        throw std::runtime_error("Cannot create LaBr output branches");
    }
}

void LaBrAnalysis::clear_event()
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

void LaBrAnalysis::analyze(int detector, int module, int channel, double ts, double ts_corr, UShort_t adc)
{
    if (detector < 0 || detector >= detector_count) {
        throw std::runtime_error("LaBr detector_seg must be in the range 0 through "
                                 + std::to_string(detector_count - 1));
    }
    state->detector.push_back(detector);
    state->module.push_back(module);
    state->channel.push_back(channel);
    state->ts.push_back(ts);
    state->ts_corr.push_back(ts_corr);
    state->adc.push_back(adc);
    state->energy.push_back(std::numeric_limits<double>::quiet_NaN());
    ++state->size;
    state->spectra[detector].adc->Fill(adc);
}

int LaBrAnalysis::size() const
{
    return state->size;
}

void LaBrAnalysis::write(TDirectory& output) const
{
    state->visit([&](const char* path, TH1I& histogram) {
        auto* directory = output.GetDirectory(path);
        if (!directory) {
            directory = output.mkdir(path);
        }
        if (!directory || directory->WriteTObject(&histogram) <= 0) {
            throw std::runtime_error(std::string("Cannot write LaBr spectrum in ") + path);
        }
    });
}

void LaBrAnalysis::register_histograms(THttpServer& server) const
{
    state->visit([&](const char* path, TH1I& histogram) {
        if (!server.Register(path, &histogram)) {
            throw std::runtime_error(std::string("Cannot register LaBr spectrum in ") + path);
        }
    });
}

void LaBrAnalysis::reset_histograms()
{
    state->visit([](const char*, TH1I& histogram) { histogram.Reset(); });
}

}
