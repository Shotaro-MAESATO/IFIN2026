#include "inc/histogram_directory.hpp"
#include "inc/scintillator_analysis.hpp"

#include <TDirectory.h>
#include <TH1I.h>
#include <THttpServer.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <set>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

constexpr const char* group_names[] = {"A", "B", "C", "-B", "-A"};

constexpr int adc_bins = 1000;
constexpr double adc_min = 0.0;
constexpr double adc_max = 16000.0;
constexpr int energy_bins = 1000;
constexpr double energy_min = 0.0;
constexpr double energy_max = 20.0;

struct Spectra {
    std::unique_ptr<TH1I> adc;
    std::unique_ptr<TH1I> energy;
    std::unique_ptr<TH1I> bgo_coin;
    std::unique_ptr<TH1I> bgo_no_coin;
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
    std::vector<int> detector, segment, detector_channel, module, channel;
    std::vector<double> ts, ts_corr, energy;
    std::vector<UShort_t> adc;
    std::map<int, Spectra> spectra;
    std::map<int, std::pair<double, double>> calibrations;
    std::vector<bool> bgo_coin;
    bool save_bgo_coincidence = false;

    template <typename Visitor>
    void visit(Visitor visitor) const
    {
        for (const auto& [id, spectrum] : spectra) {
            const auto group = directory + "/" + group_names[id / 5];
            visitor(group + "/adc", *spectrum.adc);
            visitor(group + "/energy", *spectrum.energy);
            if (spectrum.bgo_coin) {
                visitor(group + "/bgo_coin", *spectrum.bgo_coin);
                visitor(group + "/bgo_no_coin", *spectrum.bgo_no_coin);
            }
        }
    }
};

ScintillatorAnalysis::ScintillatorAnalysis(std::string directory, std::string suffix,
                                           const std::set<int>& detector_ids,
                                           bool save_bgo_coincidence, const std::string& calibration_path)
    : state(std::make_unique<State>(std::move(directory), std::move(suffix)))
{
    state->save_bgo_coincidence = save_bgo_coincidence;
    if (!calibration_path.empty()) {
        std::ifstream input(calibration_path);
        if (!input) {
            throw std::runtime_error("Cannot open calibration table: " + calibration_path);
        }
        std::set<int> seen;
        std::string line;
        while (std::getline(input, line)) {
            line = line.substr(0, line.find('#'));
            std::istringstream row(line);
            row >> std::ws;
            if (row.eof() || line.find("id\tseg\tch\tstatus") == 0) continue;
            int id, segment, channel, status;
            std::string offset_text, slope_text, extra;
            if (!(row >> id >> segment >> channel >> status >> offset_text >> slope_text)
                || (row >> extra) || segment < 0 || segment >= 5 || channel < 1 || channel > 5
                || id != segment * 5 + channel - 1 || !detector_ids.count(id)
                || status < 0 || status > 2 || !seen.insert(id).second) {
                throw std::runtime_error("Invalid calibration row: " + line);
            }
            if (status != 0) continue;
            double offset, slope;
            std::istringstream coefficients(offset_text + " " + slope_text);
            if (!(coefficients >> offset >> slope) || (coefficients >> extra)
                || !std::isfinite(offset) || !std::isfinite(slope) || slope <= 0) {
                throw std::runtime_error("Invalid calibration coefficients: " + line);
            }
            state->calibrations.emplace(id, std::make_pair(offset, slope));
        }
        if (input.bad() || state->calibrations.empty()) {
            throw std::runtime_error("No usable calibration values: " + calibration_path);
        }
    }

    for (int detector : detector_ids) {
        const auto number = std::string(group_names[detector / 5]) + std::to_string(detector % 5 + 1);
        const auto adc_name = state->suffix + "_adc_" + number;
        const auto energy_name = state->suffix + "_energy_" + number;
        const auto title = state->directory + " " + group_names[detector / 5] + std::to_string(detector % 5 + 1);
        auto& spectrum = state->spectra[detector];
        spectrum.adc = std::make_unique<TH1I>(
            adc_name.c_str(), (title + " ADC;ADC;Counts").c_str(), adc_bins, adc_min, adc_max);
        spectrum.adc->SetDirectory(nullptr);
        spectrum.energy = std::make_unique<TH1I>(
            energy_name.c_str(), (title + " calibrated energy;Energy [MeV];Counts").c_str(),
            energy_bins, energy_min, energy_max);
        spectrum.energy->SetDirectory(nullptr);
        if (state->save_bgo_coincidence) {
            const auto coin_name = state->suffix + "_bgo_coin_adc_" + number;
            spectrum.bgo_coin = std::make_unique<TH1I>(
                coin_name.c_str(), (title + " ADC in coincidence with BGO;ADC;Counts").c_str(),
                adc_bins, adc_min, adc_max);
            spectrum.bgo_coin->SetDirectory(nullptr);
            const auto no_coin_name = state->suffix + "_bgo_no_coin_adc_" + number;
            spectrum.bgo_no_coin = std::make_unique<TH1I>(
                no_coin_name.c_str(), (title + " ADC without matching BGO;ADC;Counts").c_str(),
                adc_bins, adc_min, adc_max);
            spectrum.bgo_no_coin->SetDirectory(nullptr);
        }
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
        || !tree.Branch(("seg" + suffix).c_str(), &state->segment)
        || !tree.Branch(("ch" + suffix).c_str(), &state->detector_channel)
        || !tree.Branch(("ts_ns" + suffix).c_str(), &state->ts)
        || !tree.Branch(("ts_corr_ns" + suffix).c_str(), &state->ts_corr)
        || !tree.Branch(("adc" + suffix).c_str(), &state->adc)
        || !tree.Branch(("energy" + suffix).c_str(), &state->energy)
        || (state->save_bgo_coincidence && !tree.Branch("bgo_coin_labr", &state->bgo_coin))) {
        throw std::runtime_error("Cannot create " + state->directory + " output branches");
    }
}

void ScintillatorAnalysis::clear_event()
{
    state->size = 0;
    state->detector.clear();
    state->segment.clear();
    state->detector_channel.clear();
    state->module.clear();
    state->channel.clear();
    state->ts.clear();
    state->ts_corr.clear();
    state->adc.clear();
    state->energy.clear();
    state->bgo_coin.clear();
}

void ScintillatorAnalysis::analyze(int segment, int detector_channel, int module, int channel, double ts, double ts_corr, UShort_t adc)
{
    if (segment < 0 || segment >= 5 || detector_channel < 1 || detector_channel > 5) {
        throw std::runtime_error("Invalid scintillator segment/channel");
    }
    // Preserve the original flat ID while identifying hits by both LUT coordinates.
    const int detector = segment * 5 + detector_channel - 1;
    const auto spectrum = state->spectra.find(detector);
    if (spectrum == state->spectra.end()) {
        throw std::runtime_error("Invalid " + state->directory + " detector_seg: "
                                 + std::to_string(detector));
    }
    state->detector.push_back(detector);
    state->segment.push_back(segment);
    state->detector_channel.push_back(detector_channel);
    state->module.push_back(module);
    state->channel.push_back(channel);
    state->ts.push_back(ts);
    state->ts_corr.push_back(ts_corr);
    state->adc.push_back(adc);
    double energy = std::numeric_limits<double>::quiet_NaN();
    const auto calibration = state->calibrations.find(detector);
    if (calibration != state->calibrations.end()) {
        const auto& [offset, slope] = calibration->second;
        energy = offset + slope * adc;
        spectrum->second.energy->Fill(energy);
    }
    state->energy.push_back(energy);
    ++state->size;
    spectrum->second.adc->Fill(adc);
}

void ScintillatorAnalysis::match_bgo(const ScintillatorAnalysis& bgo)
{
    const auto& bgo_ids = bgo.state->detector;
    for (std::size_t index = 0; index < state->detector.size(); ++index) {
        const int id = state->detector[index];
        const bool matched = std::find(bgo_ids.begin(), bgo_ids.end(), id) != bgo_ids.end();
        state->bgo_coin.push_back(matched);
        auto& spectrum = state->spectra.at(id);
        auto& histogram = matched ? *spectrum.bgo_coin : *spectrum.bgo_no_coin;
        histogram.Fill(state->adc[index]);
    }
}

int ScintillatorAnalysis::size() const
{
    return state->size;
}

void ScintillatorAnalysis::write(TDirectory& output) const
{
    state->visit([&](const std::string& path, TH1I& histogram) {
        auto* directory = &ana::histogram_directory(output, path);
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
