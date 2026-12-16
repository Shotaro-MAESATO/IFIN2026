#include "inc/histogram_directory.hpp"
#include "inc/detector_type.hpp"
#include "inc/scintillator_analysis.hpp"
#include "inc/run_title.hpp"
#include "inc/reference_analysis.hpp"

#include <TDirectory.h>
#include <TH1I.h>
#include <TH1D.h>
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

// Corrected timestamp differences include the event-builder reference advance.
constexpr int timing_bins = 2000;
constexpr double timing_min_ns = -1000.0;
constexpr double timing_max_ns = 1000.0;

struct EnergyCalibration {
    double offset;
    double slope;
    double quadratic;

    double energy_mev(double adc) const
    {
        return offset + adc * (slope + adc * quadratic);
    }
};

struct Spectra {
    using StateSpectra = std::array<std::unique_ptr<TH1I>, ana::carbon12::kinematic_gates.size()>;
    StateSpectra gated_energy;
    std::unique_ptr<TH1I> reference_timing;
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
        alpha_energy.SetDirectory(nullptr);
        alpha_timing.SetDirectory(nullptr);
        for (size_t i = 0; i < carbon12::kinematic_gates.size(); ++i) {
            const std::string state = carbon12::kinematic_gates[i].state;
            const auto energy_name = "h_rosphere_energy_alpha_kinema_" + state;
            const auto timing_name = "h_rosphere_dt_ref_alpha_kinema_" + state;
            state_energy[i] = std::make_unique<TH1I>(energy_name.c_str(),
                ("ROSPHERE, alpha + kinema " + state + ";Energy [MeV];Signals").c_str(),
                energy_bins, energy_min, energy_max);
            state_timing[i] = std::make_unique<TH1I>(timing_name.c_str(),
                ("ROSPHERE, alpha + kinema " + state + ";Hit - reference [ns];Signals").c_str(),
                timing_bins, timing_min_ns, timing_max_ns);
            state_energy[i]->SetDirectory(nullptr);
            state_timing[i]->SetDirectory(nullptr);
        }
    }

    const std::string directory;
    const std::string suffix;
    int size = 0;
    std::vector<int> detector, segment, detector_channel, module, channel;
    std::vector<double> ts, ts_corr, energy;
    std::vector<double> dt_ns; // Same hit indices as energy; NaN without a matching module reference.
    std::vector<UShort_t> adc;
    std::map<int, Spectra> spectra;
    std::map<int, DetectorType> detector_types;
    std::map<int, EnergyCalibration> calibrations;
    std::vector<bool> bgo_coin;
    bool save_bgo_coincidence = false;
    Spectra::StateSpectra state_energy, state_timing;
    mutable TH1I alpha_energy{"h_rosphere_energy_alpha_kinema",
        "ROSPHERE, alpha and kinematics gates;Energy [MeV];Signals", energy_bins, energy_min, energy_max};
    mutable TH1I alpha_timing{"h_rosphere_dt_ref_alpha_kinema",
        "ROSPHERE, alpha and kinematics gates;Hit - reference [ns];Signals",
        timing_bins, timing_min_ns, timing_max_ns};


    template <typename Visitor>
    void visit(Visitor visitor) const
    {
        if (save_bgo_coincidence) {
            visitor("analysis/gamma_with_alpha_kinema_gate/sum", alpha_energy);
            visitor("analysis/gamma_with_alpha_kinema_gate/sum", alpha_timing);
            for (size_t i = 0; i < state_energy.size(); ++i) {
                const auto path = std::string("analysis/gamma_with_alpha_kinema_gate/")
                    + carbon12::kinematic_gates[i].state;
                visitor(path, *state_energy[i]);
                visitor(path, *state_timing[i]);
            }
        }
        for (const auto& [id, spectrum] : spectra) {
            const auto group = directory + "/" + group_names[id / 5];
            visitor(group + "/adc", *spectrum.adc);
            visitor(group + "/energy", *spectrum.energy);
            for (size_t i = 0; i < spectrum.gated_energy.size(); ++i) {
                if (spectrum.gated_energy[i]) {
                    visitor(std::string("analysis/gamma_with_alpha_kinema_gate/")
                        + carbon12::kinematic_gates[i].state + "/" + group_names[id / 5],
                        *spectrum.gated_energy[i]);
                }
            }
            if (spectrum.reference_timing) visitor(group + "/time_resolution", *spectrum.reference_timing);
            if (spectrum.bgo_coin) {
                visitor(group + "/bgo_coin", *spectrum.bgo_coin);
                visitor(group + "/bgo_no_coin", *spectrum.bgo_no_coin);
            }
        }
    }
};

std::set<int> cebr_detector_ids(const DetectorLut& lut)
{
    std::set<int> ids;
    for (const auto& [key, address] : lut) {
        if (address.detector_type == static_cast<int>(DetectorType::CeBr))
            ids.insert(address.detector_seg * 5 + address.detector_ch - 1);
    }
    return ids;
}

ScintillatorAnalysis::ScintillatorAnalysis(std::string directory, std::string suffix,
                                           const std::set<int>& detector_ids,
                                           bool save_bgo_coincidence, const std::string& calibration_path,
                                           const std::set<int>& cebr_ids)
    : state(std::make_unique<State>(std::move(directory), std::move(suffix)))
{
    state->save_bgo_coincidence = save_bgo_coincidence;
    if (!calibration_path.empty()) {
        std::ifstream input(calibration_path);
        if (!input) {
            throw std::runtime_error("Cannot open calibration table: " + calibration_path);
        }
        std::set<int> seen;
        bool quadratic_table = false;
        std::string line;
        while (std::getline(input, line)) {
            line = line.substr(0, line.find('#'));
            std::istringstream row(line);
            row >> std::ws;
            if (row.eof()) continue;
            if (line == "id\tname\tscheme\ta_MeV\tb_MeV_per_ADC\tc_MeV_per_ADC2") {
                quadratic_table = true;
                continue;
            }
            if (line.find("id\tseg\tch\tstatus") == 0) continue;

            int id;
            if (!(row >> id) || id < 0 || id >= 25 || !detector_ids.count(id)
                || !seen.insert(id).second) {
                throw std::runtime_error("Invalid calibration detector: " + line);
            }
            bool usable;
            if (quadratic_table) {
                std::string name;
                int anchor_count;
                const auto expected = std::string(group_names[id / 5]) + std::to_string(id % 5 + 1);
                if (!(row >> name >> anchor_count) || name != expected
                    || (anchor_count != 0 && anchor_count != 4 && anchor_count != 5)) {
                    throw std::runtime_error("Invalid quadratic calibration row: " + line);
                }
                usable = anchor_count != 0;
            } else {
                int segment, channel, status;
                if (!(row >> segment >> channel >> status) || segment != id / 5
                    || channel != id % 5 + 1 || status < 0 || status > 2) {
                    throw std::runtime_error("Invalid linear calibration row: " + line);
                }
                usable = status == 0;
            }
            std::string offset, slope, quadratic = "0", extra;
            if (!(row >> offset >> slope) || (quadratic_table && !(row >> quadratic)) || row >> extra) {
                throw std::runtime_error("Invalid calibration columns: " + line);
            }
            if (!usable) continue;
            EnergyCalibration calibration{};
            std::istringstream values(offset + " " + slope + " " + quadratic);
            if (!(values >> calibration.offset >> calibration.slope >> calibration.quadratic)
                || values >> extra || !std::isfinite(calibration.offset)
                || !std::isfinite(calibration.slope) || calibration.slope <= 0.0
                || !std::isfinite(calibration.quadratic)) {
                throw std::runtime_error("Invalid calibration coefficients: " + line);
            }
            state->calibrations.emplace(id, calibration);
        }
        if (input.bad() || state->calibrations.empty()) {
            throw std::runtime_error("No usable calibration values: " + calibration_path);
        }
    }

    for (int detector : detector_ids) {
        const auto number = std::string(group_names[detector / 5]) + std::to_string(detector % 5 + 1);
        const bool is_cebr = cebr_ids.count(detector) != 0;
        auto detector_type = DetectorType::LaBr;
        if (state->suffix == "bgo") detector_type = DetectorType::BGO;
        if (is_cebr) detector_type = DetectorType::CeBr;
        state->detector_types[detector] = detector_type;
        const std::string prefix = is_cebr ? "cebr" : state->suffix;
        const auto adc_name = prefix + "_adc_" + number;
        const auto energy_name = prefix + "_energy_" + number;
        const auto title = (is_cebr ? std::string("CeBr3") : state->directory) + " " + group_names[detector / 5] + std::to_string(detector % 5 + 1);
        auto& spectrum = state->spectra[detector];
        spectrum.adc = std::make_unique<TH1I>(
            adc_name.c_str(), (title + " ADC;ADC;Counts").c_str(), adc_bins, adc_min, adc_max);
        spectrum.adc->SetDirectory(nullptr);
        spectrum.energy = std::make_unique<TH1I>(
            energy_name.c_str(), (title + " calibrated energy;Energy [MeV];Counts").c_str(),
            energy_bins, energy_min, energy_max);
        spectrum.energy->SetDirectory(nullptr);
        if (state->save_bgo_coincidence) {
            for (size_t i = 0; i < carbon12::kinematic_gates.size(); ++i) {
                const auto& gate = carbon12::kinematic_gates[i];
                const auto name = energy_name + "_alpha_kinema_gate_" + gate.state;
                std::ostringstream label;
                label << title << ", alpha + kinema " << gate.state << " +/- "
                      << gate.half_width_mev << " MeV;Energy [MeV];Hits";
                auto& hist = spectrum.gated_energy[i];
                hist = std::make_unique<TH1I>(name.c_str(), label.str().c_str(),
                                              energy_bins, energy_min, energy_max);
                hist->SetDirectory(nullptr);
            }
            const auto timing_name = prefix + "_dt_ref_" + number;
            spectrum.reference_timing = std::make_unique<TH1I>(
                timing_name.c_str(), (title + " time resolution;Corrected detector - module reference timestamp [ns];Hits").c_str(),
                timing_bins, timing_min_ns, timing_max_ns);
            spectrum.reference_timing->SetDirectory(nullptr);
            const auto coin_name = prefix + "_bgo_coin_adc_" + number;
            spectrum.bgo_coin = std::make_unique<TH1I>(
                coin_name.c_str(), (title + " ADC in coincidence with BGO;ADC;Counts").c_str(),
                adc_bins, adc_min, adc_max);
            spectrum.bgo_coin->SetDirectory(nullptr);
            const auto no_coin_name = prefix + "_bgo_no_coin_adc_" + number;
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
        || (state->suffix == "labr" && !tree.Branch("dt_ns_labr", &state->dt_ns))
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
    state->dt_ns.clear();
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
    state->dt_ns.push_back(std::numeric_limits<double>::quiet_NaN());
    state->adc.push_back(adc);
    double energy = std::numeric_limits<double>::quiet_NaN();
    const auto calibration = state->calibrations.find(detector);
    if (calibration != state->calibrations.end()) {
        energy = calibration->second.energy_mev(adc);
        spectrum->second.energy->Fill(energy);
    }
    state->energy.push_back(energy);
    ++state->size;
    spectrum->second.adc->Fill(adc);
}

void ScintillatorAnalysis::fill_kinema_spectra(const carbon12::GateFlags& gates)
{
    for (size_t i = 0; i < state->energy.size(); ++i) {
        if (!std::isfinite(state->energy[i])) continue;
        auto& spectra = state->spectra.at(state->detector[i]).gated_energy;
        for (size_t gate = 0; gate < gates[0].size(); ++gate) {
            if (gates[0][gate]) spectra[gate]->Fill(state->energy[i]);
        }
    }
}

void ScintillatorAnalysis::fill_reference_timing(const ReferenceAnalysis& reference)
{
    for (size_t i = 0; i < state->detector.size(); ++i) {
        const double delta_ns = state->ts_corr[i] - reference.corrected_timestamp_ns(state->module[i]);
        state->dt_ns[i] = delta_ns;
        if (std::isfinite(delta_ns))
            state->spectra.at(state->detector[i]).reference_timing->Fill(delta_ns);
    }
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

void ScintillatorAnalysis::apply_run_title(const RunTitle& title)
{
    state->visit(title);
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

void ana::ScintillatorAnalysis::fill_alpha_kinema(
    const carbon12::GateFlags& gates, const ReferenceAnalysis& reference)
{
    if (!std::any_of(gates[0].begin(), gates[0].end(), [](bool value) { return value; })) return;
    for (size_t i = 0; i < state->energy.size(); ++i) {
        if (std::isfinite(state->energy[i])) state->alpha_energy.Fill(state->energy[i]);
        const double delta = state->ts_corr[i] - reference.corrected_timestamp_ns(state->module[i]);
        if (std::isfinite(delta)) state->alpha_timing.Fill(delta);
        for (size_t gate = 0; gate < gates[0].size(); ++gate) {
            if (!gates[0][gate]) continue;
            if (std::isfinite(state->energy[i])) state->state_energy[gate]->Fill(state->energy[i]);
            if (std::isfinite(delta)) state->state_timing[gate]->Fill(delta);
        }
    }
}

std::vector<ana::ScintillatorHit> ana::ScintillatorAnalysis::event_hits() const
{
    std::vector<ScintillatorHit> hits;
    hits.reserve(state->detector.size());
    for (size_t i = 0; i < state->detector.size(); ++i) {
        hits.push_back({state->detector_types.at(state->detector[i]),
            state->module[i], state->channel[i], state->detector[i], state->segment[i],
            state->detector_channel[i], state->adc[i], state->energy[i],
            state->ts[i], state->ts_corr[i],
            i < state->bgo_coin.size() && state->bgo_coin[i]});
    }
    return hits;
}
