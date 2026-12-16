#pragma once

#include "online_monitor.hpp"
#include "../event_trigger.hpp"
#include "../reference_signal.hpp"
#include <TFile.h>
#include <TParameter.h>
#include <TNamed.h>
#include "../analysis_config.hpp"
#include "../carbon12_analysis.hpp"
#include "../silicon_reconstruction.hpp"
#include <cstdlib>
#include <filesystem>

namespace ana {

class OnlineOutput {
public:
    explicit OnlineOutput(const char* destination)
        : final_path(std::filesystem::absolute(destination))
    {
        auto pattern = (final_path.parent_path() / ".online.XXXXXX").string();
        const char* directory = mkdtemp(pattern.data());
        if (!directory) {
            throw std::runtime_error("Cannot create a temporary output directory beside "
                                     + final_path.string());
        }
        staging_directory = directory;
        staging_path = staging_directory / final_path.filename();
    }

    ~OnlineOutput()
    {
        std::error_code error;
        std::filesystem::remove(staging_path, error);
        std::filesystem::remove(staging_directory, error);
    }

    const std::filesystem::path& path() const { return staging_path; }

    void publish()
    {
        std::filesystem::rename(staging_path, final_path);
    }

private:
    std::filesystem::path final_path;
    std::filesystem::path staging_directory;
    std::filesystem::path staging_path;
};

inline TDirectory& make_directory(TDirectory& parent, const char* name)
{
    auto* directory = parent.GetDirectory(name);
    if (!directory) {
        directory = parent.mkdir(name);
    }
    if (!directory) {
        throw std::runtime_error(std::string("Cannot create ROOT directory: ") + name);
    }
    return *directory;
}

inline void write_analysis_histograms(TFile& output, BeamMonitor& beam, SiliconAnalysis& silicon_analysis,
                                      ScintillatorAnalysis& labr_analysis, ScintillatorAnalysis& bgo_analysis,
                                      ReferenceAnalysis& reference_analysis, EventBuilder* event_builder, EventAnalysis& event_analysis)
{
    make_directory(output, "analysis");
    const TNamed energy_definition("reconstructed_energy_definition", "Calibrated Junction sum, or Ohmic energy for merged Junction [MeV]");
    const TNamed coordinate_system(silicon_coordinates::frame_key, silicon_coordinates::frame_name);
    const TParameter<double> detector_x("silicon_detector_x_mm", carbon12::detector_x_mm);
    const TParameter<double> detector_y("silicon_detector_y_mm", carbon12::detector_y_mm);
    const TParameter<double> detector_z("silicon_detector_z_mm", carbon12::detector_z_mm);
    if (output.WriteTObject(&detector_x) <= 0 || output.WriteTObject(&detector_y) <= 0
        || output.WriteTObject(&detector_z) <= 0) throw std::runtime_error("Cannot write silicon geometry");
    const TNamed alpha_model("alpha_pid_file", carbon12::alpha_pid_file);
    const TNamed silicon_calibration("silicon_calibration_file", analysis_config::silicon_calibration);
    const TNamed gamma_calibration("rosphere_calibration_file", analysis_config::rosphere_calibration);
    for (const auto* setting : {&energy_definition, &alpha_model, &silicon_calibration, &gamma_calibration, &coordinate_system}) {
        if (output.WriteTObject(setting) <= 0) throw std::runtime_error("Cannot write analysis metadata");
    }
    if (event_builder) {
        const TParameter<double> alpha_limit("alpha_sigma_limit", alpha_pid::sigma_limit);
        if (output.WriteTObject(&alpha_limit) <= 0) throw std::runtime_error("Cannot write alpha gate width");
        const TParameter<int> recovery("recover_isolated_pairs", si_reco::recover_isolated_pairs);
        if (output.WriteTObject(&recovery) <= 0) throw std::runtime_error("Cannot write recovery policy");
    }
    if (event_builder && (si_reco::use_segment_pattern_gate || si_reco::use_fitted_single_pair_gate)) {
        const TNamed model("silicon_energy_gate_model", si_reco::use_segment_pattern_gate
            ? si_reco::segment_pattern_energy_model_file : si_reco::single_pair_energy_model_file);
        const TParameter<double> multiplier("silicon_energy_gate_nsigma", si_reco::energy_sigma_multiplier);
        const TNamed scheme("silicon_energy_gate_scheme", si_reco::use_segment_pattern_gate
            ? "segment_pattern_mean_nsigma" : "channel_energy_mean_nsigma");
        const TParameter<int> sharing("silicon_allow_charge_sharing", si_reco::allow_charge_sharing);
        const TNamed unmodeled("silicon_unfitted_pattern_policy",
            "Reject unfitted candidate groups; a missing whole-sector gate adds no extra cut to valid subgroup assignments");
        if (si_reco::use_segment_pattern_gate && output.WriteTObject(&unmodeled) <= 0)
            throw std::runtime_error("Cannot write unfitted pattern policy");
        if (output.WriteTObject(&scheme) <= 0 || output.WriteTObject(&sharing) <= 0)
            throw std::runtime_error("Cannot write silicon reconstruction scheme");
        const TParameter<double> time_low("silicon_pair_time_low_ns", si_reco::fitted_single_pair_cfd_time_ns.low);
        const TParameter<double> time_high("silicon_pair_time_high_ns", si_reco::fitted_single_pair_cfd_time_ns.high);
        if (output.WriteTObject(&model) <= 0 || output.WriteTObject(&multiplier) <= 0
            || output.WriteTObject(&time_low) <= 0 || output.WriteTObject(&time_high) <= 0)
            throw std::runtime_error("Cannot write silicon reconstruction gates");
    }
    auto& beam_directory = make_directory(output, "beam");
    beam.visit([&](TH1& hist) {
        if (beam_directory.WriteTObject(&hist) <= 0) throw std::runtime_error("Cannot write beam histogram");
    });
    silicon_analysis.write(output);
    event_analysis.write(output);
    labr_analysis.write(output);
    bgo_analysis.write(output);
    reference_analysis.write_histograms(output);
    if (event_builder) {
        event_builder->visit_histograms([&](const char* path, TH1& histogram) {
            auto& directory = make_directory(output, path);
            if (directory.WriteTObject(&histogram) <= 0) {
                throw std::runtime_error("Cannot write coincidence histogram");
            }
        });
        const double window_ns = event_trigger.before_ns + event_trigger.after_ns;
        const TParameter<int> alignment_enabled("apply_module_time_offsets", apply_module_time_offsets);
        if (output.WriteTObject(&alignment_enabled) <= 0) {
            throw std::runtime_error("Cannot write timestamp alignment setting");
        }
        const TParameter<double> window("coincidence_window_ns", window_ns);
        const TParameter<double> before("trigger_before_ns", event_trigger.before_ns);
        const TParameter<double> after("trigger_after_ns", event_trigger.after_ns);
        if (output.WriteTObject(&before) <= 0 || output.WriteTObject(&after) <= 0) {
            throw std::runtime_error("Cannot write trigger windows");
        }
        const TParameter<double> reference_shift("reference_time_shift_ns", -reference_time_advance_ns);
        const TParameter<double> bgo_offset("bgo_minus_labr_offset_ns", bgo_time_advance_ns - labr_time_advance_ns);
        const TParameter<double> labr_advance("labr_time_advance_ns", labr_time_advance_ns);
        const TParameter<double> bgo_advance("bgo_time_advance_ns", bgo_time_advance_ns);
        const TParameter<double> cebr_advance("cebr_time_advance_ns", cebr_time_advance_ns);
        if (output.WriteTObject(&cebr_advance) <= 0 || output.WriteTObject(&labr_advance) <= 0 || output.WriteTObject(&bgo_advance) <= 0
            || output.WriteTObject(&window) <= 0 || output.WriteTObject(&reference_shift) <= 0
            || output.WriteTObject(&bgo_offset) <= 0) {
            throw std::runtime_error("Cannot write coincidence settings");
        }
    }
}

} // namespace ana
