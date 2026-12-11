// Run from the analysis directory:
// root -l -q 'macro/calibrate_silicon_wave.C+(79)'
// Optional input directory, ADC search range, and output directory:
// root -l -q 'macro/calibrate_silicon_wave.C+(79,"data",250.,4000.,"/tmp/calibration")'
// Input: completed runNNNN_*_IFIN2026_wave.root splits, tree wave, scalar energy ADC.
// Output: calib/silicon/param/runNNNN/calib_param_runNNNN.txt and its _si.txt table.
// Select the module/channel table in analysis_config.hpp::silicon_calibration, then make analyzer.
// For repeated interpreted calls: .L macro/calibrate_silicon_wave.C, then calibrate_silicon_wave(...).
// Existing outputs are never overwritten. Choose another output directory to refit.

#include "../analysis_config.hpp"
#include "../inc/wave_splits.hpp"
#include "../calib/silicon/fit3alpha.cpp"

#include <TChain.h>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

void calibrate_silicon_wave(int run_number, const char* input_directory = "",
                           double search_min_adc = Fit3AlphaSettings::searchMin,
                           double search_max_adc = Fit3AlphaSettings::searchMax,
                           const char* output_directory = "")
{
    namespace fs = std::filesystem;
    if (run_number < 0 || run_number > 9999)
        throw std::invalid_argument("Run number must be between 0 and 9999");
    if (!std::isfinite(search_min_adc) || !std::isfinite(search_max_adc)
        || search_min_adc < 0 || search_max_adc > 65536 || search_min_adc >= search_max_adc)
        throw std::invalid_argument("ADC search range must satisfy 0 <= min < max <= 65536");

    const auto analysis_directory = fs::absolute(__FILE__).parent_path().parent_path();
    const fs::path input_path = *input_directory ? fs::path(input_directory)
        : analysis_directory / ana::analysis_config::input_file_path;
    std::ostringstream run;
    run << "run" << std::setw(4) << std::setfill('0') << run_number;
    const fs::path output_path = *output_directory ? fs::path(output_directory)
        : analysis_directory / "calib/silicon/param" / run.str();

    TChain inputs("wave");
    int file_count = 0;
    for (const auto& [key, path] : ana::find_splits(input_path)) {
        if (key.first != run_number) continue;
        auto file = ana::open_completed(path);
        if (!file) {
            std::cerr << "Skipping incomplete split: " << path << '\n';
            continue;
        }
        if (!file->Get<TTree>("wave"))
            throw std::runtime_error("Missing wave tree: " + path.string());
        if (inputs.Add(path.c_str(), 0) != 1)
            throw std::runtime_error("Cannot add wave input: " + path.string());
        std::cout << "Input: " << path << '\n';
        ++file_count;
    }
    if (file_count == 0) throw std::runtime_error("No completed wave splits for " + run.str());
    const auto parameter_name = "calib_param_" + run.str() + ".txt";
    const auto diagnostics = output_path / ("fit3alpha_" + run.str() + ".root");
    std::cout << "Calibrating hardware ADC from " << file_count << " splits\n";
    // Reuse the established three-alpha peak and linear calibration fits.
    fit3alpha((run.str() + ".root").c_str(), "wave", diagnostics.c_str(),
              search_min_adc, search_max_adc, &inputs, parameter_name.c_str(), output_path.c_str());
}
