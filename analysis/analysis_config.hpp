#pragma once

#include <string>

namespace ana::analysis_config {

// Runtime input/output values are loaded from analysis.toml at startup.
// Paths are relative to the analysis directory.
// Directory containing input ROOT files (both wave splits and runNNNN.root).
inline std::string input_file_path = "data";
inline std::string output_path = "rootfile";
inline std::string configuration_text;
void load_file(const std::string& path = "analysis.toml");
inline constexpr const char* silicon_calibration = "calib/silicon/param/run0079/calib_param.txt";
inline constexpr const char* rosphere_calibration = "calib/labr/param/run0067_run0076/calib_param.txt";
inline constexpr int scintillator_detector_count = 25;

} // namespace ana::analysis_config
