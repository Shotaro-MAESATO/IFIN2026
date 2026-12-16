#pragma once

namespace ana::analysis_config {

// Edit these paths and rebuild the analyzer with make analyzer.
// Paths are relative to the analysis directory.
// Directory containing input ROOT files (both wave splits and runNNNN.root).
inline constexpr const char* input_file_path = "../analysis/data";
inline constexpr const char* output_path = "rootfile";
// Keep the calibration and the pattern gates fitted with it together.
inline constexpr const char* silicon_calibration =
    "calib/silicon/param/run0079_corrected_0178/calib_param.txt";
inline constexpr const char* silicon_pattern_gates =
    "calib/silicon/param/run0079_corrected_0178/junction_ohmic_segment_pattern.tsv";
inline constexpr const char* rosphere_calibration = "calib/labr/param/Cs_Co_4438_Ni_pair_candidates/coefficients.tsv";
inline constexpr int scintillator_detector_count = 25;

} // namespace ana::analysis_config
