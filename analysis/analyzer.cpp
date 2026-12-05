#include "inc/analyzer.hpp"

int ana::analyze_run(const char* input_path, const char* output_path, const char* lut_path,
                    bool build_events, Long64_t alignment_entries, int online_port,
                    const std::string& online_address, int verbose_level, bool save_waveforms)
{
    // Single-file and split-file inputs use the same bounded streaming pipeline.
    return analyze_files({input_path}, output_path, lut_path, build_events, online_port,
                         online_address, verbose_level, save_waveforms, alignment_entries);
}
