#pragma once

#include <RtypesCore.h>
#include <string>

namespace ana {

int analyze_wave_run(int run, const std::string& output, bool build_events, int port,
                     const std::string& address, int verbose, bool save_waveforms);

int follow_wave_files(const std::string& directory, bool build_events, int port, const std::string& address);

int analyze_run(const char* input_path, const char* output_path, const char* lut_path,
                bool build_events, Long64_t alignment_entries,
                int online_port, const std::string& online_address, int verbose_level, bool save_waveforms);

}
