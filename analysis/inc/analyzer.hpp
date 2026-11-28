#pragma once

#include <RtypesCore.h>
#include <string>

namespace ana {

int analyze_run(const char* input_path, const char* output_path, const char* lut_path,
                bool build_events, Long64_t alignment_entries, double coincidence_window_ns,
                int online_port, const std::string& online_address);

}
