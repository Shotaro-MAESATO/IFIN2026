#pragma once

#include <optional>
#include <string>

namespace ana {

enum class InputMode { SingleFile, RawRun, WaveRun, Follow };

struct AnalyzerOptions {
    InputMode mode = InputMode::SingleFile;
    int run_number = 0; // Used by RawRun and WaveRun.
    bool build_events = false;
    bool save_waveforms = false;
    int verbose_level = 0;
    int online_port = 0; // Zero disables the HTTP server.
    std::string online_address;
    unsigned max_files = 0; // Zero reads all available splits.
    std::string input_path;
    std::string output_path;
    std::string lut_path = "lut/modules.txt";
};

void print_analyzer_usage(const char* executable);
std::optional<AnalyzerOptions> parse_analyzer_options(int argc, char* argv[]);
void resolve_analyzer_paths(AnalyzerOptions& options);
std::string detect_lan_address();

} // namespace ana
