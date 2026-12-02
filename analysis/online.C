#include <TSystem.h>

#include <filesystem>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

std::string quote_shell_argument(const std::string& value)
{
    std::string quoted = "'";
    for (char character : value) {
        if (character == '\'') {
            quoted += "'\\''";
        } else {
            quoted += character;
        }
    }
    return quoted + "'";
}

}

// Use the final wave_input argument to analyze completed wave splits.
// .x online.C(79, true, 5955, "", "", 0, true)
void online(int run_number = 20, bool build_events = false, int port = 5955,
            const char* output_path = "", const char* bind_address = "", int verbose_level = 0, bool wave_input = false)
{
    if (run_number < 0 || run_number > 9999 || port < 1 || port > 65535) {
        throw std::invalid_argument("Expected run number 0-9999 and HTTP port 1-65535");
    }
    if (verbose_level != 0 && verbose_level != 1) {
        throw std::invalid_argument("Expected verbose level 0 or 1");
    }
    namespace fs = std::filesystem;
    const auto directory = fs::absolute(__FILE__).parent_path();
    std::ostringstream run;
    run << std::setw(4) << std::setfill('0') << run_number;
    const auto input = "data/run" + run.str() + ".root";
    if (!wave_input && !fs::is_regular_file(directory / input)) {
        throw std::runtime_error("Input ROOT file not found: " + (directory / input).string());
    }
    const auto build_command = "make -C " + quote_shell_argument(directory.string()) + " analyzer";
    if (gSystem->Exec(build_command.c_str()) != 0) {
        throw std::runtime_error("Could not build the online analyzer");
    }
    const auto default_output = std::string("rootfile/") + (build_events ? "event" : "run")
        + run.str() + "_online.root";
    const auto output = *output_path ? fs::path(output_path).string() : default_output;
    const auto bind_option = *bind_address
        ? " --bind " + quote_shell_argument(bind_address) : std::string();
    std::string input_argument = quote_shell_argument(input);
    std::string preparation;
    if (wave_input) {
        fs::create_directories(directory / "rootfile");
        // Keep the merged input until the analyzer and its HTTP server exit.
        preparation = "set -e; wave_stage=$(mktemp -d rootfile/.online-wave.XXXXXX); "
            "trap 'rm -f -- \"$wave_stage/wave.root\"; rmdir -- \"$wave_stage\"' EXIT; "
            "root -l -b -q \"tool/prepare_wave.C(" + std::to_string(run_number)
            + ",\\\"$wave_stage/wave.root\\\")\"; ";
        input_argument = "\"$wave_stage/wave.root\"";
    }
    const auto command = "cd " + quote_shell_argument(directory.string()) + " && "
        + preparation + "./analyzer "
        + (build_events ? "-b " : "") + "--online " + std::to_string(port) + bind_option
        + " --verbose " + std::to_string(verbose_level) + " "
        + input_argument + " " + quote_shell_argument(output);
    if (gSystem->Exec(command.c_str()) != 0) {
        throw std::runtime_error("Online analyzer stopped with an error");
    }
}

// Follow the latest run and its numbered wave files until Ctrl-C.
// .x online.C("follow", false, 5955)  // Singles histograms.
// .x online.C("follow", true, 5955)   // Built-event histograms.
void online(const char* mode, bool build_events = false, int port = 5955,
            const char* wave_directory = "../rawdata/wave", const char* bind_address = "")
{
    if (!mode || std::string(mode) != "follow" || port < 1 || port > 65535) {
        throw std::invalid_argument("Expected online.C(\"follow\", build_events, port)");
    }
    const auto directory = std::filesystem::absolute(__FILE__).parent_path();
    const auto command = "cd " + quote_shell_argument(directory.string())
        + " && make analyzer && exec ./analyzer --follow --online " + std::to_string(port)
        + (build_events ? " -b" : "")
        + (*bind_address ? " --bind " + quote_shell_argument(bind_address) : "")
        + " " + quote_shell_argument(wave_directory);
    if (gSystem->Exec(command.c_str()) != 0) {
        throw std::runtime_error("Follow analyzer stopped with an error");
    }
}
