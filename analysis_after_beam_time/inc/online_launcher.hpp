#pragma once

#include "../analysis_config.hpp"

#include <TSystem.h>

#include <csignal>
#include <sys/wait.h>
#include <filesystem>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

namespace ana_online {

// TSystem::Exec returns the shell wait status on Unix.
inline bool interrupted_command(int status)
{
    if (status < 0) return false;
    return (WIFEXITED(status) && WEXITSTATUS(status) == 128 + SIGINT)
        || (WIFSIGNALED(status) && WTERMSIG(status) == SIGINT);
}

inline std::string quote_shell_argument(const std::string& value)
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

inline void run(int run_number = 20, bool build_events = false, int port = 5955,
            const char* output_path = "", const char* bind_address = "", int verbose_level = 0, bool wave_input = false, bool save_waveforms = false)
{
    if (run_number < 0 || run_number > 9999 || port < 1 || port > 65535) {
        throw std::invalid_argument("Expected run number 0-9999 and HTTP port 1-65535");
    }
    if (verbose_level != 0 && verbose_level != 1) {
        throw std::invalid_argument("Expected verbose level 0 or 1");
    }
    namespace fs = std::filesystem;
    const auto directory = fs::absolute(__FILE__).parent_path().parent_path();
    std::ostringstream run;
    run << std::setw(4) << std::setfill('0') << run_number;
    const auto build_command = "make -C " + quote_shell_argument(directory.string()) + " analyzer";
    const int build_status = gSystem->Exec(build_command.c_str());
    if (interrupted_command(build_status)) return;
    if (build_status != 0) {
        throw std::runtime_error("Could not build the online analyzer");
    }
    std::string input;
    std::string default_output;
    if (!wave_input) {
        const auto query = "cd " + quote_shell_argument(directory.string()) + " && ./analyzer ";
        const std::string input_directory = gSystem->GetFromPipe((query + "--print-input-path").c_str()).Data();
        const std::string output_directory = gSystem->GetFromPipe((query + "--print-output-path").c_str()).Data();
        if (input_directory.empty() || output_directory.empty())
            throw std::runtime_error("Cannot query compiled input/output paths from analyzer");
        input = (fs::path(input_directory) / ("run" + run.str() + ".root")).string();
        if (!fs::is_regular_file(directory / input))
            throw std::runtime_error("Input ROOT file not found: " + input);
        default_output = (fs::path(output_directory)
            / (std::string(build_events ? "event" : "run") + run.str() + "_online.root")).string();
        fs::create_directories(directory / output_directory);
    }
    const auto output = *output_path ? fs::path(output_path).string() : default_output;
    const auto bind_option = *bind_address
        ? " --bind " + quote_shell_argument(bind_address) : std::string();
    std::string input_argument = quote_shell_argument(input);
    if (wave_input) {
        input_argument = "--wave-run " + std::to_string(run_number);
    }
    const auto command = "cd " + quote_shell_argument(directory.string()) + " && exec ./analyzer "
        + (build_events ? "-b " : "") + "--online " + std::to_string(port) + bind_option
        + (save_waveforms ? " --wave" : "")
        + " --verbose " + std::to_string(verbose_level) + " "
        + input_argument + (wave_input ? "" : " " + quote_shell_argument(output));
    const int status = gSystem->Exec(command.c_str());
    if (status != 0 && !interrupted_command(status)) {
        throw std::runtime_error("Online analyzer stopped with an error");
    }
}

// Follow the latest run and its numbered wave files until Ctrl-C.
// .x online.C("follow", false, 5955)  // Singles histograms.
// .x online.C("follow", true, 5955)   // Built-event histograms.
inline void follow(const char* mode, bool build_events = false, int port = 5955,
            const char* wave_directory = "", const char* bind_address = "")
{
    if (!mode || std::string(mode) != "follow" || port < 1 || port > 65535) {
        throw std::invalid_argument("Expected online.C(\"follow\", build_events, port)");
    }
    const auto directory = std::filesystem::absolute(__FILE__).parent_path().parent_path();
    const auto command = "cd " + quote_shell_argument(directory.string())
        + " && make analyzer && exec ./analyzer --follow --online " + std::to_string(port)
        + (build_events ? " -b" : "")
        + (*bind_address ? " --bind " + quote_shell_argument(bind_address) : "")
        + (*wave_directory ? " " + quote_shell_argument(wave_directory) : "");
    const int status = gSystem->Exec(command.c_str());
    if (status != 0 && !interrupted_command(status)) {
        throw std::runtime_error("Follow analyzer stopped with an error");
    }
}

} // namespace ana_online
