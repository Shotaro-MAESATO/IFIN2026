#include "inc/analyzer.hpp"

#include <charconv>
#include <exception>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc, char* argv[])
{
    const auto usage = [&] {
        std::cerr << "Usage: " << argv[0]
                  << " [-b] [--online PORT] [input.root [output.root [lut/modules.txt]]]" << '\n';
        return 1;
    };
    bool build_events = false;
    int online_port = 0;
    std::vector<std::string> paths;
    for (int i = 1; i < argc; ++i) {
        const std::string argument = argv[i];
        if (argument == "-b" && !build_events) {
            build_events = true;
        } else if (argument == "--online" && online_port == 0 && i + 1 < argc) {
            const std::string port = argv[++i];
            const auto parsed = std::from_chars(port.data(), port.data() + port.size(), online_port);
            if (parsed.ec != std::errc{} || parsed.ptr != port.data() + port.size()
                || online_port < 1 || online_port > 65535) {
                return usage();
            }
        } else if (!argument.empty() && argument.front() != '-') {
            paths.push_back(argument);
        } else {
            return usage();
        }
    }
    if (paths.size() > 3) {
        return usage();
    }

    constexpr Long64_t alignment_entries = 100000;
    constexpr double coincidence_window_ns = 50.0;
    const char* input_path = paths.empty() ? "rawdata/run0020.root" : paths[0].c_str();
    const char* lut_path = paths.size() == 3 ? paths[2].c_str() : "lut/modules.txt";

    try {
        std::string output_path;
        if (paths.size() >= 2) {
            output_path = paths[1];
        } else {
            const std::filesystem::path input_file(input_path);
            const auto stem = input_file.stem().string();
            constexpr std::size_t prefix_length = 3;
            if (input_file.extension() != ".root" || stem.rfind("run", 0) != 0
                || stem.size() <= prefix_length) {
                throw std::invalid_argument("Expected input filename runN.root to infer the output path");
            }
            const auto run_number = stem.substr(prefix_length);
            if (run_number.find_first_not_of("0123456789") != std::string::npos) {
                throw std::invalid_argument("Expected input filename runN.root to infer the output path");
            }
            output_path = std::string(build_events ? "rootfile/event" : "rootfile/run")
                + run_number + ".root";
        }
        std::cerr << "Mode: " << (build_events ? "event build" : "singles") << '\n';
        // Read mapped signals, optionally align and group them, then analyze and write the ROOT output.
        return ana::analyze_run(input_path, output_path.c_str(), lut_path, build_events,
                                alignment_entries, coincidence_window_ns, online_port);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
