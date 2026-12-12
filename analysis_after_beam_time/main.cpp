#include "analysis_config.hpp"
#include "inc/analysis_interrupt.hpp"
#include "inc/analyzer.hpp"
#include "inc/analyzer_startup.hpp"

#include <csignal>
#include <exception>
#include <iostream>
#include <string_view>

int main(int argc, char* argv[])
{
    std::signal(SIGINT, ana::interrupt_analysis);

    // Shell scripts query the configured paths before starting an analysis.
    if (argc == 2) {
        const std::string_view argument = argv[1];
        if (argument == "--print-input-path") {
            std::cout << ana::analysis_config::input_file_path << '\n';
            return 0;
        }
        if (argument == "--print-output-path") {
            std::cout << ana::analysis_config::output_path << '\n';
            return 0;
        }
    }

    try {
        auto parsed = ana::parse_analyzer_options(argc, argv);
        if (!parsed) {
            ana::print_analyzer_usage(argv[0]);
            return 1;
        }
        auto& options = *parsed;
        if (options.online_port && (options.online_address.empty() || options.online_address == "auto")) {
            options.online_address = ana::detect_lan_address();
        }
        ana::resolve_analyzer_paths(options);

        // Choose the input stream. All modes share the detector analysis in analyze_files or follow.
        switch (options.mode) {
        case ana::InputMode::Follow:
            return ana::follow_wave_files(
                options.input_path, options.build_events, options.online_port, options.online_address);

        case ana::InputMode::WaveRun:
            return ana::analyze_wave_run(
                options.run_number, options.output_path, options.build_events,
                options.online_port, options.online_address, options.verbose_level,
                options.save_waveforms, options.max_files);

        case ana::InputMode::SingleFile:
            std::cerr << "Mode: " << (options.build_events ? "event build" : "singles") << '\n';
            [[fallthrough]];
        case ana::InputMode::RawRun:
            constexpr Long64_t alignment_entries = 100000;
            return ana::analyze_run(
                options.input_path.c_str(), options.output_path.c_str(), options.lut_path.c_str(),
                options.build_events, alignment_entries, options.online_port, options.online_address,
                options.verbose_level, options.save_waveforms);
        }
    } catch (const std::exception& error) {
        if (ana::analysis_interrupted) return 130;
        std::cerr << error.what() << '\n';
        return 1;
    }
}
