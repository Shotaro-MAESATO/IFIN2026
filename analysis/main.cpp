#include "inc/analyzer.hpp"
#include "analysis_config.hpp"
#include "carbon12_analysis.hpp"
#include "inc/analysis_interrupt.hpp"
#include "inc/wave_splits.hpp"

#include <arpa/inet.h>
#include <ifaddrs.h>
#include <net/if.h>

#include <charconv>
#include <exception>
#include <filesystem>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

std::string detect_lan_address()
{
    ifaddrs* interfaces = nullptr;
    if (getifaddrs(&interfaces) != 0) {
        throw std::runtime_error("Cannot list network interfaces");
    }
    const std::unique_ptr<ifaddrs, decltype(&freeifaddrs)> addresses(interfaces, freeifaddrs);
    std::string selected;
    int best_priority = -1;
    for (auto* interface = addresses.get(); interface; interface = interface->ifa_next) {
        if (!interface->ifa_addr || interface->ifa_addr->sa_family != AF_INET
            || !(interface->ifa_flags & IFF_UP) || !(interface->ifa_flags & IFF_RUNNING)
            || (interface->ifa_flags & (IFF_LOOPBACK | IFF_POINTOPOINT))) {
            continue;
        }

        const auto* address = reinterpret_cast<const sockaddr_in*>(interface->ifa_addr);
        const auto ipv4 = ntohl(address->sin_addr.s_addr);
        const bool private_address = (ipv4 >> 24) == 10 || (ipv4 >> 20) == 0xac1
            || (ipv4 >> 16) == 0xc0a8;
        if (!private_address) {
            continue;
        }

        const std::string name = interface->ifa_name;
        const bool physical_interface = name.rfind("en", 0) == 0 || name.rfind("eth", 0) == 0
            || name.rfind("wl", 0) == 0;
        const int priority = physical_interface ? 1 : 0;
        if (priority <= best_priority) {
            continue;
        }

        char buffer[INET_ADDRSTRLEN]{};
        if (inet_ntop(AF_INET, &address->sin_addr, buffer, sizeof(buffer))) {
            selected = buffer;
            best_priority = priority;
        }
    }
    if (selected.empty()) {
        throw std::runtime_error("No active private IPv4 address found; specify --bind IPv4");
    }
    return selected;
}

std::string run_filename(int run, bool built)
{
    std::ostringstream name;
    name << (built ? "event" : "run") << std::setw(4) << std::setfill('0') << run << ".root";
    return name.str();
}

std::string run_output(int run, bool built)
{
    const auto path = std::filesystem::path(ana::analysis_config::output_path) / run_filename(run, built);
    std::filesystem::create_directories(path.parent_path());
    return path.string();
}

} // namespace

int main(int argc, char* argv[])
{
    std::signal(SIGINT, ana::interrupt_analysis);
    try {
        ana::analysis_config::load_file();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    const auto usage = [&] {
        std::cerr << "Usage: " << argv[0]
                  << " [-b] [--verbose 0|1] [--wave] [--online PORT [--bind auto|IPv4]] [input.root [output.root [lut/modules.txt]]]" << '\n';
        std::cerr << "       analyzer --wave-run RUN [--max-files N] [-b] [output.root] [--online PORT]\n";
        std::cerr << "       analyzer --raw-run RUN [-b] [output.root]\n";
        std::cerr << "       analyzer --follow [-b] --online PORT [--bind IPv4] [wave-directory]\n";
        return 1;
    };
    int wave_run = -1;
    int raw_run = -1;
    unsigned max_files = 0;
    bool follow = false;
    bool build_events = false;
    int online_port = 0;
    bool save_waveforms = false;
    int verbose_level = 0;
    std::string online_address;
    std::vector<std::string> paths;
    for (int i = 1; i < argc; ++i) {
        const std::string argument = argv[i];
        // Frontends query validated runtime paths through the analyzer.
        if (argument == "--print-input-path" || argument == "--print-output-path") {
            if (argc != 2) return usage();
            std::cout << (argument == "--print-input-path" ? ana::analysis_config::input_file_path
                                                         : ana::analysis_config::output_path) << '\n';
            return 0;
        } else if (argument == "--max-files" && i + 1 < argc) {
            const std::string number = argv[++i];
            const auto parsed = std::from_chars(number.data(), number.data() + number.size(), max_files);
            if (parsed.ec != std::errc{} || parsed.ptr != number.data() + number.size() || max_files == 0)
                return usage();
        } else if ((argument == "--wave-run" || argument == "--raw-run") && i + 1 < argc) {
            auto& run = argument == "--wave-run" ? wave_run : raw_run;
            if (run >= 0) return usage();
            const std::string number = argv[++i];
            const auto parsed = std::from_chars(number.data(), number.data() + number.size(), run);
            if (parsed.ec != std::errc{} || parsed.ptr != number.data() + number.size()
                || run < 0 || run > 9999) return usage();
        } else if (argument == "--wave") {
            save_waveforms = true;
        } else if (argument == "--no-waveforms") {
            save_waveforms = false;
        } else if (argument == "--follow") {
            follow = true;
        } else if (argument == "-b" && !build_events) {
            build_events = true;
        } else if (argument == "--verbose" && i + 1 < argc) {
            const std::string level = argv[++i];
            if (level != "0" && level != "1") {
                return usage();
            }
            verbose_level = level == "1" ? 1 : 0;
        } else if (argument == "--online" && online_port == 0 && i + 1 < argc) {
            const std::string port = argv[++i];
            const auto parsed = std::from_chars(port.data(), port.data() + port.size(), online_port);
            if (parsed.ec != std::errc{} || parsed.ptr != port.data() + port.size()
                || online_port < 1 || online_port > 65535) {
                return usage();
            }
        } else if (argument == "--bind" && online_address.empty() && i + 1 < argc) {
            online_address = argv[++i];
            in_addr address{};
            if (online_address != "auto"
                && (inet_pton(AF_INET, online_address.c_str(), &address) != 1
                    || address.s_addr == INADDR_ANY)) {
                return usage();
            }
        } else if (!argument.empty() && argument.front() != '-') {
            paths.push_back(argument);
        } else {
            return usage();
        }
    }
    if (paths.size() > 3 || (wave_run >= 0 && raw_run >= 0) || (follow && raw_run >= 0)
        || (max_files && wave_run < 0) || (!online_address.empty() && online_port == 0)) {
        return usage();
    }

    constexpr Long64_t alignment_entries = 100000;
    const auto default_input = (ana::default_wave_directory() / "run0020.root").string();
    const char* input_path = paths.empty() ? default_input.c_str() : paths[0].c_str();
    const char* lut_path = paths.size() == 3 ? paths[2].c_str() : "lut/modules.txt";

    try {
        if (online_port != 0 && (online_address.empty() || online_address == "auto")) {
            online_address = detect_lan_address();
        }
        std::cerr << "Configuration: analysis.toml\n" << ana::analysis_config::configuration_text << '\n';
        if (wave_run >= 0) {
            if (follow || paths.size() > 1) return usage();
            const auto output = paths.empty() ? (online_port ? "" : run_output(wave_run, build_events)) : paths.front();
            return ana::analyze_wave_run(wave_run, output, build_events, online_port,
                                         online_address, verbose_level, save_waveforms, max_files);
        }
        if (raw_run >= 0) {
            if (paths.size() > 1) return usage();
            const auto input = ana::default_wave_directory() / run_filename(raw_run, false);
            const auto output = paths.empty() ? (online_port ? "" : run_output(raw_run, build_events)) : paths.front();
            return ana::analyze_run(input.c_str(), output.c_str(), lut_path, build_events,
                                    alignment_entries, online_port, online_address, verbose_level, save_waveforms);
        }
        if (follow) {
            if (online_port == 0 || paths.size() > 1 || verbose_level != 0) {
                return usage();
            }
            return ana::follow_wave_files(paths.empty() ? ana::default_wave_directory().string() : paths.front(),
                                          build_events, online_port, online_address);
        }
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
            output_path = (std::filesystem::path(ana::analysis_config::output_path)
                / (std::string(build_events ? "event" : "run") + run_number + ".root")).string();
            std::filesystem::create_directories(std::filesystem::path(output_path).parent_path());
        }
        std::cerr << "Mode: " << (build_events ? "event build" : "singles") << '\n';
        // Read mapped signals, optionally align and group them, then analyze and write the ROOT output.
        return ana::analyze_run(input_path, output_path.c_str(), lut_path, build_events,
                                alignment_entries, online_port, online_address, verbose_level, save_waveforms);
    } catch (const std::exception& error) {
        if (ana::analysis_interrupted) return 130;
        std::cerr << error.what() << '\n';
        return 1;
    }
}
