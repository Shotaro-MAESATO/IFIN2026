#include "inc/analyzer_startup.hpp"
#include "analysis_config.hpp"

#include <arpa/inet.h>
#include <ifaddrs.h>
#include <net/if.h>

#include <charconv>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace ana {
namespace {

template <typename Integer>
bool read_integer(std::string_view text, Integer& value)
{
    const char* end = text.data() + text.size();
    const auto parsed = std::from_chars(text.data(), end, value);
    return parsed.ec == std::errc{} && parsed.ptr == end;
}

std::string padded_run_number(int run)
{
    std::ostringstream number;
    number << std::setw(4) << std::setfill('0') << run;
    return number.str();
}

std::string run_number_from_filename(const std::filesystem::path& input)
{
    const auto stem = input.stem().string();
    constexpr std::size_t prefix_length = 3;
    if (input.extension() != ".root" || stem.rfind("run", 0) != 0 || stem.size() <= prefix_length
        || stem.find_first_not_of("0123456789", prefix_length) != std::string::npos) {
        throw std::invalid_argument("Expected input filename runN.root to infer the output path");
    }
    return stem.substr(prefix_length);
}

} // namespace

void print_analyzer_usage(const char* executable)
{
    std::cerr << "Usage: " << executable
              << " [-b] [--verbose 0|1] [--wave] [--online PORT [--bind auto|IPv4]] [input.root [output.root [lut/modules.txt]]]" << '\n';
    std::cerr << "       analyzer --wave-run RUN [--max-files N] [-b] [output.root] [--online PORT]\n";
    std::cerr << "       analyzer --raw-run RUN [-b] [output.root]\n";
    std::cerr << "       analyzer --follow [-b] --online PORT [--bind IPv4] [wave-directory]\n";
}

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

std::optional<AnalyzerOptions> parse_analyzer_options(int argc, char* argv[])
{
    AnalyzerOptions options;
    std::vector<std::string> paths;
    for (int i = 1; i < argc; ++i) {
        const std::string_view argument = argv[i];
        if (argument == "--wave-run" || argument == "--raw-run") {
            if (options.mode != InputMode::SingleFile || ++i == argc
                || !read_integer(argv[i], options.run_number)
                || options.run_number < 0 || options.run_number > 9999) {
                return std::nullopt;
            }
            options.mode = argument == "--wave-run" ? InputMode::WaveRun : InputMode::RawRun;
        } else if (argument == "--follow") {
            if (options.mode == InputMode::WaveRun || options.mode == InputMode::RawRun) {
                return std::nullopt;
            }
            options.mode = InputMode::Follow;
        } else if (argument == "--max-files") {
            if (++i == argc || !read_integer(argv[i], options.max_files) || options.max_files == 0) {
                return std::nullopt;
            }
        } else if (argument == "--wave" || argument == "--no-waveforms") {
            options.save_waveforms = argument == "--wave";
        } else if (argument == "-b" && !options.build_events) {
            options.build_events = true;
        } else if (argument == "--verbose") {
            if (++i == argc) return std::nullopt;
            const std::string_view level = argv[i];
            if (level != "0" && level != "1") return std::nullopt;
            options.verbose_level = level == "1" ? 1 : 0;
        } else if (argument == "--online") {
            if (options.online_port != 0 || ++i == argc || !read_integer(argv[i], options.online_port)
                || options.online_port < 1 || options.online_port > 65535) {
                return std::nullopt;
            }
        } else if (argument == "--bind") {
            if (!options.online_address.empty() || ++i == argc) return std::nullopt;
            options.online_address = argv[i];
            in_addr address{};
            if (options.online_address != "auto"
                && (inet_pton(AF_INET, argv[i], &address) != 1 || address.s_addr == INADDR_ANY)) {
                return std::nullopt;
            }
        } else if (!argument.empty() && argument.front() != '-') {
            paths.emplace_back(argument);
        } else {
            return std::nullopt;
        }
    }

    if (!options.online_address.empty() && options.online_port == 0) return std::nullopt;
    if (options.max_files != 0 && options.mode != InputMode::WaveRun) return std::nullopt;

    switch (options.mode) {
    case InputMode::SingleFile:
        if (paths.size() > 3) return std::nullopt;
        if (paths.size() >= 1) options.input_path = paths[0];
        if (paths.size() >= 2) options.output_path = paths[1];
        if (paths.size() == 3) options.lut_path = paths[2];
        break;
    case InputMode::Follow:
        if (paths.size() > 1 || options.online_port == 0 || options.verbose_level != 0) {
            return std::nullopt;
        }
        if (!paths.empty()) options.input_path = paths.front();
        break;
    case InputMode::WaveRun:
    case InputMode::RawRun:
        if (paths.size() > 1) return std::nullopt;
        if (!paths.empty()) options.output_path = paths.front();
        break;
    }
    return options;
}

void resolve_analyzer_paths(AnalyzerOptions& options)
{
    const std::filesystem::path input_directory = analysis_config::input_file_path;
    if (options.mode == InputMode::Follow) {
        if (options.input_path.empty()) options.input_path = input_directory.string();
        return;
    }
    if (options.mode == InputMode::RawRun) {
        options.input_path = (input_directory / ("run" + padded_run_number(options.run_number) + ".root")).string();
    }
    if (options.mode == InputMode::SingleFile && options.input_path.empty()) {
        options.input_path = (input_directory / "run0020.root").string();
    }

    // Numbered online runs publish histograms without creating a default output file.
    if (!options.output_path.empty()) return;
    if (options.mode != InputMode::SingleFile && options.online_port != 0) return;

    const auto number = options.mode == InputMode::SingleFile
        ? run_number_from_filename(options.input_path) : padded_run_number(options.run_number);
    const auto filename = (options.build_events ? "event" : "run") + number + ".root";
    const auto output = std::filesystem::path(analysis_config::output_path) / filename;
    std::filesystem::create_directories(output.parent_path());
    options.output_path = output.string();
}

} // namespace ana
