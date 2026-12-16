#ifndef ANALYZER_DETECTOR_LOOKUP_HPP
#define ANALYZER_DETECTOR_LOOKUP_HPP

#include <cctype>
#include <filesystem>
#include <fstream>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace ana {

struct DetectorAddress {
    int detector_type;
    int detector_seg;
    int detector_ch;
    bool dead = false;
    bool noisy = false;
    bool adjacent_dead = false;
    bool adjacent_noisy = false;
};

using ModuleChannel = std::pair<int, int>;
using DetectorLut = std::map<ModuleChannel, DetectorAddress>;

[[nodiscard]] inline DetectorLut load_module_lut(const std::string& path)
{
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Cannot open LUT: " + path);
    }

    DetectorLut lut;
    std::string line;
    std::size_t line_no = 0;
    while (std::getline(input, line)) {
        ++line_no;
        const auto comment = line.find('#');
        std::string annotation;
        if (comment != std::string::npos) annotation = line.substr(comment + 1);
        if (comment != std::string::npos) {
            line.erase(comment);
        }
        std::istringstream row(line);
        row >> std::ws;
        if (row.eof()) {
            continue;
        }

        int module_no;
        int channel_no;
        DetectorAddress address{};
        std::string extra;
        const auto location = path + ":" + std::to_string(line_no);
        if (!(row >> module_no >> channel_no >> address.detector_type
                  >> address.detector_seg >> address.detector_ch)
            || (row >> extra)) {
            throw std::runtime_error(
                location + ": expected Mod Ch detector_type detector_seg detector_ch");
        }
        // Only noise labels are read from wiring comments.
        for (char& ch : annotation) {
            const auto c = static_cast<unsigned char>(ch);
            ch = std::isalpha(c) ? static_cast<char>(std::tolower(c)) : ' ';
        }
        std::istringstream tags(annotation);
        for (std::string tag; tags >> tag;) {
            if (tag == "noise" || tag == "noisy") address.noisy = true;
        }
        if (!lut.emplace(ModuleChannel{module_no, channel_no}, address).second) {
            throw std::runtime_error(location + ": duplicate module/channel");
        }
    }
    if (input.bad() || !input.eof()) {
        throw std::runtime_error("Cannot read LUT: " + path);
    }
    return lut;
}

using DeadSiliconChannels = std::set<std::pair<int, int>>;

[[nodiscard]] inline DeadSiliconChannels load_dead_channels(const std::filesystem::path& path)
{
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Cannot open silicon dead-channel list: " + path.string());
    }

    DeadSiliconChannels channels;
    std::string line;
    std::size_t line_no = 0;
    while (std::getline(input, line)) {
        ++line_no;
        std::istringstream row(line.substr(0, line.find('#')));
        row >> std::ws;
        if (row.eof()) continue;

        int segment, channel;
        std::string extra;
        const auto location = path.string() + ":" + std::to_string(line_no);
        if (!(row >> segment >> channel) || (row >> extra)
            || segment < 1 || segment > 5 || channel < 0 || channel > 15) {
            throw std::runtime_error(location + ": expected si_seg (1-5) and si_ch (0-15)");
        }
        if (!channels.emplace(segment, channel).second) {
            throw std::runtime_error(location + ": duplicate dead silicon channel");
        }
    }
    if (input.bad()) throw std::runtime_error("Cannot read " + path.string());
    return channels;
}

[[nodiscard]] inline DetectorLut load_all_module_luts(
    const std::filesystem::path& manifest_path, std::set<int>* module_numbers = nullptr, int* reference_module = nullptr)
{
    std::ifstream input(manifest_path);
    if (!input) {
        throw std::runtime_error("Cannot open LUT manifest: " + manifest_path.string());
    }

    if (reference_module) *reference_module = -1;
    DetectorLut lut;
    std::set<int> modules;
    std::string line;
    std::size_t line_no = 0;
    while (std::getline(input, line)) {
        ++line_no;
        const auto comment = line.find('#');
        if (comment != std::string::npos) {
            line.erase(comment);
        }
        std::istringstream row(line);
        row >> std::ws;
        if (row.eof()) {
            continue;
        }

        int module_no;
        std::string filename;
        std::string extra;
        const auto location = manifest_path.string() + ":" + std::to_string(line_no);
        if (!(row >> module_no >> filename) || module_no < 0 || (row >> extra)) {
            throw std::runtime_error(location + ": expected Mod relative_path");
        }
        if (std::filesystem::path(filename).is_absolute()) {
            throw std::runtime_error(location + ": expected a relative path");
        }
        if (!modules.insert(module_no).second) {
            throw std::runtime_error(location + ": duplicate module");
        }

        // Preserve manifest order when selecting the alignment reference.
        if (reference_module && *reference_module < 0) *reference_module = module_no;

        const auto module_path = manifest_path.parent_path() / filename;
        const auto module_lut = load_module_lut(module_path.string());
        for (const auto& [module_channel, address] : module_lut) {
            if (module_channel.first != module_no) {
                throw std::runtime_error(module_path.string() + ": expected Mod "
                                         + std::to_string(module_no));
            }
            lut.emplace(module_channel, address);
        }
    }
    if (input.bad() || !input.eof()) {
        throw std::runtime_error("Cannot read LUT manifest: " + manifest_path.string());
    }
    const auto dead = load_dead_channels(manifest_path.parent_path() / "dead_channels.txt");
    for (auto& [key, hit] : lut) {
        if (hit.detector_type == 0) {
            hit.dead = dead.count({hit.detector_seg, hit.detector_ch}) != 0;
        }
    }

    // Resolve physical neighbors after merging modules: a segment can span boards.
    for (auto& [key, hit] : lut) {
        if (hit.detector_type != 0) continue;
        for (const auto& [other_key, other] : lut) {
            if (other.detector_type != 0 || other.detector_seg != hit.detector_seg) continue;
            const int distance = std::abs(hit.detector_ch - other.detector_ch);
            const bool wraps_ohmic = hit.detector_seg == 5 && distance == 15;
            if (distance == 1 || wraps_ohmic) {
                hit.adjacent_dead |= other.dead;
                hit.adjacent_noisy |= other.noisy;
            }
        }
    }
    if (module_numbers) {
        *module_numbers = std::move(modules);
    }
    return lut;
}

[[nodiscard]] inline std::optional<DetectorAddress> find_detector_address(
    const DetectorLut& lut, int module_no, int channel_no)
{
    const auto entry = lut.find({module_no, channel_no});
    if (entry == lut.end()) {
        return std::nullopt;
    }
    return entry->second;
}

}

#endif
