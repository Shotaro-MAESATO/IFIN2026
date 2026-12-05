#include "analysis_config.hpp"
#include "event_trigger.hpp"
#include "inc/third_party/toml.hpp"

#include <cmath>
#include <fstream>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>

namespace {

void check_keys(const toml::table& table, const std::set<std::string>& allowed, const std::string& prefix)
{
    for (const auto& [key, value] : table) {
        const auto name = std::string(key.str());
        if (!allowed.count(name)) throw std::runtime_error("Unknown configuration key: " + prefix + name);
    }
}

template<class T>
T required(const toml::table& table, const char* key, const std::string& prefix)
{
    auto value = table[key].value<T>();
    if (!value) throw std::runtime_error("Missing or invalid configuration value: " + prefix + key);
    return *value;
}

int integer(const toml::table& table, const char* key)
{
    const auto value = required<int64_t>(table, key, "event_build.sources.");
    if (value < -1 || value > std::numeric_limits<int>::max())
        throw std::runtime_error(std::string("Invalid trigger address: ") + key);
    return static_cast<int>(value);
}

}

void ana::analysis_config::load_file(const std::string& path)
{
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open runtime configuration: " + path);
    const std::string text((std::istreambuf_iterator<char>(input)), std::istreambuf_iterator<char>());
    const auto document = toml::parse(text, path);
    check_keys(document, {"paths", "event_build"}, "");
    const auto* paths = document["paths"].as_table();
    const auto* build = document["event_build"].as_table();
    if (!paths || !build) throw std::runtime_error("Configure [paths] and [event_build] in " + path);
    check_keys(*paths, {"input_file_path", "output_path"}, "paths.");
    check_keys(*build, {"apply_module_time_offsets", "before_ns", "after_ns", "reorder_seconds", "sources"},
               "event_build.");
    const auto input_path = required<std::string>(*paths, "input_file_path", "paths.");
    const auto output_directory = required<std::string>(*paths, "output_path", "paths.");
    if (input_path.empty() || output_directory.empty())
        throw std::runtime_error("Input and output directories must be nonempty");

    EventTriggerConfig trigger;
    trigger.before_ns = required<double>(*build, "before_ns", "event_build.");
    trigger.after_ns = required<double>(*build, "after_ns", "event_build.");
    const auto apply_offsets = required<bool>(*build, "apply_module_time_offsets", "event_build.");
    const auto reorder_seconds = required<double>(*build, "reorder_seconds", "event_build.");
    if (!std::isfinite(reorder_seconds) || reorder_seconds < 0
        || !std::isfinite(reorder_seconds * 1.e9))
        throw std::runtime_error("Invalid event_build.reorder_seconds");
    const auto* sources = (*build)["sources"].as_array();
    if (!sources) throw std::runtime_error("Configure [[event_build.sources]]");
    for (const auto& node : *sources) {
        const auto* source = node.as_table();
        if (!source) throw std::runtime_error("Invalid event_build.sources entry");
        check_keys(*source, {"detector_type", "detector_seg", "detector_ch", "module"}, "event_build.sources.");
        const int type = integer(*source, "detector_type");
        if (type < 0) throw std::runtime_error("Trigger detector_type must be nonnegative");
        trigger.sources.push_back({{type, integer(*source, "detector_seg"), integer(*source, "detector_ch")},
                                   integer(*source, "module")});
    }
    trigger.validate(false);

    // Publish only after every value has been parsed and validated.
    input_file_path = input_path;
    output_path = output_directory;
    event_trigger = std::move(trigger);
    apply_module_time_offsets = apply_offsets;
    follow_reorder_ns = reorder_seconds * 1.e9;
    configuration_text = text;
}
