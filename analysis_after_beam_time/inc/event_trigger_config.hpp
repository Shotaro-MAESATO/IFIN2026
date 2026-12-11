#pragma once

#include "detector_lookup.hpp"

#include <vector>

namespace ana {

struct EventTriggerSource {
    DetectorAddress detector; // Use -1 for any segment or channel.
    int module = -1; // Use -1 to match any module with this detector address.

    bool matches(const DetectorAddress& address, int hit_module) const
    {
        return (module == -1 || module == hit_module)
            && detector.detector_type == address.detector_type
            && (detector.detector_seg == -1 || detector.detector_seg == address.detector_seg)
            && (detector.detector_ch == -1 || detector.detector_ch == address.detector_ch);
    }
};

struct EventTriggerConfig {
    double before_ns;
    double after_ns;
    std::vector<EventTriggerSource> sources;

    void validate(bool require_source = true) const;

    bool matches(const DetectorAddress& address, int hit_module) const
    {
        for (const auto& source : sources) {
            if (source.matches(address, hit_module)) {
                return true;
            }
        }
        return false;
    }
};

}
