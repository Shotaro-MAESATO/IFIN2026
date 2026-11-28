#pragma once

#include "detector_id_lookup.hpp"

#include <vector>

namespace ana {

struct EventTriggerSource {
    DetectorAddress detector;
    int module = -1; // Use -1 to match any module with this detector address.

    bool matches(const DetectorAddress& address, int hit_module) const
    {
        return (module == -1 || module == hit_module)
            && detector.detector_id == address.detector_id
            && detector.detector_seg == address.detector_seg
            && detector.detector_ch == address.detector_ch;
    }
};

struct EventTriggerConfig {
    bool enabled;
    double before_ns;
    double after_ns;
    std::vector<EventTriggerSource> sources;

    bool matches(const DetectorAddress& address, int hit_module) const
    {
        if (!enabled) {
            return false;
        }
        for (const auto& source : sources) {
            if (source.matches(address, hit_module)) {
                return true;
            }
        }
        return false;
    }
};

}
