#pragma once

#include "inc/event_trigger_config.hpp"
#include "inc/detector_type.hpp"

namespace ana {

// Estimate and apply inter-module offsets. False enables temporary unaligned building.
// Reference advance and BGO time corrections still apply independently.
inline constexpr bool apply_module_time_offsets = true;

// Subtract these advances after module alignment, before coincidence building.
// Positive values move signals earlier; negative values move them later.
inline constexpr double labr_time_advance_ns = 0.0;
inline constexpr double cebr_time_advance_ns = 45.0;
inline constexpr double bgo_time_advance_ns = -105.0;

inline constexpr double scintillator_time_advance_ns(DetectorType type)
{
    if (type == DetectorType::LaBr) return labr_time_advance_ns;
    if (type == DetectorType::CeBr) return cebr_time_advance_ns;
    if (type == DetectorType::BGO) return bgo_time_advance_ns;
    return 0.0;
}

// Maximum out-of-order interval buffered by the live event builder (ns).
inline constexpr double follow_reorder_ns = 30.0e9;

// Edit trigger sources and windows here, then rebuild with make analyzer.
inline const EventTriggerConfig event_trigger{
    75.0,  // Window before the trigger, in ns.
    75.0,  // Window after the trigger, in ns.
    {
        // Each row is {{detector_type, detector_seg, detector_ch}, module}.
        // Use -1 to match any segment, channel, or module in the corresponding field.

        // Silicon Ohmic, segment 5, on module 0.
        {{0, 5, -1}, -1},

        // LaBr on any module, segment, or channel.
        // {{1, -1, -1}, -1},
        // CeBr on any module, segment, or channel.
        // {{5, -1, -1}, -1},
    },
};

}
