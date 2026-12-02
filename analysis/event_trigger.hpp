#pragma once

#include "inc/event_trigger_config.hpp"

namespace ana {

// Estimate and apply inter-module offsets. False enables temporary unaligned building.
// Reference advance and BGO time corrections still apply independently.
inline constexpr bool apply_module_time_offsets = false;


// Measured BGO minus LaBr time after module alignment, in ns.
// Subtract this offset from BGO timestamps before sorting and building events.
inline constexpr double bgo_minus_labr_offset_ns = -105.0;

// Maximum out-of-order interval buffered by the live event builder (ns).
inline constexpr double follow_reorder_ns = 1.0e9;

inline const EventTriggerConfig event_trigger{
    50.0,  // Window before the trigger, in ns.
    50.0,  // Window after the trigger, in ns.
    {
        // Each row is {{detector_type, detector_seg, detector_ch}, module}.
        // Use -1 to match any segment, channel, or module in the corresponding field.

        // Silicon Ohmic, segment 5, on module 0.
        {{0, 5, -1}, -1},

        // LaBr on any module, segment, or channel.
        // {{1, -1, -1}, -1},
    },
};

}
