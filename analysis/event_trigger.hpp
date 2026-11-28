#pragma once

#include "inc/event_trigger_config.hpp"

namespace ana {

inline const EventTriggerConfig event_trigger{
    true,  // Enable trigger-based event building.
    20.0,  // Window before the trigger, in ns.
    30.0,  // Window after the trigger, in ns.
    {
        // Each row is {{detector_id, detector_seg, detector_ch}, module}.
        // Silicon Ohmic, segment 5, on module 0.
        {{0, 5, 0}, 0},
        {{0, 5, 1}, 0},
        {{0, 5, 2}, 0},
        {{0, 5, 3}, 0},
        {{0, 5, 4}, 0},
        {{0, 5, 5}, 0},
        {{0, 5, 6}, 0},
        {{0, 5, 7}, 0},
        {{0, 5, 8}, 0},
        {{0, 5, 9}, 0},
        {{0, 5, 10}, 0},
        {{0, 5, 11}, 0},
        {{0, 5, 12}, 0},
        {{0, 5, 13}, 0},
        {{0, 5, 14}, 0},
        {{0, 5, 15}, 0},
    },
};

}
