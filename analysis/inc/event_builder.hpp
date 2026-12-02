#ifndef ANA_EVENT_BUILDER_HPP
#define ANA_EVENT_BUILDER_HPP

#include "event_trigger_config.hpp"

#include <RtypesCore.h>

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

class TH1;

namespace ana {

struct TimedHit {
    Long64_t entry;
    int module;
    int channel;
    double timestamp_ns;
    double corrected_ns;
    bool is_trigger = false;
    bool use_for_alignment = true;
    bool is_reference = false;
    bool is_bgo = false;
};

using ModuleBuffers = std::map<int, std::vector<TimedHit>>;

class EventBuilder {
public:
    EventBuilder(ModuleBuffers buffers, Long64_t alignment_entries,
                 const EventTriggerConfig& trigger, double reference_shift_ns = 0.0,
                 double bgo_offset_ns = 0.0, int reference_module = 0);
    EventBuilder(ModuleBuffers reference_sample, const EventTriggerConfig& trigger, int reference_module = 0);
    double module_offset(int module) const;
    void record_coincidence(std::size_t event_number, double trigger_time,
                            const std::vector<TimedHit>& hits, int silicon, int labr, int bgo);
    ~EventBuilder();

    const std::vector<TimedHit>& hits() const;
    int trigger_index(std::size_t event_number) const;
    std::size_t event_end(std::size_t event_number) const;
    const std::string& histogram_directory() const;
    void record_event(std::size_t event_number, std::size_t first, std::size_t end, int silicon_size,
                      int labr_size, int bgo_size);
    void visit_histograms(const std::function<void(const char*, TH1&)>& visitor);

private:
    struct State;
    std::unique_ptr<State> state;
};

}

#endif
