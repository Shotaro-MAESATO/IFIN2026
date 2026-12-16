#pragma once

#include "detector_lookup.hpp"
#include "event_data.hpp"

#include <RtypesCore.h>

#include <memory>
#include <set>
#include <vector>

class TDirectory;
class THttpServer;
class TTree;

namespace ana {

class RunTitle;

class ReferenceAnalysis {
public:
    ReferenceAnalysis(const std::set<int>& modules, const DetectorLut& lut);
    ~ReferenceAnalysis();

    void add_branches(TTree& tree, bool save_processed_waveforms = false, bool save_waveforms = true);
    void clear_event();
    void analyze(int board, int channel, double timestamp_ns, double corrected_ns,
                 const std::vector<Short_t>& waveform);
    bool finalize_event(bool build_events);
    double corrected_timestamp_ns(int board) const;
    double corrected_time_ns(int board) const;
    std::vector<ReferenceHit> event_hits() const;
    void print_summary(bool build_events) const;
    void apply_run_title(const RunTitle& title);
    void register_histograms(THttpServer& server) const;
    void write_histograms(TDirectory& output) const;
    void reset_histograms();

private:
    struct State;
    std::unique_ptr<State> state;
};

}
