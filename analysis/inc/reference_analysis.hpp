#pragma once

#include <RtypesCore.h>

#include <memory>
#include <vector>

class TDirectory;
class THttpServer;
class TTree;

namespace ana {

class ReferenceAnalysis {
public:
    static constexpr int board_count = 3;

    ReferenceAnalysis();
    ~ReferenceAnalysis();

    void add_branches(TTree& tree);
    void clear_event();
    void analyze(int board, double timestamp_ns, double corrected_ns,
                 const std::vector<Short_t>& waveform);
    bool finalize_event(bool build_events);
    double corrected_time_ns(int board) const;
    void print_summary(bool build_events) const;
    void register_histograms(THttpServer& server) const;
    void write_histograms(TDirectory& output) const;
    void reset_histograms();

private:
    struct State;
    std::unique_ptr<State> state;
};

}
