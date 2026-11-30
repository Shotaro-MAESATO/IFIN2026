#pragma once

#include <RtypesCore.h>

#include <limits>
#include <memory>
#include <vector>

class TDirectory;
class THttpServer;
class TTree;

namespace ana {

class LaBrAnalysis {
public:
    LaBrAnalysis();
    ~LaBrAnalysis();

    void add_branches(TTree& tree);
    void clear_event();
    void analyze(int detector, int module, int channel, double ts, double ts_corr, UShort_t adc);
    int size() const;
    void write(TDirectory& output) const;
    void register_histograms(THttpServer& server) const;
    void reset_histograms();

private:
    struct State;
    std::unique_ptr<State> state;
};

}
