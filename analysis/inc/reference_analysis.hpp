#pragma once

#include <RtypesCore.h>

#include <memory>
#include <vector>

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
    void print_summary() const;

private:
    struct State;
    std::unique_ptr<State> state;
};

}
