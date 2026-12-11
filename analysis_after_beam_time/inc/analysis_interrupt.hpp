#pragma once

#include <csignal>
#include <stdexcept>

namespace ana {

inline volatile std::sig_atomic_t analysis_interrupted = 0;

inline void interrupt_analysis(int)
{
    analysis_interrupted = 1;
}

struct AnalysisInterrupted : std::runtime_error {
    AnalysisInterrupted() : std::runtime_error("Analysis interrupted") {}
};

inline void check_interrupt()
{
    if (analysis_interrupted) throw AnalysisInterrupted();
}

}
