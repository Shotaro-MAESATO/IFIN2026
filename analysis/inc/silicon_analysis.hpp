#pragma once

#include "detector_id_lookup.hpp"

#include <RtypesCore.h>

#include <limits>
#include <memory>
#include <string>
#include <vector>

class TDirectory;
class THttpServer;

namespace ana {

struct SiliconEvent {
    int seg = -1;
    int channel = -1;
    double energy = std::numeric_limits<double>::quiet_NaN();
    double timing_cfd = std::numeric_limits<double>::quiet_NaN();
    double adc_fir = std::numeric_limits<double>::quiet_NaN();
    double amax = std::numeric_limits<double>::quiet_NaN();
};

class SiliconAnalysis {
public:
    explicit SiliconAnalysis(const std::string& calibration_path);
    ~SiliconAnalysis();

    SiliconEvent analyze(const DetectorAddress& address, ModuleChannel digitizer_channel,
                         double adc, ULong64_t amax_hard, const std::vector<Short_t>& waveform);
    void write(TDirectory& output) const;
    void register_histograms(THttpServer& server) const;
    void reset_histograms();

private:
    struct State;
    std::unique_ptr<State> state;
};

}
