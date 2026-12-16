#pragma once

#include "../carbon12_analysis.hpp"
#include "detector_lookup.hpp"
#include "event_data.hpp"

#include <RtypesCore.h>

#include <memory>
#include <set>
#include <string>

class TDirectory;
class THttpServer;
class TTree;

namespace ana {

class RunTitle;

class ReferenceAnalysis;

std::set<int> cebr_detector_ids(const DetectorLut& lut);

class ScintillatorAnalysis {
public:
    ScintillatorAnalysis(std::string directory, std::string suffix, const std::set<int>& detector_ids,
                         bool save_bgo_coincidence = false, const std::string& calibration_path = "",
                         const std::set<int>& cebr_ids = {});
    ~ScintillatorAnalysis();

    void add_branches(TTree& tree);
    void clear_event();
    void analyze(int segment, int detector_channel, int module, int channel, double ts, double ts_corr, UShort_t adc);
    void fill_reference_timing(const ReferenceAnalysis& reference);
    void fill_kinema_spectra(const carbon12::GateFlags& gates);
    void fill_alpha_kinema(const carbon12::GateFlags& gates, const ReferenceAnalysis& reference);
    void match_bgo(const ScintillatorAnalysis& bgo);
    int size() const;
    std::vector<ScintillatorHit> event_hits() const;
    void write(TDirectory& output) const;
    void apply_run_title(const RunTitle& title);
    void register_histograms(THttpServer& server) const;
    void reset_histograms();

private:
    struct State;
    std::unique_ptr<State> state;
};

}
