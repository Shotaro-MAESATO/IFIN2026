#pragma once

#include "detector_lookup.hpp"
#include "event_data.hpp"

#include <RtypesCore.h>

#include <memory>
#include <string>
#include <vector>

class TDirectory;
class THttpServer;
class TTree;

namespace ana {

class RunTitle;

class ReferenceAnalysis;
struct TimedHit;

class SiliconAnalysis {
public:
    explicit SiliconAnalysis(const std::string& calibration_path, bool build_events = false);
    ~SiliconAnalysis();

    void add_branches(TTree& tree, bool save_processed_waveforms = false, bool save_waveforms = true);
    void clear_event();
    void analyze(const DetectorAddress& address, const TimedHit& hit, UShort_t adc,
                 const ULong64_t (&amax_hard)[4], const std::vector<Short_t>& waveform);
    void store_unhandled_hit(const TimedHit& hit, UShort_t adc,
                             const ULong64_t (&amax_hard)[4], const std::vector<Short_t>& waveform);
    int size() const;
    int stored_hit_count() const;
    void reconstruct_event();
    void store_particle_analysis(const std::vector<ReconstructedParticle>& particles);
    const std::vector<ReconstructedParticle>& particles() const;
    std::vector<SiliconHitData> event_hits() const;
    void fill_ohmic_trigger_timing(int trigger_index);
    void fill_time_resolution(const ReferenceAnalysis& reference);
    void write(TDirectory& output) const;
    void apply_run_title(const RunTitle& title);
    void register_histograms(THttpServer& server) const;
    void reset_histograms();

private:
    struct State;
    std::unique_ptr<State> state;
};

}
