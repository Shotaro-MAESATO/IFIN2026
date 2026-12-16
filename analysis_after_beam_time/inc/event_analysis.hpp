#pragma once

#include "../beam_monitor.hpp"
#include "../carbon12_analysis.hpp"
#include "histogram_directory.hpp"

#include <THttpServer.h>
#include "event_data.hpp"
#include "event_builder.hpp"
#include "reference_analysis.hpp"
#include "scintillator_analysis.hpp"
#include "silicon_analysis.hpp"

#include <algorithm>

namespace ana {

// Shared event processing for offline, numbered online, and follow inputs.
// Add event-level physics analyses here after the EventData snapshot is assembled.
class EventAnalysis {
public:
    EventAnalysis(SiliconAnalysis& silicon, ScintillatorAnalysis& rosphere,
                  ScintillatorAnalysis& bgo, ReferenceAnalysis& reference, BeamMonitor& beam)
        : silicon(silicon), rosphere(rosphere), bgo(bgo), reference(reference), beam(beam)
    {
    }

    void begin_event()
    {
        silicon.clear_event();
        rosphere.clear_event();
        bgo.clear_event();
        reference.clear_event();
    }

    void analyze_hit(const DetectorAddress& address, const TimedHit& hit, UShort_t adc,
                     const ULong64_t (&hardware_amax)[4], const std::vector<Short_t>& waveform,
                     bool store_unhandled = true)
    {
        switch (static_cast<DetectorType>(address.detector_type)) {
        case DetectorType::Silicon:
            silicon.analyze(address, hit, adc, hardware_amax, waveform);
            break;
        case DetectorType::CeBr:
        case DetectorType::LaBr:
            rosphere.analyze(address.detector_seg, address.detector_ch, hit.module, hit.channel,
                             hit.timestamp_ns, hit.corrected_ns, adc);
            break;
        case DetectorType::BGO:
            bgo.analyze(address.detector_seg, address.detector_ch, hit.module, hit.channel,
                        hit.timestamp_ns, hit.corrected_ns, adc);
            break;
        case DetectorType::ReferenceSignal:
            reference.analyze(hit.module, hit.channel, hit.timestamp_ns, hit.corrected_ns, waveform);
            break;
        default:
            if (store_unhandled) silicon.store_unhandled_hit(hit, adc, hardware_amax, waveform);
            break;
        }
    }

    const EventData& analyze(bool built, int trigger_index, double time_ns, std::size_t entry)
    {
        data = {};
        beam.set_analysis_time(time_ns);
        physics.clear_event();
        if (built) {
            silicon.fill_ohmic_trigger_timing(trigger_index);
            rosphere.fill_reference_timing(reference);
            silicon.reconstruct_event();
            data.silicon_particles = silicon.particles();
            for (auto& particle : data.silicon_particles) physics.analyze_particle(particle, entry);
            silicon.store_particle_analysis(data.silicon_particles);
            physics.normalize(beam.pulse_count_at(time_ns), beam.elapsed_seconds_at(time_ns));
            rosphere.fill_kinema_spectra(physics.gates());
            rosphere.fill_alpha_kinema(physics.gates(), reference);
            rosphere.match_bgo(bgo);
        }

        data.built = built;
        data.trigger_index = trigger_index;
        data.time_ns = time_ns;
        data.elapsed_seconds = beam.elapsed_seconds_at(time_ns);
        data.beam_pulses = beam.pulse_count_at(time_ns);
        data.ref_all1 = reference.finalize_event(built);
        if (built && data.ref_all1) silicon.fill_time_resolution(reference);
        data.silicon_hits = silicon.event_hits();
        data.rosphere_hits = rosphere.event_hits();
        data.bgo_hits = bgo.event_hits();
        data.references = reference.event_hits();
        data.has_alpha = std::any_of(data.silicon_particles.begin(), data.silicon_particles.end(),
            [](const ReconstructedParticle& particle) { return particle.alpha_gate; });
        const auto& gates = physics.gates()[0];
        data.kinema_gates.assign(gates.begin(), gates.end());
        return data;
    }

    template<class Visitor>
    void visit_histograms(Visitor visitor)
    {
        physics.visit_histograms(visitor);
    }

    void apply_run_title(const RunTitle& title)
    {
        physics.apply_run_title(title);
    }

    void register_histograms(THttpServer& server)
    {
        physics.configure_online_excitation_maps();
        visit_histograms([&](const char* path, TH1& histogram) {
            if (!server.Register(path, &histogram)) {
                throw std::runtime_error("Cannot register event analysis histogram");
            }
        });
    }

    void write(TDirectory& output)
    {
        visit_histograms([&](const char* path, TH1& histogram) {
            if (histogram_directory(output, path).WriteTObject(&histogram) <= 0) {
                throw std::runtime_error("Cannot write event analysis histogram");
            }
        });
        physics.write_excitation_canvases(output);
    }

    void reset_histograms()
    {
        visit_histograms([](const char*, TH1& histogram) { histogram.Reset("ICES"); });
    }

private:
    SiliconAnalysis& silicon;
    ScintillatorAnalysis& rosphere;
    ScintillatorAnalysis& bgo;
    ReferenceAnalysis& reference;
    BeamMonitor& beam;
    Carbon12Analysis physics;
    EventData data;
};

} // namespace ana
