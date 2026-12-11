#pragma once

namespace ana::beam_config {
// ORTEC 439 range in nC per recorded pulse. Zero displays Hz until configured.
// 1.0e-10 C per pulse equals 0.1 nC per pulse.
inline constexpr double charge_per_pulse_nc = 0.1;
inline constexpr double beam_charge_state = 2.0;
inline constexpr double bin_seconds = 1.0;
inline constexpr int elapsed_display_bins = 100;
}

#include <TH1D.h>
#include <TTree.h>
#include <stdexcept>
#include <cmath>
#include <algorithm>
#include <vector>
#include <optional>
#include <limits>

namespace ana {
class BeamMonitor {
    static constexpr double charge = beam_config::charge_per_pulse_nc;
    static constexpr double width = beam_config::bin_seconds;
    static_assert(charge >= 0 && width > 0 && beam_config::beam_charge_state > 0);
    TH1D rate{"h_current", charge > 0 ? "Beam current;Elapsed time [s];Beam current [pnA]"
                                      : "Beam pulse rate;Elapsed time [s];Rate [Hz]", beam_config::elapsed_display_bins, 0, beam_config::elapsed_display_bins * width};
    std::optional<double> origin_ns;
    std::optional<double> analysis_time_ns;
    std::optional<double> reset_time_ns;
    double elapsed = 0;
    std::vector<double> pulse_times;
    double discarded_pulses = 0;
    double reset_pulses = 0;
    double analysis_pulses = 0;
    // Run-cumulative values at the analyzed event time, independent of histogram resets.
    ULong64_t beam_pulse_count = 0;
    Double_t beam_particle_count = 0;

public:
    BeamMonitor()
    {
        rate.SetDirectory(nullptr);
        rate.SetStats(false);
        rate.SetOption("E1 P");
        rate.SetMarkerStyle(20);
        rate.SetMarkerSize(1.0);
        rate.SetMarkerColor(kBlue + 1);
        rate.SetLineColor(kBlue + 1);
        rate.SetMinimum(0);
    }

    void add_branches(TTree& tree)
    {
        if (!tree.Branch("beam_pulse_count", &beam_pulse_count, "beam_pulse_count/l")
            || !tree.Branch("beam_particle_count", &beam_particle_count, "beam_particle_count/D")) {
            throw std::runtime_error("Cannot create beam monitor branches");
        }
    }

    void observe(double time_ns, bool pulse)
    {
        if (!std::isfinite(time_ns)) return;
        if (!origin_ns) origin_ns = time_ns;
        const double seconds = (time_ns - *origin_ns) * 1.e-9;
        elapsed = std::max(elapsed, seconds);
        while (seconds >= rate.GetXaxis()->GetXmax()) {
            rate.LabelsInflate();
        }
        const int bin = rate.FindFixBin(elapsed);
        const int right = std::max(beam_config::elapsed_display_bins, bin);
        rate.GetXaxis()->SetRange(right - beam_config::elapsed_display_bins + 1, right);
        if (!pulse) return;
        pulse_times.insert(std::upper_bound(pulse_times.begin(), pulse_times.end(), time_ns), time_ns);
        if (analysis_time_ns && time_ns <= *analysis_time_ns) ++analysis_pulses;
        if (reset_time_ns && time_ns <= *reset_time_ns) {
            ++reset_pulses;
            return;
        }
        const double increment = charge > 0 ? charge : 1.0;
        rate.Fill(seconds, increment / (width * (charge > 0 ? beam_config::beam_charge_state : 1.0)));

    }

    // Queries cover the active event window; older timestamps are summarized.
    double pulse_count_at(double time_ns) const
    {
        const double count = discarded_pulses
            + (std::upper_bound(pulse_times.begin(), pulse_times.end(), time_ns) - pulse_times.begin());
        return std::max(0.0, count - reset_pulses);
    }

    void release_history_before(double time_ns)
    {
        const auto end = std::lower_bound(pulse_times.begin(), pulse_times.end(), time_ns);
        const auto count = end - pulse_times.begin();
        if (count < 4096) return;
        discarded_pulses += count;
        pulse_times.erase(pulse_times.begin(), end);
    }

    void set_analysis_time(double time_ns)
    {
        if (std::isfinite(time_ns)) {
            time_ns = std::max(time_ns, analysis_time_ns.value_or(time_ns));
            analysis_time_ns = time_ns;
            analysis_pulses = discarded_pulses
                + (std::upper_bound(pulse_times.begin(), pulse_times.end(), time_ns) - pulse_times.begin());
            beam_pulse_count = static_cast<ULong64_t>(analysis_pulses);
            constexpr double elementary_charge_c = 1.602176634e-19;
            beam_particle_count = beam_pulse_count * charge * 1.e-9
                / (beam_config::beam_charge_state * elementary_charge_c);
        }
    }

    void reset_histograms()
    {
        reset_time_ns = analysis_time_ns;
        reset_pulses = analysis_pulses;
        rate.Reset("ICES");
        // Preserve the run time origin and already-read pulses after the reset boundary.
        // Buffered events still require their historical beam denominator.
        if (!origin_ns) return;
        const double increment = charge > 0 ? charge : 1.0;
        const double scale = width * (charge > 0 ? beam_config::beam_charge_state : 1.0);
        const auto start = reset_time_ns
            ? std::upper_bound(pulse_times.begin(), pulse_times.end(), *reset_time_ns) : pulse_times.begin();
        for (auto pulse = start; pulse != pulse_times.end(); ++pulse) {
            rate.Fill((*pulse - *origin_ns) * 1.e-9, increment / scale);
        }
    }

    double elapsed_seconds_at(double time_ns) const
    {
        return origin_ns ? std::max(0.0, (time_ns - *origin_ns) * 1.e-9) : 0.0;
    }

    double elapsed_seconds() const { return elapsed; }

    double pulse_count() const { return pulse_count_at(std::numeric_limits<double>::infinity()); }

    template<class Visitor>
    void visit(Visitor visitor)
    {
        visitor(rate);
    }
};
}
