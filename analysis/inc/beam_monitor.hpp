#pragma once

#include "../beam_monitor.hpp"
#include <TH1D.h>
#include <cmath>
#include <algorithm>
#include <vector>
#include <optional>

namespace ana {
class BeamMonitor {
    static constexpr double charge = beam_config::charge_per_pulse_nc;
    static constexpr double width = beam_config::bin_seconds;
    static_assert(charge >= 0 && width > 0 && beam_config::beam_charge_state > 0);
    TH1D rate{"h_current", charge > 0 ? "Beam current;Elapsed time [s];Beam current [pnA]"
                                      : "Beam pulse rate;Elapsed time [s];Rate [Hz]", beam_config::elapsed_display_bins, 0, beam_config::elapsed_display_bins * width};
    std::optional<double> origin_ns;
    double pulses = 0;
    double elapsed = 0;
    std::vector<double> pulse_times;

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

    void observe(double time_ns, bool pulse)
    {
        if (!std::isfinite(time_ns)) return;
        if (!origin_ns) origin_ns = time_ns;
        const double seconds = (time_ns - *origin_ns) * 1.e-9;
        elapsed = std::max(elapsed, seconds);
        while (seconds >= rate.GetXaxis()->GetXmax()) {
            rate.LabelsInflate();
        }
        const int bin = rate.FindFixBin(seconds);
        const int right = std::max(beam_config::elapsed_display_bins, bin);
        rate.GetXaxis()->SetRange(right - beam_config::elapsed_display_bins + 1, right);
        if (!pulse) return;
        ++pulses;
        pulse_times.insert(std::upper_bound(pulse_times.begin(), pulse_times.end(), time_ns), time_ns);
        const double increment = charge > 0 ? charge : 1.0;
        rate.Fill(seconds, increment / (width * (charge > 0 ? beam_config::beam_charge_state : 1.0)));

    }

    double pulse_count_at(double time_ns) const
    {
        return std::upper_bound(pulse_times.begin(), pulse_times.end(), time_ns) - pulse_times.begin();
    }

    double elapsed_seconds_at(double time_ns) const
    {
        return origin_ns ? std::max(0.0, (time_ns - *origin_ns) * 1.e-9) : 0.0;
    }

    double elapsed_seconds() const { return elapsed; }

    double pulse_count() const { return pulses; }

    template<class Visitor>
    void visit(Visitor visitor)
    {
        visitor(rate);
    }
};
}
