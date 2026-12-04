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
                                      : "Beam pulse rate;Elapsed time [s];Rate [Hz]", 256, 0, 256 * width};
    TH1D integral{"h_integrated_charge", charge > 0 ? "Integrated beam charge;Elapsed time [s];Charge [nC]"
                                                   : "Integrated beam pulses;Elapsed time [s];Pulses", 256, 0, 256 * width};
    std::optional<double> origin_ns;
    int last_bin = 0;
    double total = 0;
    double pulses = 0;
    double elapsed = 0;
    std::vector<double> pulse_times;

public:
    BeamMonitor()
    {
        rate.SetDirectory(nullptr);
        integral.SetDirectory(nullptr);
        rate.SetStats(false);
        integral.SetStats(false);
    }

    void observe(double time_ns, bool pulse)
    {
        if (!std::isfinite(time_ns)) return;
        if (!origin_ns) origin_ns = time_ns;
        const double seconds = (time_ns - *origin_ns) * 1.e-9;
        elapsed = std::max(elapsed, seconds);
        while (seconds >= rate.GetXaxis()->GetXmax()) {
            rate.LabelsInflate();
            integral.LabelsInflate();
        }
        const int bin = rate.FindFixBin(seconds);
        while (last_bin < bin) integral.SetBinContent(++last_bin, total);
        if (!pulse) return;
        ++pulses;
        pulse_times.insert(std::upper_bound(pulse_times.begin(), pulse_times.end(), time_ns), time_ns);
        const double increment = charge > 0 ? charge : 1.0;
        rate.Fill(seconds, increment / (width * (charge > 0 ? beam_config::beam_charge_state : 1.0)));
        total += increment;
        // A late pulse updates all already displayed cumulative bins after it.
        for (int i = bin; i <= last_bin; ++i) integral.AddBinContent(i, increment);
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
        visitor(integral);
    }
};
}
