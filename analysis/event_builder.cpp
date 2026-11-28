#include "inc/event_builder.hpp"

#include <TH1D.h>
#include <TH1I.h>
#include <TH2I.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace ana {
namespace {

struct ModuleTiming {
    double offset_ns = 0.0;
    std::unique_ptr<TH1D> before;
    std::unique_ptr<TH1D> after;
};

std::map<int, ModuleTiming> synchronize_modules(ModuleBuffers& buffers, Long64_t scan_entries)
{
    constexpr int reference_module = 0;
    constexpr double search_ns = 8000.0;
    constexpr double peak_half_width_ns = 20.0;
    constexpr int bins = 4000;
    const auto reference_buffer = buffers.find(reference_module);
    if (buffers.empty()) {
        return {};
    }
    if (reference_buffer == buffers.end()) {
        throw std::runtime_error("Module 0 has no mapped hits for timestamp alignment");
    }

    std::vector<double> reference;
    for (const auto& hit : reference_buffer->second) {
        if (hit.entry < scan_entries) {
            reference.push_back(hit.timestamp_ns);
        }
    }
    std::sort(reference.begin(), reference.end());

    std::map<int, ModuleTiming> timing;
    timing.try_emplace(reference_module);
    for (auto& [module, hits] : buffers) {
        if (module == reference_module) {
            continue;
        }

        const auto suffix = std::to_string(module);
        auto& result = timing[module];
        result.before = std::make_unique<TH1D>(("time_diff_module" + suffix + "_before").c_str(),
            "Module 0 minus module timestamp before alignment;Time difference [ns];Pairs",
            bins, -search_ns - 2.0, search_ns - 2.0);
        result.after = std::make_unique<TH1D>(("time_diff_module" + suffix + "_after").c_str(),
            "Module 0 minus module timestamp after alignment;Time difference [ns];Pairs",
            bins, -search_ns - 2.0, search_ns - 2.0);
        result.before->SetDirectory(nullptr);
        result.after->SetDirectory(nullptr);

        std::vector<double> differences;
        for (const auto& hit : hits) {
            if (hit.entry >= scan_entries) {
                break;
            }
            const double earliest_ns = hit.timestamp_ns - search_ns + 2.0;
            const double latest_ns = hit.timestamp_ns + search_ns - 2.0;
            auto match = std::lower_bound(reference.begin(), reference.end(), earliest_ns);
            for (; match != reference.end() && *match < latest_ns; ++match) {
                const double difference = *match - hit.timestamp_ns;
                differences.push_back(difference);
                result.before->Fill(difference);
            }
        }

        const int peak_bin = result.before->GetMaximumBin();
        const double peak = result.before->GetBinCenter(peak_bin);
        double sum = 0.0;
        int peak_pairs = 0;
        for (double difference : differences) {
            if (std::abs(difference - peak) <= peak_half_width_ns) {
                sum += difference;
                ++peak_pairs;
            }
        }
        double outside_peak_max = 0.0;
        for (int bin = 1; bin <= bins; ++bin) {
            if (std::abs(result.before->GetBinCenter(bin) - peak) > peak_half_width_ns) {
                outside_peak_max = std::max(outside_peak_max, result.before->GetBinContent(bin));
            }
        }
        if (peak_pairs < 10 || result.before->GetBinContent(peak_bin) <= 2.0 * outside_peak_max) {
            throw std::runtime_error("No clear time difference peak for module " + suffix
                                     + " relative to module 0 in the alignment sample ("
                                     + std::to_string(peak_pairs) + " local pairs, "
                                     + std::to_string(differences.size()) + " total pairs, peak "
                                     + std::to_string(peak) + " ns, background maximum "
                                     + std::to_string(outside_peak_max) + ")");
        }
        result.offset_ns = sum / peak_pairs;
        for (double difference : differences) {
            result.after->Fill(difference - result.offset_ns);
        }
        for (auto& hit : hits) {
            hit.corrected_ns = hit.timestamp_ns + result.offset_ns;
        }
    }
    return timing;
}

std::vector<TimedHit> merge_module_hits(const ModuleBuffers& buffers)
{
    std::size_t hit_count = 0;
    for (const auto& [module, hits] : buffers) {
        hit_count += hits.size();
    }
    std::vector<TimedHit> merged;
    merged.reserve(hit_count);
    for (const auto& [module, hits] : buffers) {
        merged.insert(merged.end(), hits.begin(), hits.end());
    }
    std::sort(merged.begin(), merged.end(), [](const TimedHit& left, const TimedHit& right) {
        return std::tie(left.corrected_ns, left.entry) < std::tie(right.corrected_ns, right.entry);
    });
    return merged;
}

struct CoincidenceHistograms {
    static constexpr int events_per_bin = 1000;

    std::string directory_name;
    TH2I event_time_span;
    TH1I multiplicity;
    TH1D module_offsets;

    CoincidenceHistograms(double window_ns, std::size_t event_count, int max_multiplicity,
                         const std::map<int, ana::ModuleTiming>& timing)
        : directory_name(make_name(window_ns)),
          event_time_span("event_time_span",
                          "Corrected time span per built event;Event number;Time span [ns]",
                          event_bins(event_count), 0,
                          static_cast<double>(event_bins(event_count)) * events_per_bin,
                          std::max(1, static_cast<int>(std::ceil(window_ns))), 0, window_ns),
          multiplicity("multi", "Built event multiplicity;Signals per event;Events",
                       max_multiplicity, 0.5, max_multiplicity + 0.5),
          module_offsets("module_time_offsets", "Offsets added to raw timestamps;Module;Offset [ns]",
                         timing.empty() ? 1 : timing.rbegin()->first + 1, -0.5,
                         timing.empty() ? 0.5 : timing.rbegin()->first + 0.5)
    {
        event_time_span.SetDirectory(nullptr);
        event_time_span.SetStats(false);
        event_time_span.SetOption("COLZ");
        multiplicity.SetDirectory(nullptr);
        module_offsets.SetDirectory(nullptr);
        module_offsets.SetStats(false);
        for (const auto& [module, result] : timing) {
            module_offsets.SetBinContent(module + 1, result.offset_ns);
        }
    }

    template <typename Visitor>
    void visit(const std::map<int, ana::ModuleTiming>& timing, Visitor visitor)
    {
        visitor(module_offsets);
        visitor(event_time_span);
        visitor(multiplicity);
        for (const auto& [module, result] : timing) {
            if (result.before) {
                visitor(*result.before);
                visitor(*result.after);
            }
        }
    }

private:
    static int event_bins(std::size_t count)
    {
        return std::max(1, static_cast<int>((count + events_per_bin - 1) / events_per_bin));
    }

    static std::string make_name(double window_ns)
    {
        std::ostringstream name;
        name << "coin_" << window_ns << "ns";
        return name.str();
    }
};

} // namespace

struct EventBuilder::State {
    std::map<int, ModuleTiming> timing;
    std::vector<TimedHit> hits;
    std::vector<std::size_t> event_ends;
    std::unique_ptr<CoincidenceHistograms> histograms;
};

EventBuilder::EventBuilder(ModuleBuffers buffers, Long64_t alignment_entries, double window_ns)
    : state(std::make_unique<State>())
{
    state->timing = synchronize_modules(buffers, alignment_entries);
    for (const auto& [module, result] : state->timing) {
        std::cout << "Module " << module << " timestamp offset: " << result.offset_ns << " ns\n";
    }

    std::cerr << "Sorting aligned signals\n";
    state->hits = merge_module_hits(buffers);
    const auto& hits = state->hits;
    int max_multiplicity = 1;
    for (std::size_t first = 0; first < hits.size();) {
        std::size_t end = first + 1;
        const double start_ns = hits[first].corrected_ns;
        while (end < hits.size() && hits[end].corrected_ns - start_ns < window_ns) {
            ++end;
        }
        state->event_ends.push_back(end);
        max_multiplicity = std::max(max_multiplicity, static_cast<int>(end - first));
        first = end;
    }
    state->histograms = std::make_unique<CoincidenceHistograms>(
        window_ns, state->event_ends.size(), max_multiplicity, state->timing);
}

EventBuilder::~EventBuilder() = default;

const std::vector<TimedHit>& EventBuilder::hits() const
{
    return state->hits;
}

std::size_t EventBuilder::event_end(std::size_t event_number) const
{
    return state->event_ends.at(event_number);
}

const std::string& EventBuilder::histogram_directory() const
{
    return state->histograms->directory_name;
}

void EventBuilder::record_event(std::size_t event_number, std::size_t first, std::size_t end)
{
    const auto& hits = state->hits;
    const double span_ns = hits[end - 1].corrected_ns - hits[first].corrected_ns;
    state->histograms->event_time_span.Fill(event_number, span_ns);
    state->histograms->multiplicity.Fill(end - first);
}

void EventBuilder::visit_histograms(const std::function<void(TH1&)>& visitor)
{
    state->histograms->visit(state->timing, visitor);
}

} // namespace ana
