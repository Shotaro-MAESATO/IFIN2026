#include "streaming_config.hpp"
#include "inc/analysis_interrupt.hpp"
#include "event_trigger.hpp"
#include "inc/event_builder.hpp"

#include <TH1D.h>
#include <TH1I.h>
#include <TH2I.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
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

std::map<int, ModuleTiming> synchronize_modules(ModuleBuffers& buffers, Long64_t scan_entries, int reference_module)
{
    if (!apply_module_time_offsets) {
        std::map<int, ModuleTiming> timing;
        for (auto& [module, hits] : buffers) {
            timing.try_emplace(module);
            for (auto& hit : hits) {
                hit.corrected_ns = hit.timestamp_ns;
            }
        }
        std::cerr << "Inter-module timestamp alignment disabled; using zero offsets\n";
        return timing;
    }
    constexpr double search_ns = 8000.0;
    constexpr double peak_half_width_ns = 20.0;
    constexpr int bins = 4000;
    const auto reference_buffer = buffers.find(reference_module);
    if (buffers.empty()) {
        return {};
    }
    if (reference_buffer == buffers.end()) {
        throw std::runtime_error("Reference module " + std::to_string(reference_module) + " has no mapped hits for timestamp alignment");
    }

    std::vector<std::pair<Long64_t, double>> reference;
    for (const auto& hit : reference_buffer->second) {
        if (hit.use_for_alignment) {
            reference.emplace_back(hit.entry, hit.timestamp_ns);
        }
    }
    if (reference.empty()) {
        throw std::runtime_error("No hits on the selected reference channel for module " + std::to_string(reference_module));
    }

    std::map<int, ModuleTiming> timing;
    timing.try_emplace(reference_module);
    for (auto& [module, hits] : buffers) {
        if (module == reference_module) {
            continue;
        }

        const auto suffix = std::to_string(module);
        auto& result = timing[module];
        result.before = std::make_unique<TH1D>(("time_diff_module" + suffix + "_before").c_str(),
            ("Module " + std::to_string(reference_module) + " minus module timestamp before alignment;Time difference [ns];Pairs").c_str(),
            bins, -search_ns - 2.0, search_ns - 2.0);
        result.after = std::make_unique<TH1D>(("time_diff_module" + suffix + "_after").c_str(),
            ("Module " + std::to_string(reference_module) + " minus module timestamp after alignment;Time difference [ns];Pairs").c_str(),
            bins, -search_ns - 2.0, search_ns - 2.0);
        result.before->SetDirectory(nullptr);
        result.after->SetDirectory(nullptr);

        if (std::none_of(hits.begin(), hits.end(), [](const TimedHit& hit) {
                return hit.use_for_alignment;
            })) {
            throw std::runtime_error("No hits on the selected reference channel for module " + suffix);
        }
        const auto max_entries = std::max(reference.back().first, hits.back().entry) + 1;
        auto sample_entries = std::clamp(scan_entries, Long64_t{1}, max_entries);
        while (true) {
            std::vector<double> reference_times;
            for (const auto& [entry, timestamp] : reference) {
                if (entry >= sample_entries) {
                    break;
                }
                reference_times.push_back(timestamp);
            }
            std::sort(reference_times.begin(), reference_times.end());
            result.before->Reset();
            std::vector<double> differences;
            for (const auto& hit : hits) {
            ana::check_interrupt();
                if (hit.entry >= sample_entries) {
                    break;
                }
                if (!hit.use_for_alignment) {
                    continue;
                }
                const double earliest_ns = hit.timestamp_ns - search_ns + 2.0;
                const double latest_ns = hit.timestamp_ns + search_ns - 2.0;
                auto match = std::lower_bound(reference_times.begin(), reference_times.end(), earliest_ns);
                for (; match != reference_times.end() && *match < latest_ns; ++match) {
                    const double difference = *match - hit.timestamp_ns;
                    if (differences.size() >= streaming_config::max_alignment_pairs) {
                        throw std::runtime_error("Timestamp alignment pair limit reached; check reference rate/setup "
                                                 "or max_alignment_pairs in streaming_config.hpp");
                    }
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
            if (peak_pairs >= 10 && result.before->GetBinContent(peak_bin) > 2.0 * outside_peak_max) {
                result.offset_ns = sum / peak_pairs;
                for (double difference : differences) {
                    result.after->Fill(difference - result.offset_ns);
                }
                break;
            }
            if (sample_entries == max_entries) {
                throw std::runtime_error("No clear reference timestamp peak for module " + suffix
                                         + " relative to module " + std::to_string(reference_module) + " after scanning "
                                         + std::to_string(sample_entries) + " input entries");
            }
            sample_entries += std::min(sample_entries, max_entries - sample_entries);
            std::cerr << "Expanding reference alignment sample for module " << module
                      << " to " << sample_entries << " input entries" << std::endl;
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
            ana::check_interrupt();
        return std::tie(left.corrected_ns, left.entry) < std::tie(right.corrected_ns, right.entry);
    });
    return merged;
}

void group_around_triggers(std::vector<TimedHit>& hits, const EventTriggerConfig& trigger,
                          std::vector<std::size_t>& event_ends, std::vector<int>& trigger_indices)
{
    std::vector<TimedHit> packed_hits;
    packed_hits.reserve(hits.size());
    std::size_t first_unused = 0;
    for (std::size_t anchor = 0; anchor < hits.size();) {
            ana::check_interrupt();
        if (!hits[anchor].is_trigger) {
            ++anchor;
            continue;
        }

        const double trigger_time = hits[anchor].corrected_ns;
        while (first_unused < anchor
               && trigger_time - hits[first_unused].corrected_ns > trigger.before_ns) {
            ++first_unused;
        }

        std::size_t end = anchor + 1;
        while (end < hits.size() && hits[end].corrected_ns - trigger_time <= trigger.after_ns) {
            ++end;
        }

        trigger_indices.push_back(static_cast<int>(anchor - first_unused));
        packed_hits.insert(packed_hits.end(), hits.begin() + first_unused, hits.begin() + end);
        event_ends.push_back(packed_hits.size());
        first_unused = end;
        anchor = end;
    }

    if (event_ends.empty()) {
        throw std::runtime_error("No signal matched the configured event trigger");
    }
    hits = std::move(packed_hits);
}

struct CoincidenceHistograms {
    static constexpr int events_per_bin = 1000;

    std::string directory_name;
    TH2I trigger_time_vs_event;
    TH1I silicon_multiplicity;
    TH1I labr_multiplicity;
    TH1I bgo_multiplicity;
    TH1D module_offsets;

    CoincidenceHistograms(double window_ns, std::size_t event_count,
                         int max_multiplicity,
                         const std::map<int, ana::ModuleTiming>& timing, const EventTriggerConfig& trigger)
        : directory_name(make_name(trigger)),
          trigger_time_vs_event(
              "trigger_time_vs_event",
              "Signal timing relative to trigger;Event number;Signal time - trigger time [ns]",
              event_bins(event_count), 0,
              static_cast<double>(event_bins(event_count)) * events_per_bin,
              std::max(1, static_cast<int>(std::ceil(window_ns))), -trigger.before_ns,
              std::nextafter(trigger.after_ns, std::numeric_limits<double>::infinity())),
          silicon_multiplicity("multi", "Silicon strip multiplicity;Silicon signals per event;Events",
                       max_multiplicity + 1, -0.5, max_multiplicity + 0.5),
          labr_multiplicity("labr_multi", "ROSPHERE multiplicity;ROSPHERE signals per event;Events",
                            max_multiplicity + 1, -0.5, max_multiplicity + 0.5),
          bgo_multiplicity("bgo_multi", "BGO multiplicity;BGO signals per event;Events",
                           max_multiplicity + 1, -0.5, max_multiplicity + 0.5),
          module_offsets("module_time_offsets", "Offsets added to raw timestamps;Module;Offset [ns]",
                         timing.empty() ? 1 : timing.rbegin()->first + 1, -0.5,
                         timing.empty() ? 0.5 : timing.rbegin()->first + 0.5)
    {
        trigger_time_vs_event.SetDirectory(nullptr);
        trigger_time_vs_event.SetStats(false);
        trigger_time_vs_event.SetOption("COLZ");
        silicon_multiplicity.SetDirectory(nullptr);
        labr_multiplicity.SetDirectory(nullptr);
        labr_multiplicity.SetName("multi");
        bgo_multiplicity.SetDirectory(nullptr);
        bgo_multiplicity.SetName("multi");
        module_offsets.SetDirectory(nullptr);
        module_offsets.SetStats(false);
        for (const auto& [module, result] : timing) {
            module_offsets.SetBinContent(module + 1, result.offset_ns);
        }
    }

    template <typename Visitor>
    void visit(const std::map<int, ana::ModuleTiming>& timing, Visitor visitor)
    {
        visitor(directory_name.c_str(), module_offsets);
        visitor(directory_name.c_str(), trigger_time_vs_event);
        visitor("silicon/hit", silicon_multiplicity);
        visitor("ROSPHERE", labr_multiplicity);
        visitor("BGO", bgo_multiplicity);
        for (const auto& [module, result] : timing) {
            if (result.before) {
                visitor(directory_name.c_str(), *result.before);
                visitor(directory_name.c_str(), *result.after);
            }
        }
    }

private:
    static int event_bins(std::size_t count)
    {
        return std::max(1, static_cast<int>((count + events_per_bin - 1) / events_per_bin));
    }

    static std::string make_name(const EventTriggerConfig& trigger)
    {
        std::ostringstream name;
        name << "coin_pre" << trigger.before_ns << "ns_post" << trigger.after_ns << "ns";
        return name.str();
    }
};

} // namespace

struct EventBuilder::State {
    std::map<int, ModuleTiming> timing;
    std::vector<TimedHit> hits;
    std::vector<std::size_t> event_ends;
    std::vector<int> trigger_indices;
    std::unique_ptr<CoincidenceHistograms> histograms;
};

void EventTriggerConfig::validate(bool require_source) const
{
    if (require_source && sources.empty()) {
        throw std::invalid_argument("Configure at least one event trigger source in event_trigger.hpp");
    }
    const double width_ns = before_ns + after_ns;
    if (!std::isfinite(before_ns) || !std::isfinite(after_ns)
        || before_ns < 0.0 || after_ns < 0.0
        || !std::isfinite(width_ns) || width_ns <= 0.0) {
        throw std::invalid_argument("Trigger windows must be finite and nonnegative with positive total width");
    }
}

EventBuilder::EventBuilder(ModuleBuffers buffers, Long64_t alignment_entries,
                           const EventTriggerConfig& trigger, double reference_shift_ns, int reference_module)
    : state(std::make_unique<State>())
{
    trigger.validate();
    state->timing = synchronize_modules(buffers, alignment_entries, reference_module);
    for (const auto& [module, result] : state->timing) {
        std::cout << "Module " << module << " timestamp offset: " << result.offset_ns << " ns\n";
    }

    if (!std::isfinite(reference_shift_ns)) {
        throw std::invalid_argument("Reference timestamp shift must be finite");
    }
    for (auto& [module, hits] : buffers) {
        for (auto& hit : hits) {
            if (hit.is_reference) {
                hit.corrected_ns += reference_shift_ns;
            } else {
                hit.corrected_ns -= hit.scintillator_advance_ns;
            }
        }
    }
    std::cerr << "Sorting aligned signals\n";
    state->hits = merge_module_hits(buffers);
    group_around_triggers(state->hits, trigger, state->event_ends, state->trigger_indices);
    const auto& hits = state->hits;
    const double window_ns = trigger.before_ns + trigger.after_ns;

    int max_multiplicity = 1;
    std::size_t first = 0;
    for (const auto end : state->event_ends) {
        const auto count = std::count_if(hits.begin() + first, hits.begin() + end,
            [](const TimedHit& hit) { return !hit.is_reference; });
        max_multiplicity = std::max(max_multiplicity, static_cast<int>(count));
        first = end;
    }
    state->histograms = std::make_unique<CoincidenceHistograms>(
        window_ns, state->event_ends.size(), max_multiplicity, state->timing, trigger);
}

EventBuilder::EventBuilder(ModuleBuffers reference_sample, const EventTriggerConfig& trigger, int reference_module)
    : state(std::make_unique<State>())
{
    trigger.validate();
    state->timing = synchronize_modules(reference_sample, 100000, reference_module);
    state->histograms = std::make_unique<CoincidenceHistograms>(
        trigger.before_ns + trigger.after_ns, 100000, 32, state->timing, trigger);
    state->histograms->trigger_time_vs_event.SetCanExtend(TH1::kXaxis);
    for (auto* hist : {&state->histograms->silicon_multiplicity,
                       &state->histograms->labr_multiplicity, &state->histograms->bgo_multiplicity}) {
        hist->SetCanExtend(TH1::kXaxis);
    }
}

double EventBuilder::module_offset(int module) const
{
    return state->timing.at(module).offset_ns;
}

void EventBuilder::record_coincidence(std::size_t event_number, double trigger_time,
                                      const std::vector<TimedHit>& hits, int silicon, int labr, int bgo)
{
    state->histograms->silicon_multiplicity.Fill(silicon);
    state->histograms->labr_multiplicity.Fill(labr);
    state->histograms->bgo_multiplicity.Fill(bgo);
    for (const auto& hit : hits) {
            ana::check_interrupt();
        state->histograms->trigger_time_vs_event.Fill(event_number, hit.corrected_ns - trigger_time);
    }
}

EventBuilder::~EventBuilder() = default;

const std::vector<TimedHit>& EventBuilder::hits() const
{
    return state->hits;
}

int EventBuilder::trigger_index(std::size_t event_number) const
{
    return state->trigger_indices.at(event_number);
}

std::size_t EventBuilder::event_end(std::size_t event_number) const
{
    return state->event_ends.at(event_number);
}

const std::string& EventBuilder::histogram_directory() const
{
    return state->histograms->directory_name;
}

void EventBuilder::record_event(std::size_t event_number, std::size_t first, std::size_t end,
                                int silicon_size, int labr_size, int bgo_size)
{
    const auto& hits = state->hits;
    state->histograms->silicon_multiplicity.Fill(silicon_size);
    state->histograms->labr_multiplicity.Fill(labr_size);
    state->histograms->bgo_multiplicity.Fill(bgo_size);
    const auto anchor = first + static_cast<std::size_t>(trigger_index(event_number));
    const double trigger_time_ns = hits[anchor].corrected_ns;
    for (std::size_t index = first; index < end; ++index) {
        state->histograms->trigger_time_vs_event.Fill(event_number, hits[index].corrected_ns - trigger_time_ns);
    }
}

void EventBuilder::visit_histograms(const std::function<void(const char*, TH1&)>& visitor)
{
    state->histograms->visit(state->timing, visitor);
}

} // namespace ana
