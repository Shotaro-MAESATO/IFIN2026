#include "inc/analysis_output.hpp"
#include "inc/wave_splits.hpp"
#include "inc/run_title.hpp"
#include <regex>
#include "inc/analyzer.hpp"
#include "inc/event_analysis.hpp"
#include "analysis_config.hpp"
#include "streaming_config.hpp"
#include "inc/waveform_spool.hpp"
#include "inc/detector_type.hpp"
#include "inc/online_monitor.hpp"
#include "inc/input_waveform.hpp"
#include "event_trigger.hpp"
#include "reference_signal.hpp"

#include <TEnv.h>
#include <TFile.h>
#include <TLeaf.h>
#include <TTree.h>

#include <cmath>
#include <deque>
#include <filesystem>
#include <limits>
#include <algorithm>
#include <optional>
#include <tuple>
#include <functional>

namespace ana {
namespace {

namespace fs = std::filesystem;

// Unwind the active input and all run-local state before starting the newer run.
struct NewFollowRun {
    int number;
};

TLeaf* find_scalar_leaf(TTree& tree, const char* name)
{
    auto* leaf = tree.GetLeaf(name);
    return leaf && !leaf->GetLeafCount() && leaf->GetLenStatic() == 1 ? leaf : nullptr;
}

struct Signal {
    TimedHit time;
    DetectorAddress address;
    UShort_t adc;
    ULong64_t info[4];
    std::vector<short> waveform;
    BufferedWaveform buffered_waveform;
};

struct Later {
    bool operator()(const Signal& a, const Signal& b) const
    {
        return std::tie(a.time.corrected_ns, a.time.entry)
             > std::tie(b.time.corrected_ns, b.time.entry);
    }
};

class StreamingRun {
public:
    StreamingRun(const DetectorLut& lut, const std::set<int>& modules, bool build, int port,
              const std::string& address, int reference_module)
        : lut(lut), build(build), reference_module(reference_module), silicon(analysis_config::silicon_calibration, build),
          reference(modules, lut), labr("ROSPHERE", "labr", detector_ids(), build,
              analysis_config::rosphere_calibration, cebr_detector_ids(lut)),
          bgo("BGO", "bgo", detector_ids())
    {
        if (port > 0) {
            monitor = std::make_unique<OnlineMonitor>(port, address, build, silicon, reference, labr,
                                                     bgo, event_analysis);
            monitor->register_beam(beam);
        }
        if (build) {
            event_trigger.validate();
            for (const auto& [key, detector] : lut) {
                if (detector.detector_type == static_cast<int>(DetectorType::ReferenceSignal)) {
                    // The ordered LUT visits each board's highest reference channel last.
                    ref_channels[key.first] = key.second;
                }
            }
            if (!apply_module_time_offsets) {
                ModuleBuffers unaligned_modules;
                for (int module : modules) {
                    unaligned_modules.try_emplace(module);
                }
                builder = std::make_unique<EventBuilder>(unaligned_modules, event_trigger, reference_module);
                if (monitor) {
                    monitor->register_event_build_histograms(*builder);
                    monitor->show_coincidence_panels();
                }
            } else if (!ref_channels.count(reference_module)) {
                throw std::runtime_error("Timestamp alignment requires a reference signal for manifest-first module " + std::to_string(reference_module));
            }
        }
    }

    // A follow run owns fresh histograms. Its number may arrive after startup.
    void set_run_number(int run)
    {
        run_title = RunTitle(run);
        beam.visit(run_title);
        silicon.apply_run_title(run_title);
        labr.apply_run_title(run_title);
        bgo.apply_run_title(run_title);
        reference.apply_run_title(run_title);
        event_analysis.apply_run_title(run_title);
        if (builder) builder->visit_histograms(run_title);
    }

    void wait(const std::string& message)
    {
        for (int tick = 0; tick < 10 && !analysis_interrupted; ++tick) {
            if (monitor) monitor->update(message.c_str(), 0, 0);
            gSystem->Sleep(100);
        }
    }

    bool needs_alignment() const { return build && !builder; }

    void set_alignment_entries(Long64_t entries) { next_attempt = std::max(Long64_t{1}, entries); }

    void set_run_check(std::function<void()> check) { check_run = std::move(check); }

    void read(TFile& file, bool alignment)
    {
        auto* tree = file.Get<TTree>("tree");
        if (!tree) tree = file.Get<TTree>("event");
        if (!tree) tree = file.Get<TTree>("wave");
        if (!tree) throw std::runtime_error("Missing tree/event/wave in " + std::string(file.GetName()));
        struct ResetBranches {
            TTree* tree;
            ~ResetBranches() { tree->ResetBranchAddresses(); }
        } reset_branches{tree};
        tree->SetBranchStatus("*", false);
        int module{}, channel{};
        UShort_t adc{};
        Double_t ts{};
        ULong64_t info[4]{};
        auto bind = [&](const char* name, auto* value, int length) {
            auto* leaf = tree->GetLeaf(name);
            if (!leaf || leaf->GetLeafCount() || leaf->GetLenStatic() != length) {
                throw std::runtime_error("Invalid wave leaf " + std::string(name));
            }
            tree->SetBranchStatus(name, true);
            if (tree->SetBranchAddress(name, value) < 0) {
                throw std::runtime_error("Invalid wave type for " + std::string(name));
            }
        };
        auto scalar = [&](const char* name) {
            auto* leaf = find_scalar_leaf(*tree, name);
            if (!leaf) throw std::runtime_error("Invalid scalar input leaf: " + std::string(name));
            tree->SetBranchStatus(leaf->GetBranch()->GetName(), true);
            return leaf;
        };
        const bool standard_address = find_scalar_leaf(*tree, "module") && find_scalar_leaf(*tree, "channel");
        auto* module_leaf = scalar(standard_address ? "module" : "Mod");
        auto* channel_leaf = scalar(standard_address ? "channel" : "Ch");
        auto* timestamp_leaf = scalar("timestamp_ns");
        TLeaf* energy_leaf = nullptr;
        std::optional<InputWaveform> waveform;
        if (!alignment) {
            waveform.emplace(*tree);
            energy_leaf = scalar("energy");
            bind("user_info", info, 4);
        }
        const auto count = tree->GetEntries();
        const auto phase = std::string(alignment ? "Aligning " : "Analyzing ") + file.GetName();
        std::cerr << phase << " (" << count << " entries)\n";
        int last_percent = -10;
        for (Long64_t row = 0; row < count && !analysis_interrupted; ++row) {
            if (row % 2048 == 0) {
                if (check_run) check_run();
                if (monitor) monitor->update(phase.c_str(), row, count);
                const int percent = count > 0 ? static_cast<int>(100 * row / count) : 100;
                if (percent >= last_percent + 10) {
                    std::cerr << "Reading split: " << row << "/" << count << " (" << percent << "%)\n";
                    last_percent = percent;
                }
            }
            if (tree->GetEntry(row) <= 0) {
                throw std::runtime_error("Invalid wave entry " + std::to_string(row) + " in " + file.GetName());
            }
            module = static_cast<int>(module_leaf->GetValue());
            channel = static_cast<int>(channel_leaf->GetValue());
            ts = timestamp_leaf->GetValue();
            if (!std::isfinite(ts)) throw std::runtime_error("Nonfinite input timestamp");
            if (energy_leaf) adc = static_cast<UShort_t>(energy_leaf->GetValue());
            const auto mapped = lut.find({module, channel});
            const bool current = mapped != lut.end()
                && mapped->second.detector_type == static_cast<int>(DetectorType::Current);
            // Alignment reads references only; startup inputs are replayed once for physics.
            if (!alignment) beam.observe(ts, current);
            if (alignment) {
                auto selected = ref_channels.find(module);
                if (selected != ref_channels.end() && selected->second == channel) {
                    auto& hits = sample[module];
                    if (hits.size() >= streaming_config::alignment_samples_per_module) {
                        hits.erase(hits.begin(), hits.begin() + hits.size() / 4);
                    }
                    hits.push_back({alignment_rows, module, channel, ts, ts});
                }
                ++alignment_rows;
                if (alignment_rows >= next_attempt || row + 1 == count) {
                    if (try_alignment()) break;
                    next_attempt = std::max(next_attempt, alignment_rows * 2);
                }
                continue;
            }

            if (current) {
                if (build) {
                    newest = std::max(newest, ts + builder->module_offset(module));
                    drain_queue();
                } else {
                    beam.set_analysis_time(ts);
                    beam.release_history_before(ts - 100.e9);
                }
                continue;
            }
            if (mapped == lut.end() || mapped->second.detector_type < 0) continue;
            if (mapped->second.dead) continue;
            const auto& detector = mapped->second;
            const auto type = static_cast<DetectorType>(detector.detector_type);
            const bool trigger = build && event_trigger.matches(detector, module);
            if ((detector.detector_seg < 0 || detector.detector_ch < 0) && !trigger) continue;
            double corrected = ts;
            if (build) {
                corrected += builder->module_offset(module);
                corrected -= scintillator_time_advance_ns(type);
                if (type == DetectorType::ReferenceSignal) corrected -= reference_time_advance_ns;
            }
            Signal signal{{signal_count++, module, channel, ts, corrected, trigger}, detector, adc, {info[0], info[1], info[2], info[3]}, {}};
            const bool scalar_detector = type == DetectorType::LaBr || type == DetectorType::CeBr
                || type == DetectorType::BGO;
            if (!scalar_detector) signal.waveform = waveform->read(row);
            if (build) {
                enqueue(std::move(signal));
            } else {
                event_analysis.begin_event();
                analyze(signal);
                event_analysis.analyze(false, -1, signal.time.timestamp_ns, 0);
                beam.release_history_before(signal.time.timestamp_ns - 100.e9);
                fill_output();
            }
        }
    }

    void attach_output(TTree& tree, bool verbose, bool save_waveforms)
    {
        tree.SetAutoFlush(streaming_config::output_flush_entries);
        tree.SetMaxVirtualSize(streaming_config::output_virtual_bytes);
        output_tree = &tree;
        if (build && !tree.Branch("trigger_index", &trigger_index, "trigger_index/I"))
            throw std::runtime_error("Cannot create trigger index branch");
        beam.add_branches(tree);
        silicon.add_branches(tree, verbose, save_waveforms);
        labr.add_branches(tree);
        bgo.add_branches(tree);
        reference.add_branches(tree, verbose, save_waveforms);
    }

    void write_histograms(TFile& file)
    {
        write_analysis_histograms(file, beam, silicon, labr, bgo, reference, builder.get(), event_analysis);
    }

    void display_results() { if (monitor) monitor->wait_for_interrupt(signal_count); }

    void finish()
    {
        if (!builder) {
            spool.finish();
            return;
        }
        while (!queue.empty()) {
            check_interrupt();
            pop_next();
        }
        if (anchored) emit_event();
        spool.finish();
    }

private:
    static std::set<int> detector_ids()
    {
        std::set<int> ids;
        for (int id = 0; id < analysis_config::scintillator_detector_count; ++id) ids.insert(id);
        return ids;
    }

    bool try_alignment()
    {
        for (const auto& [module, channel] : ref_channels) {
            if (sample[module].empty()) {
                std::cerr << "Waiting for module " << module << " ref ch " << channel
                          << " after " << alignment_rows << " entries\n";
                return false;
            }
        }
        try {
            builder = std::make_unique<EventBuilder>(sample, event_trigger, reference_module);
        } catch (const std::runtime_error& error) {
            std::cerr << "Waiting for more reference signals: " << error.what() << '\n';
            return false;
        }
        sample.clear();
        builder->visit_histograms(run_title);
        if (monitor) {
            monitor->register_event_build_histograms(*builder);
            monitor->show_coincidence_panels();
        }
        return true;
    }

    void fill_output()
    {
        if (!output_tree) return;
        if (output_tree->Fill() < 0) throw std::runtime_error("Cannot write output event");
        if (output_tree->GetTotBytes() - last_flush_bytes >= streaming_config::output_flush_bytes) {
            if (output_tree->FlushBaskets() < 0) throw std::runtime_error("Cannot flush output baskets");
            last_flush_bytes = output_tree->GetTotBytes();
        }
    }

    void analyze(const Signal& signal)
    {
        if (signal.waveform.size() * sizeof(Short_t)
            + signal.buffered_waveform.count * sizeof(Short_t) > streaming_config::max_event_waveform_bytes) {
            throw std::runtime_error("Waveform exceeds streaming_config.hpp memory limit");
        }
        const auto buffered = signal.buffered_waveform.read();
        const auto& waveform = signal.buffered_waveform.block ? buffered : signal.waveform;
        event_analysis.analyze_hit(signal.address, signal.time, signal.adc, signal.info,
                                   waveform, output_tree != nullptr);
    }

    void enqueue(Signal signal)
    {
        if (signal.time.corrected_ns < last_emitted
            || signal.time.corrected_ns < newest - follow_reorder_ns) {
            throw std::runtime_error("Wave timestamp arrived outside follow_reorder_ns at entry "
                                     + std::to_string(signal.time.entry));
        }
        signal.buffered_waveform = spool.store(signal.waveform);
        std::vector<short>().swap(signal.waveform);
        newest = std::max(newest, signal.time.corrected_ns);
        queue.push_back(std::move(signal));
        std::push_heap(queue.begin(), queue.end(), Later{});
        drain_queue();
        if (queue.size() + pending.size() > streaming_config::max_buffered_signals) {
            throw std::runtime_error("Streaming signal buffer limit reached; adjust follow_reorder_ns or "
                                     "max_buffered_signals in streaming_config.hpp with sufficient RAM");
        }
    }

    void drain_queue()
    {
        while (!queue.empty() && newest - queue.front().time.corrected_ns > follow_reorder_ns) {
            check_interrupt();
            pop_next();
        }
        const double watermark = newest - follow_reorder_ns;
        if (anchored && watermark - anchor > event_trigger.after_ns) emit_event();
        while (!anchored && !pending.empty()
               && watermark - pending.front().time.corrected_ns > event_trigger.before_ns) {
            pending.pop_front();
        }
        if (queue.empty() && pending.empty()) beam.set_analysis_time(watermark);
        const double history_ns = std::max(2.0 * follow_reorder_ns + 1.e9, 100.e9);
        beam.release_history_before(newest - history_ns);
    }

    void pop_next()
    {
        if (check_run) check_run();
        if (monitor && consumed_count++ % 2048 == 0) {
            monitor->update("Analyzing buffered events", consumed_count, signal_count);
        }
        std::pop_heap(queue.begin(), queue.end(), Later{});
        Signal signal = std::move(queue.back());
        queue.pop_back();
        last_emitted = signal.time.corrected_ns;
        if (anchored && last_emitted - anchor > event_trigger.after_ns) emit_event();
        if (!anchored) {
            while (!pending.empty() && last_emitted - pending.front().time.corrected_ns > event_trigger.before_ns) {
                pending.pop_front();
            }
            if (signal.time.is_trigger) {
                anchor_entry = signal.time.entry;
                anchor = last_emitted;
                anchored = true;
            }
        }
        pending.push_back(std::move(signal));
    }

    void emit_event()
    {
        std::size_t waveform_bytes = 0;
        for (const auto& signal : pending) {
            waveform_bytes += signal.buffered_waveform.count * sizeof(Short_t)
                + signal.waveform.size() * sizeof(Short_t);
        }
        if (pending.size() > streaming_config::max_event_signals
            || waveform_bytes > streaming_config::max_event_waveform_bytes) {
            throw std::runtime_error("Built event exceeds streaming_config.hpp memory limits; "
                                     "check trigger/window settings or increase limits with sufficient RAM");
        }
        event_analysis.begin_event();
        times.clear();
        trigger_index = -1;
        for (const auto& signal : pending) {
            if (signal.time.entry == anchor_entry &&
                signal.address.detector_type == static_cast<int>(DetectorType::Silicon))
                trigger_index = silicon.stored_hit_count();
            analyze(signal);
            times.push_back(signal.time);
        }
        event_analysis.analyze(true, trigger_index, times.front().timestamp_ns, event_count);
        fill_output();
        builder->record_coincidence(event_count++, anchor, times, silicon.size(), labr.size(), bgo.size());
        pending.clear();
        anchored = false;
    }

    std::function<void()> check_run;
    TTree* output_tree = nullptr;
    Long64_t last_flush_bytes = 0;
    Long64_t consumed_count = 0;
    int trigger_index = -1;
    const DetectorLut& lut;
    bool build;
    int reference_module;
    RunTitle run_title;
    SiliconAnalysis silicon;
    ReferenceAnalysis reference;
    ScintillatorAnalysis labr, bgo;
    std::unique_ptr<EventBuilder> builder;
    BeamMonitor beam;
    EventAnalysis event_analysis{silicon, labr, bgo, reference, beam};
    std::unique_ptr<OnlineMonitor> monitor;
    std::map<int, int> ref_channels;
    ModuleBuffers sample;
    Long64_t alignment_rows = 0, next_attempt = 100000, signal_count = 0;
    WaveformSpool spool;
    std::vector<Signal> queue;
    std::deque<Signal> pending;
    std::vector<TimedHit> times;
    double newest = -std::numeric_limits<double>::infinity();
    double last_emitted = -std::numeric_limits<double>::infinity();
    Long64_t anchor_entry = -1;
    double anchor = 0;
    bool anchored = false;
    std::size_t event_count = 0;
};

} // namespace

int analyze_files(const std::vector<std::string>& files, const std::string& output,
                  const char* lut_path, bool build_events, int port, const std::string& address,
                  int verbose, bool save_waveforms, Long64_t alignment_entries)
{
    gEnv->SetValue("TFile.Recover", 0);
    std::set<int> modules;
    int reference_module = -1;
    const auto lut = load_all_module_luts(lut_path, &modules, &reference_module);
    StreamingRun analysis(lut, modules, build_events, port, address, reference_module);
    // Both runNNNN.root and runNNNN_..._wave.root use the input run number.
    // Custom input names without a run number retain their original titles.
    if (!files.empty()) {
        const auto name = fs::path(files.front()).filename().string();
        std::smatch match;
        if (std::regex_search(name, match, std::regex(R"(^run([0-9]{1,4})(?:_|\.root$))")))
            analysis.set_run_number(std::stoi(match[1]));
    }
    analysis.set_alignment_entries(alignment_entries);
    std::unique_ptr<OnlineOutput> staging;
    std::unique_ptr<TFile> file;
    std::unique_ptr<TTree> tree;
    if (!output.empty()) {
        staging = std::make_unique<OnlineOutput>(output.c_str());
        file = std::make_unique<TFile>(staging->path().c_str(), "CREATE");
        if (file->IsZombie()) throw std::runtime_error("Cannot create output: " + output);
        tree = std::make_unique<TTree>("tree", build_events ? "Built coincidence events" : "Individual signals");
        analysis.attach_output(*tree, save_waveforms && verbose == 1, save_waveforms);
    }

    // Buffer file names during startup alignment, then replay them once in split order.
    std::vector<std::filesystem::path> startup;
    bool saw_input = false;
    try {
        std::size_t file_number = 0;
        for (const auto& name : files) {
            const fs::path path(name);
            std::cerr << "Input file " << ++file_number << "/" << files.size() << ": " << name << '\n';
            auto input = open_completed(path);
            if (!input) {
                throw std::runtime_error("Selected input is incomplete or unreadable: " + path.string());
            }
            saw_input = true;
            if (analysis.needs_alignment()) {
                startup.push_back(path);
                analysis.read(*input, true);
                check_interrupt();
                if (analysis.needs_alignment()) continue;
                input.reset();
                for (const auto& saved : startup) {
                    auto replay = open_completed(saved);
                    if (!replay) throw std::runtime_error("Cannot replay split: " + saved.string());
                    analysis.read(*replay, false);
                    check_interrupt();
                }
                startup.clear();
            } else {
                analysis.read(*input, false);
                check_interrupt();
            }
        }
        if (!saw_input) throw std::runtime_error("No completed input files");
        if (analysis.needs_alignment()) throw std::runtime_error("Insufficient reference signals for alignment");
        analysis.finish();
    } catch (const AnalysisInterrupted&) {
        std::cerr << "Analysis interrupted; saving completed events\n";
    }
    if (file) {
        std::cerr << "Writing ROOT output: " << output << std::endl;
        analysis.write_histograms(*file);
        if (file->WriteTObject(tree.get()) <= 0) throw std::runtime_error("Cannot write output tree");
        tree->SetDirectory(nullptr);
        file->Close();
        if (file->TestBit(TFile::kWriteError)) throw std::runtime_error("Cannot write output: " + output);
        staging->publish();
        std::cerr << "Saved: " << output << std::endl;
    }
    if (port > 0 && !analysis_interrupted) analysis.display_results();
    return 0;
}

int analyze_wave_run(int run, const std::string& output, bool build_events, int port,
                     const std::string& address, int verbose, bool save_waveforms, unsigned max_files)
{
    gEnv->SetValue("TFile.Recover", 0);
    std::vector<std::string> inputs;
    for (const auto& [key, path] : find_splits(default_wave_directory())) {
        if (key.first != run) continue;
        auto file = open_completed(path);
        if (!file) {
            std::cerr << "Skipping incomplete split: " << path << '\n';
            continue;
        }
        inputs.push_back(path.string());
        if (max_files && inputs.size() == max_files) break;
    }
    if (inputs.empty()) throw std::runtime_error("No completed splits for run " + std::to_string(run));
    std::cerr << "Snapshot: " << inputs.size() << " completed input files; reading one at a time\n";
    return analyze_files(inputs, output, "lut/modules.txt", build_events, port, address,
                         verbose, save_waveforms, 100000);
}

int follow_wave_files(const std::string& directory, bool build_events, int port, const std::string& address)
{
    if (!fs::is_directory(directory)) throw std::runtime_error("Missing wave directory: " + directory);
    gEnv->SetValue("TFile.Recover", 0);
    std::set<int> modules;
    int reference_module = -1;
    auto lut = load_all_module_luts("lut/modules.txt", &modules, &reference_module);
    int run = -1;
    while (!analysis_interrupted) {
        try {
            StreamingRun analysis(lut, modules, build_events, port, address, reference_module);
            if (run >= 0) analysis.set_run_number(run);
            // Follow owns only read-only inputs and live histograms.
            std::signal(SIGINT, interrupt_analysis);
            auto next_check = std::chrono::steady_clock::time_point{};
            analysis.set_run_check([&] {
                const auto now = std::chrono::steady_clock::now();
                if (now < next_check) return;
                next_check = now + std::chrono::seconds(1);
                const auto files = find_splits(directory);
                if (!files.empty() && files.rbegin()->first.first > run) {
                    throw NewFollowRun{files.rbegin()->first.first};
                }
            });
            int split = 0;
            while (!analysis_interrupted) {
                const auto files = find_splits(directory);
                if (!files.empty()) {
                    const int latest = files.rbegin()->first.first;
                    if (run < 0) {
                        run = latest;
                        analysis.set_run_number(run);
                        std::cerr << "Following run " << run << '\n';
                    } else if (latest > run) {
                        throw NewFollowRun{latest};
                    }
                }
                // Gaps in split numbering must not block later available splits.
                const auto next = files.lower_bound({run, split});
                if (run >= 0 && next != files.end() && next->first.first == run) {
                    auto file = open_completed(next->second);
                    if (file) {
                        const bool aligning = analysis.needs_alignment();
                        analysis.read(*file, aligning);
                        split = aligning && !analysis.needs_alignment() ? 0 : next->first.second + 1;
                        continue;
                    }
                }
                const auto phase = analysis.needs_alignment() ? "Waiting for reference sample: " : "Waiting: ";
                analysis.wait(run < 0 ? "Waiting for first wave file"
                    : phase + std::string("run ") + std::to_string(run) + " split " + std::to_string(split));
            }
        } catch (const NewFollowRun& next) {
            std::cerr << "Switching run " << run << " -> " << next.number
                      << ": reset histograms and discard previous run buffers\n";
            run = next.number;
        }
    }
    return 0;
}

} // namespace ana
