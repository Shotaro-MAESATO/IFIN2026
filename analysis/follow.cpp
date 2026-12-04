#include "inc/analysis_output.hpp"
#include "inc/wave_splits.hpp"
#include "inc/analyzer.hpp"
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

struct Signal {
    TimedHit time;
    DetectorAddress address;
    UShort_t adc;
    ULong64_t info[4];
    std::vector<short> waveform;
};

struct Later {
    bool operator()(const Signal& a, const Signal& b) const
    {
        return std::tie(a.time.corrected_ns, a.time.entry)
             > std::tie(b.time.corrected_ns, b.time.entry);
    }
};

class FollowRun {
public:
    FollowRun(const DetectorLut& lut, const std::set<int>& modules, bool build, int port,
              const std::string& address, int reference_module)
        : lut(lut), build(build), reference_module(reference_module), silicon("calib/silicon/param/run0079/calib_param.txt", build),
          reference(modules, lut), labr("ROSPHERE", "labr", detector_ids(), build,
              "calib/labr/param/run0067_run0076/calib_param.txt", cebr_detector_ids(lut)),
          bgo("BGO", "bgo", detector_ids()), monitor(port, address, build, silicon, reference, labr, bgo, true)
    {
        monitor.register_beam(beam);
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
                monitor.register_event_build_histograms(*builder);
                monitor.show_coincidence_panels(builder->histogram_directory());
            } else if (!ref_channels.count(reference_module)) {
                throw std::runtime_error("Follow alignment requires a reference signal for manifest-first module " + std::to_string(reference_module));
            }
        }
    }

    void wait(const std::string& message)
    {
        for (int tick = 0; tick < 10 && !analysis_interrupted; ++tick) {
            monitor.update(message.c_str(), 0, 0);
            gSystem->Sleep(100);
        }
    }

    bool needs_alignment() const { return build && !builder; }

    void set_run_check(std::function<void()> check) { check_run = std::move(check); }

    void read(TFile& file, bool alignment)
    {
        auto* tree = file.Get<TTree>("wave");
        if (!tree) {
            throw std::runtime_error("Missing wave tree in " + std::string(file.GetName()));
        }
        struct ResetBranches {
            TTree* tree;
            ~ResetBranches() { tree->ResetBranchAddresses(); }
        } reset_branches{tree};
        tree->SetBranchStatus("*", false);
        UChar_t module{}, channel{};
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
        bind("module", &module, 1);
        bind("channel", &channel, 1);
        bind("timestamp_ns", &ts, 1);
        std::optional<InputWaveform> waveform;
        if (!alignment) {
            waveform.emplace(*tree);
            bind("energy", &adc, 1);
            bind("user_info", info, 4);
        }
        const auto count = tree->GetEntries();
        const auto phase = std::string(alignment ? "Aligning " : "Analyzing ") + file.GetName();
        std::cerr << phase << " (" << count << " entries)\n";
        auto& beam_rows = beam_rows_by_file[file.GetName()];
        for (Long64_t row = 0; row < count && !analysis_interrupted; ++row) {
            if (row % 2048 == 0) {
                if (check_run) check_run();
                monitor.update(phase.c_str(), row, count);
            }
            if (tree->GetEntry(row) <= 0 || !std::isfinite(ts)) {
                throw std::runtime_error("Invalid wave entry " + std::to_string(row) + " in " + file.GetName());
            }
            const auto mapped = lut.find({module, channel});
            const bool current = mapped != lut.end()
                && mapped->second.detector_type == static_cast<int>(DetectorType::Current);
            // Startup splits may be replayed after alignment. Count each row once.
            if (row >= beam_rows) {
                beam.observe(ts, current);
                beam_rows = row + 1;
            }
            if (alignment) {
                auto selected = ref_channels.find(module);
                if (selected != ref_channels.end() && selected->second == channel) {
                    sample[module].push_back({alignment_rows, module, channel, ts, ts});
                }
                ++alignment_rows;
                if (alignment_rows >= next_attempt || row + 1 == count) {
                    if (try_alignment()) break;
                    next_attempt = std::max(next_attempt, alignment_rows * 2);
                }
                continue;
            }

            if (current) continue;
            if (mapped == lut.end() || mapped->second.detector_type < 0) continue;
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
            if (type == DetectorType::Silicon || type == DetectorType::ReferenceSignal) {
                signal.waveform = waveform->read(row);
            }
            if (build) {
                enqueue(std::move(signal));
            } else {
                clear_event();
                analyze(signal);
                if (output_tree) {
                    reference.finalize_event(false);
                    fill_output();
                }
            }
        }
    }

    void attach_output(TTree& tree, bool verbose, bool save_waveforms)
    {
        output_tree = &tree;
        if (build && !tree.Branch("trigger_index", &trigger_index, "trigger_index/I"))
            throw std::runtime_error("Cannot create trigger index branch");
        silicon.add_branches(tree, verbose, save_waveforms);
        labr.add_branches(tree);
        bgo.add_branches(tree);
        reference.add_branches(tree, verbose, save_waveforms);
    }

    void write_histograms(TFile& file)
    {
        write_analysis_histograms(file, beam, silicon, labr, bgo, reference, builder.get());
    }

    void display_results() { monitor.wait_for_interrupt(signal_count); }

    void finish()
    {
        if (!builder) return;
        while (!queue.empty()) {
            check_interrupt();
            pop_next();
        }
        if (anchored) emit_event();
    }

private:
    static std::set<int> detector_ids()
    {
        std::set<int> ids;
        for (int id = 0; id < 25; ++id) ids.insert(id);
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
        monitor.register_event_build_histograms(*builder);
        monitor.show_coincidence_panels(builder->histogram_directory());
        return true;
    }

    void clear_event()
    {
        silicon.clear_event();
        reference.clear_event();
        labr.clear_event();
        bgo.clear_event();
    }

    void fill_output()
    {
        if (output_tree && output_tree->Fill() < 0) throw std::runtime_error("Cannot write output event");
    }

    void analyze(const Signal& signal)
    {
        const auto& h = signal.time;
        const auto& info = signal.info;
        switch (static_cast<DetectorType>(signal.address.detector_type)) {
        case DetectorType::Silicon:
            silicon.analyze(signal.address, h, signal.adc, info, signal.waveform);
            break;
        case DetectorType::CeBr:
        case DetectorType::LaBr:
            labr.analyze(signal.address.detector_seg, signal.address.detector_ch, h.module, h.channel, h.timestamp_ns, h.corrected_ns, signal.adc);
            break;
        case DetectorType::BGO:
            bgo.analyze(signal.address.detector_seg, signal.address.detector_ch, h.module, h.channel, h.timestamp_ns, h.corrected_ns, signal.adc);
            break;
        case DetectorType::ReferenceSignal:
            reference.analyze(h.module, h.channel, h.timestamp_ns, h.corrected_ns, signal.waveform);
            break;
        default:
            if (output_tree) silicon.store_unhandled_hit(h, signal.adc, info, signal.waveform);
            break;
        }
    }

    void enqueue(Signal signal)
    {
        if (signal.time.corrected_ns < last_emitted) {
            throw std::runtime_error("Wave timestamp arrived outside follow_reorder_ns at entry "
                                     + std::to_string(signal.time.entry));
        }
        newest = std::max(newest, signal.time.corrected_ns);
        queue.push_back(std::move(signal));
        std::push_heap(queue.begin(), queue.end(), Later{});
        while (!queue.empty() && newest - queue.front().time.corrected_ns > follow_reorder_ns) {
            check_interrupt();
            pop_next();
        }
    }

    void pop_next()
    {
        if (check_run) check_run();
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
        clear_event();
        times.clear();
        trigger_index = -1;
        for (const auto& signal : pending) {
            if (signal.time.entry == anchor_entry &&
                signal.address.detector_type == static_cast<int>(DetectorType::Silicon))
                trigger_index = silicon.stored_hit_count();
            analyze(signal);
            times.push_back(signal.time);
        }
        silicon.fill_ohmic_trigger_timing(trigger_index);
        labr.fill_reference_timing(reference);
        silicon.reconstruct_event();
        const double event_time = times.front().timestamp_ns;
        silicon.normalize_alpha_yield(beam.pulse_count_at(event_time), beam.elapsed_seconds_at(event_time));
        labr.fill_kinema_spectra(silicon.kinematic_gates());
        labr.fill_alpha_kinema(silicon.kinematic_gates(), reference);
        labr.match_bgo(bgo);
        if (reference.finalize_event(true)) {
            silicon.fill_time_resolution(reference);
        }
        fill_output();
        builder->record_coincidence(event_count++, anchor, times, silicon.size(), labr.size(), bgo.size());
        pending.clear();
        anchored = false;
    }

    std::function<void()> check_run;
    TTree* output_tree = nullptr;
    int trigger_index = -1;
    const DetectorLut& lut;
    bool build;
    int reference_module;
    SiliconAnalysis silicon;
    ReferenceAnalysis reference;
    ScintillatorAnalysis labr, bgo;
    std::unique_ptr<EventBuilder> builder;
    BeamMonitor beam;
    std::map<std::string, Long64_t> beam_rows_by_file;
    OnlineMonitor monitor;
    std::map<int, int> ref_channels;
    ModuleBuffers sample;
    Long64_t alignment_rows = 0, next_attempt = 100000, signal_count = 0;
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

int analyze_wave_run(int run, const std::string& output, bool build_events, int port,
                     const std::string& address, int verbose, bool save_waveforms)
{
    gEnv->SetValue("TFile.Recover", 0);
    std::set<int> modules;
    int reference_module = -1;
    const auto lut = load_all_module_luts("lut/modules.txt", &modules, &reference_module);
    FollowRun analysis(lut, modules, build_events, port, address, reference_module);
    const auto files = find_splits(ana::default_wave_directory());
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
        for (const auto& [key, path] : files) {
            if (key.first != run) continue;
            auto input = open_completed(path);
            if (!input) {
                std::cerr << "Skipping incomplete split: " << path << '\n';
                continue;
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
        if (!saw_input) throw std::runtime_error("No completed splits for run " + std::to_string(run));
        if (analysis.needs_alignment()) throw std::runtime_error("Insufficient reference signals for alignment");
        analysis.finish();
    } catch (const AnalysisInterrupted&) {
        std::cerr << "Online analysis interrupted\n";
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
    if (!analysis_interrupted) analysis.display_results();
    return 0;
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
            FollowRun analysis(lut, modules, build_events, port, address, reference_module);
            // Follow owns only read-only inputs and live histograms.
            std::signal(SIGINT, SIG_DFL);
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
