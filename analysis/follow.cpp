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
#include <regex>
#include <tuple>

namespace ana {
namespace {

namespace fs = std::filesystem;
using Split = std::pair<int, int>;
using Catalog = std::map<Split, fs::path>;

Catalog find_splits(const fs::path& directory)
{
    static const std::regex pattern(R"(^run([0-9]{4})_([0-9]{4,})_IFIN2026_wave\.root$)");
    Catalog files;
    for (const auto& file : fs::directory_iterator(directory)) {
        const auto name = file.path().filename().string();
        std::smatch match;
        if (std::regex_match(name, match, pattern) && file.is_regular_file()) {
            files.emplace(Split{std::stoi(match[1]), std::stoi(match[2])}, file.path());
        }
    }
    return files;
}

// Require the final ROOT free-list record and the matching on-disk file length.
// Never recover an unfinished file by scanning baskets on the DAQ machine.
std::unique_ptr<TFile> open_completed(const fs::path& path)
{
    std::unique_ptr<TFile> file(TFile::Open(path.c_str(), "READ"));
    if (!file || file->IsZombie() || file->TestBit(TFile::kRecovered)
        || file->GetSeekFree() <= 0 || file->GetEND() != file->GetSize()) {
        return nullptr;
    }
    return file;
}

struct Signal {
    TimedHit time;
    DetectorAddress address;
    UShort_t adc;
    ULong64_t amax;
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
              const std::string& address)
        : lut(lut), build(build), silicon("calib/silicon/param/calib_param.txt"),
          reference(modules, lut), labr("LaBr", "labr", detector_ids(), build),
          bgo("BGO", "bgo", detector_ids()), monitor(port, address, build, silicon, reference, labr, bgo, true)
    {
        if (build) {
            event_trigger.validate();
            for (const auto& [key, detector] : lut) {
                if (detector.detector_type == static_cast<int>(DetectorType::ReferenceSignal)) {
                    // The ordered LUT visits each board's highest reference channel last.
                    ref_channels[key.first] = key.second;
                }
            }
            if (!ref_channels.count(0)) {
                throw std::runtime_error("Follow alignment requires a module 0 reference in the LUT");
            }
        }
    }

    void wait(const std::string& message)
    {
        for (int tick = 0; tick < 10 && !monitor_interrupted; ++tick) {
            monitor.update(message.c_str(), 0, 0);
            gSystem->Sleep(100);
        }
    }

    bool needs_alignment() const { return build && !builder; }

    void read(TFile& file, bool alignment)
    {
        auto* tree = file.Get<TTree>("wave");
        if (!tree) {
            throw std::runtime_error("Missing wave tree in " + std::string(file.GetName()));
        }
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
        for (Long64_t row = 0; row < count && !monitor_interrupted; ++row) {
            if (row % 2048 == 0) monitor.update(phase.c_str(), row, count);
            if (tree->GetEntry(row) <= 0 || !std::isfinite(ts)) {
                throw std::runtime_error("Invalid wave entry " + std::to_string(row) + " in " + file.GetName());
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

            const auto mapped = lut.find({module, channel});
            if (mapped == lut.end() || mapped->second.detector_type < 0) continue;
            const auto& detector = mapped->second;
            const auto type = static_cast<DetectorType>(detector.detector_type);
            const bool trigger = build && event_trigger.matches(detector, module);
            if ((detector.detector_seg < 0 || detector.detector_ch < 0) && !trigger) continue;
            double corrected = ts;
            if (build) {
                corrected += builder->module_offset(module);
                if (type == DetectorType::BGO) corrected -= bgo_minus_labr_offset_ns;
                if (type == DetectorType::ReferenceSignal) corrected -= reference_time_advance_ns;
            }
            Signal signal{{signal_count++, module, channel, ts, corrected, trigger}, detector, adc, info[0], {}};
            if (type == DetectorType::Silicon || type == DetectorType::ReferenceSignal) {
                signal.waveform = waveform->read(row);
            }
            if (build) {
                enqueue(std::move(signal));
            } else {
                clear_event();
                analyze(signal);
            }
        }
        tree->ResetBranchAddresses();
    }

    void finish()
    {
        if (!builder) return;
        while (!queue.empty()) pop_next();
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
            builder = std::make_unique<EventBuilder>(sample, event_trigger);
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

    void analyze(const Signal& signal)
    {
        const auto& h = signal.time;
        const ULong64_t info[4]{signal.amax, 0, 0, 0};
        switch (static_cast<DetectorType>(signal.address.detector_type)) {
        case DetectorType::Silicon:
            silicon.analyze(signal.address, h, signal.adc, info, signal.waveform);
            break;
        case DetectorType::LaBr:
            labr.analyze(signal.address.detector_seg, h.module, h.channel, h.timestamp_ns, h.corrected_ns, signal.adc);
            break;
        case DetectorType::BGO:
            bgo.analyze(signal.address.detector_seg, h.module, h.channel, h.timestamp_ns, h.corrected_ns, signal.adc);
            break;
        case DetectorType::ReferenceSignal:
            reference.analyze(h.module, h.channel, h.timestamp_ns, h.corrected_ns, signal.waveform);
            break;
        default:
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
        while (!queue.empty() && newest - queue.front().time.corrected_ns > follow_reorder_ns) pop_next();
    }

    void pop_next()
    {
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
        for (const auto& signal : pending) {
            analyze(signal);
            times.push_back(signal.time);
        }
        labr.match_bgo(bgo);
        if (reference.finalize_event(true)) {
            silicon.fill_time_resolution(reference);
        }
        builder->record_coincidence(event_count++, anchor, times, silicon.size(), labr.size(), bgo.size());
        pending.clear();
        anchored = false;
    }

    const DetectorLut& lut;
    bool build;
    SiliconAnalysis silicon;
    ReferenceAnalysis reference;
    ScintillatorAnalysis labr, bgo;
    std::unique_ptr<EventBuilder> builder;
    OnlineMonitor monitor;
    std::map<int, int> ref_channels;
    ModuleBuffers sample;
    Long64_t alignment_rows = 0, next_attempt = 100000, signal_count = 0;
    std::vector<Signal> queue;
    std::deque<Signal> pending;
    std::vector<TimedHit> times;
    double newest = -std::numeric_limits<double>::infinity();
    double last_emitted = -std::numeric_limits<double>::infinity();
    double anchor = 0;
    bool anchored = false;
    std::size_t event_count = 0;
};

} // namespace

int follow_wave_files(const std::string& directory, bool build_events, int port, const std::string& address)
{
    if (!fs::is_directory(directory)) throw std::runtime_error("Missing wave directory: " + directory);
    gEnv->SetValue("TFile.Recover", 0);
    std::set<int> modules;
    auto lut = load_all_module_luts("lut/modules.txt", &modules);
    int run = -1;
    while (true) {
        FollowRun analysis(lut, modules, build_events, port, address);
        int split = 0;
        while (!monitor_interrupted) {
            auto files = find_splits(directory);
            if (run < 0 && !files.empty()) run = files.rbegin()->first.first;
            auto next = files.find({run, split});
            if (next != files.end()) {
                auto file = open_completed(next->second);
                if (file) {
                    const bool aligning = analysis.needs_alignment();
                    analysis.read(*file, aligning);
                    // Replay all startup entries with the fixed module offsets.
                    split = aligning && !analysis.needs_alignment() ? 0 : split + 1;
                    continue;
                }
            } else if (run >= 0 && split > 0) {
                const auto following = files.lower_bound({run, split});
                if (following == files.end() || following->first.first == run) {
                    analysis.wait("Waiting for run " + std::to_string(run) + " split " + std::to_string(split));
                    continue;
                }
                analysis.finish();
                if (analysis.needs_alignment()) {
                    std::cerr << "Run " << run << " ended without sufficient reference signals\n";
                }
                run = following->first.first;
                break;
            }
            const auto phase = analysis.needs_alignment() ? "Waiting for reference sample: " : "Waiting: ";
            analysis.wait(run < 0 ? "Waiting for first wave file"
                : phase + std::string("run ") + std::to_string(run) + " split " + std::to_string(split));
        }
        if (monitor_interrupted) return 0;
    }
}

} // namespace ana
