#include "inc/analyzer.hpp"
#include "inc/silicon_analysis.hpp"
#include "inc/scintillator_analysis.hpp"
#include "inc/detector_lookup.hpp"
#include "inc/detector_type.hpp"
#include "inc/event_builder.hpp"
#include "event_trigger.hpp"
#include "reference_signal.hpp"
#include "inc/reference_analysis.hpp"

#include <TBranch.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1.h>
#include <THttpServer.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TParameter.h>
#include <TLeaf.h>
#include <TTree.h>

#include <chrono>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {

constexpr const char* online_analysis_directory = "analysis";

std::string online_event_build_directory(const std::string& coin_directory)
{
    return std::string("build_stats")
        + coin_directory.substr(std::string_view("coin").size());
}

volatile std::sig_atomic_t monitor_interrupted = 0;

void stop_monitor(int)
{
    monitor_interrupted = 1;
}

class OnlineMonitor {
public:
    OnlineMonitor(int port, const std::string& address, bool build_events,
                  ana::SiliconAnalysis& silicon,
                  ana::ReferenceAnalysis& reference, ana::ScintillatorAnalysis& labr,
                  ana::ScintillatorAnalysis& bgo)
        : silicon(silicon),
          reference(reference),
          labr(labr),
          bgo(bgo),
          server(server_options(port, address).c_str()),
          url("http://" + (address.empty() ? "127.0.0.1" : address) + ":" + std::to_string(port) + "/")
    {
        if (!server.IsAnyEngine()) {
            throw std::runtime_error("Cannot start HTTP server on port " + std::to_string(port));
        }
        server.SetTimer(0);
        server.Register(online_analysis_directory, &status);
        if (!build_events) {
            register_detector_histograms();
        }
        register_reset_command();
        if (!address.empty() && address != "127.0.0.1") {
            server.AddLocation("currentdir/", "/dev/null/");
        }
        server.SetItemField("/", "_monitoring", "1000");
        server.SetItemField("/", "_layout", "grid2x2");
        server.SetItemField("/", "_drawitem",
                            "[Objects/reference/ref_event_status,Objects/silicon/hit/silicon_hit_comparison,"
                            "Objects/silicon/hit/ohmic,Objects/silicon/hit/junction]");
        server.SetItemField("/", "_drawopt", "[hist,colz text,colz l,colz l]");
        monitor_interrupted = 0;
        previous_handler = std::signal(SIGINT, stop_monitor);
        std::cerr << "Online monitor: " << url << '\n';
    }

    ~OnlineMonitor()
    {
        if (previous_handler != SIG_ERR) {
            std::signal(SIGINT, previous_handler);
        }
    }

    void update(const char* phase, Long64_t processed, Long64_t total, bool force = false)
    {
        if (monitor_interrupted) {
            throw std::runtime_error("Analysis interrupted");
        }
        const auto now = std::chrono::steady_clock::now();
        if (!force && now < next_update) {
            return;
        }
        status.SetTitle((std::string(phase) + ": " + std::to_string(processed) + "/"
                         + std::to_string(total)).c_str());
        service_requests();
        next_update = now + std::chrono::milliseconds(100);
    }

    void register_event_build_histograms(ana::EventBuilder& builder)
    {
        const auto& coin_directory = builder.histogram_directory();
        const auto stats_directory = online_event_build_directory(coin_directory);
        auto register_histogram = [&](const char* directory, TH1& histogram) {
            if (!server.Register(directory, &histogram)) {
                throw std::runtime_error("Cannot register event build histogram");
            }
        };

        builder.visit_histograms([&](const char* directory, TH1& histogram) {
            if (coin_directory == directory) {
                register_histogram(stats_directory.c_str(), histogram);
            }
        });
        register_detector_histograms();
        builder.visit_histograms([&](const char* directory, TH1& histogram) {
            if (coin_directory != directory) {
                register_histogram(directory, histogram);
            }
        });
    }

    void show_coincidence_panels(const std::string& directory)
    {
        const auto prefix = "Objects/" + online_event_build_directory(directory);
        const auto items = "[Objects/reference/ref_event_status,Objects/silicon/hit/multi,"
            "Objects/silicon/hit/ohmic,Objects/silicon/hit/junction,"
            "Objects/silicon/hit/silicon_hit_comparison," + prefix + "/trigger_time_vs_event]";
        server.SetItemField("/", "_layout", "grid2x3");
        server.SetItemField("/", "_drawitem", items.c_str());
        server.SetItemField("/", "_drawopt", "[hist,hist,colz l,colz l,colz text,colz]");
    }

    void wait_for_interrupt(Long64_t processed)
    {
        status.SetTitle(("Complete: " + std::to_string(processed) + " signals").c_str());
        std::cerr << "Analysis complete. Monitor remains available until Ctrl-C.\n";
        while (!monitor_interrupted) {
            service_requests();
            gSystem->Sleep(100);
        }
    }

private:
    void register_detector_histograms()
    {
        silicon.register_histograms(server);
        labr.register_histograms(server);
        bgo.register_histograms(server);
        reference.register_histograms(server);
    }

    static std::string server_options(int port, const std::string& address)
    {
        if (address.empty()) {
            return "http:" + std::to_string(port) + "?loopback;ro;noglobal";
        }
        return "http:" + address + ":" + std::to_string(port) + "?dirlisting=no;ro;noglobal";
    }

    void register_reset_command()
    {
        // The command sets a private flag. The analysis thread owns all histogram updates.
        const auto request_address = reinterpret_cast<std::uintptr_t>(&reset_request);
        const auto action = "reinterpret_cast<TNamed*>(" + std::to_string(request_address)
            + "ULL)->SetTitle(\"requested\")";
        constexpr const char* reset_command = "/ResetHistograms";
        const std::string icons_path = std::string(TROOT::GetDataDir().Data()) + "/icons/";
        server.AddLocation("monitor-icons/", icons_path.c_str());
        if (!server.RegisterCommand(reset_command, action.c_str(), "button;monitor-icons/ed_execute.png")) {
            throw std::runtime_error("Cannot register the histogram reset command");
        }
        server.Restrict(reset_command, "allow=all");
    }

    void service_requests()
    {
        server.ProcessRequests();
        if (std::string_view(reset_request.GetTitle()) == "requested") {
            silicon.reset_histograms();
            reference.reset_histograms();
            labr.reset_histograms();
            bgo.reset_histograms();
            reset_request.SetTitle("");
            std::cerr << "Online analysis histograms reset\n";
        }
    }

    ana::SiliconAnalysis& silicon;
    ana::ReferenceAnalysis& reference;
    ana::ScintillatorAnalysis& labr;
    ana::ScintillatorAnalysis& bgo;
    TNamed status{"status", "Starting"};
    TNamed reset_request{"reset_request", ""};
    THttpServer server;
    std::string url;
    std::chrono::steady_clock::time_point next_update{};
    void (*previous_handler)(int) = SIG_ERR;
};

class OnlineOutput {
public:
    explicit OnlineOutput(const char* destination)
        : final_path(std::filesystem::absolute(destination))
    {
        auto pattern = (final_path.parent_path() / ".online.XXXXXX").string();
        const char* directory = mkdtemp(pattern.data());
        if (!directory) {
            throw std::runtime_error("Cannot create a temporary output directory beside "
                                     + final_path.string());
        }
        staging_directory = directory;
        staging_path = staging_directory / final_path.filename();
    }

    ~OnlineOutput()
    {
        std::error_code error;
        std::filesystem::remove(staging_path, error);
        std::filesystem::remove(staging_directory, error);
    }

    const std::filesystem::path& path() const { return staging_path; }

    void publish()
    {
        std::filesystem::rename(staging_path, final_path);
    }

private:
    std::filesystem::path final_path;
    std::filesystem::path staging_directory;
    std::filesystem::path staging_path;
};

class Progress {
public:
    Progress(const char* phase, Long64_t total) : phase(phase), total(total)
    {
        std::cerr << phase << ": 0/" << total << '\n';
    }

    void update(Long64_t processed)
    {
        if (processed == total || (total > 0 && processed >= (next_percent * total + 99) / 100)) {
            const auto percent = total > 0 ? 100 * processed / total : 100;
            std::cerr << phase << ": " << processed << '/' << total << " (" << percent << "%)\n";
            next_percent = static_cast<int>((percent / 10 + 1) * 10);
        }
    }

private:
    const char* phase;
    Long64_t total;
    int next_percent = 10;
};

TDirectory& make_directory(TDirectory& parent, const char* name)
{
    auto* directory = parent.GetDirectory(name);
    if (!directory) {
        directory = parent.mkdir(name);
    }
    if (!directory) {
        throw std::runtime_error(std::string("Cannot create ROOT directory: ") + name);
    }
    return *directory;
}

TLeaf* find_scalar_leaf(TTree& tree, const char* name)
{
    auto* leaf = tree.GetLeaf(name);
    return leaf && !leaf->GetLeafCount() && leaf->GetLenStatic() == 1 ? leaf : nullptr;
}

} // namespace

int ana::analyze_run(const char* input_path, const char* output_path, const char* lut_path,
                     bool build_events, Long64_t alignment_entries,
                     int online_port, const std::string& online_address, int verbose_level)
{
    if (build_events) {
        event_trigger.validate();
    }

    TFile input(input_path, "READ");
    if (input.IsZombie()) {
        throw std::runtime_error(std::string("Cannot open input ROOT file: ") + input_path);
    }
    auto* tree = input.Get<TTree>("tree");
    if (!tree) {
        tree = input.Get<TTree>("event");
    }
    if (!tree) {
        throw std::runtime_error("Expected input TTree named tree or event");
    }

    auto* module = find_scalar_leaf(*tree, "module");
    auto* module_channel = find_scalar_leaf(*tree, "channel");
    if (!module || !module_channel) {
        module = find_scalar_leaf(*tree, "Mod");
        module_channel = find_scalar_leaf(*tree, "Ch");
    }
    if (!module || !module_channel) {
        throw std::runtime_error("Expected scalar module/channel or Mod/Ch leaves");
    }

    const auto* adc = find_scalar_leaf(*tree, "energy");
    const auto* timestamp = find_scalar_leaf(*tree, "timestamp_ns");
    const auto* user_info_leaf = tree->GetLeaf("user_info");
    auto* user_info_branch = tree->GetBranch("user_info");
    auto* waveform_branch = tree->GetBranch("analog_probe1");
    if (!adc || !timestamp || !user_info_leaf || user_info_leaf->GetLenStatic() != 4
        || user_info_leaf->GetLeafCount() || !user_info_branch || !waveform_branch) {
        throw std::runtime_error("Expected energy, timestamp_ns, user_info[4] and analog_probe1");
    }

    std::set<int> module_numbers;
    const auto lut = ana::load_all_module_luts(lut_path, &module_numbers);
    ana::SiliconAnalysis silicon_analysis("calib/silicon/param/calib_param.txt");
    std::unique_ptr<EventBuilder> event_builder;
    ReferenceAnalysis reference_analysis(module_numbers, lut);
    constexpr int scintillator_detector_count = 25;
    std::set<int> scintillator_ids;
    for (int id = 0; id < scintillator_detector_count; ++id) {
        scintillator_ids.insert(id);
    }
    ScintillatorAnalysis labr_analysis("LaBr", "labr", scintillator_ids, build_events);
    ScintillatorAnalysis bgo_analysis("BGO", "bgo", scintillator_ids);
    std::unique_ptr<OnlineMonitor> monitor;
    if (online_port != 0) {
        monitor = std::make_unique<OnlineMonitor>(online_port, online_address, build_events, silicon_analysis,
                                                  reference_analysis, labr_analysis, bgo_analysis);
    }
    tree->SetBranchStatus("*", false);
    for (const auto* leaf : {static_cast<const TLeaf*>(module),
                            static_cast<const TLeaf*>(module_channel), timestamp}) {
        tree->SetBranchStatus(leaf->GetBranch()->GetName(), true);
    }

    std::map<int, int> alignment_channels;
    for (const auto& [module_channel, address] : lut) {
        if (address.detector_type == static_cast<int>(DetectorType::ReferenceSignal)) {
            const auto [module_number, channel_number] = module_channel;
            const auto [entry, inserted] = alignment_channels.try_emplace(module_number, channel_number);
            if (!inserted) {
                entry->second = std::max(entry->second, channel_number);
            }
        }
    }

    ana::ModuleBuffers buffers;
    std::vector<ana::TimedHit> singles;
    const auto entry_count = tree->GetEntries();
    Progress input_progress("Reading input", entry_count);
    for (Long64_t entry = 0; entry < entry_count; ++entry) {
        input_progress.update(entry);
        if (monitor) {
            monitor->update("Reading input", entry, entry_count);
        }
        if (tree->GetEntry(entry) <= 0) {
            throw std::runtime_error("Cannot read timing metadata for entry " + std::to_string(entry));
        }
        const int module_number = static_cast<int>(module->GetValue());
        const int channel_number = static_cast<int>(module_channel->GetValue());
        const auto address = ana::find_detector_address(lut, module_number, channel_number);
        if (!address || address->detector_type < 0) {
            continue;
        }
        const bool is_reference = address->detector_type == static_cast<int>(DetectorType::ReferenceSignal);
        const bool is_trigger = build_events && event_trigger.matches(*address, module_number);
        const bool detector_signal = address->detector_seg >= 0 && address->detector_ch >= 0;
        if (!detector_signal && !is_trigger) {
            continue;
        }
        const double time_ns = timestamp->GetValue();
        if (!std::isfinite(time_ns)) {
            throw std::runtime_error("Invalid timestamp at entry " + std::to_string(entry));
        }
        const auto alignment_channel = alignment_channels.find(module_number);
        const bool use_for_alignment = is_reference && alignment_channel != alignment_channels.end()
            && channel_number == alignment_channel->second;
        const ana::TimedHit hit{
            entry, module_number, channel_number, time_ns, time_ns, is_trigger,
            use_for_alignment, is_reference, address->detector_type == static_cast<int>(DetectorType::BGO)
        };
        if (build_events) {
            buffers[module_number].push_back(hit);
        } else {
            singles.push_back(hit);
        }
    }
    input_progress.update(entry_count);
    if (build_events) {
        std::cerr << "Aligning module timestamps\n";
        if (monitor) {
            monitor->update("Aligning timestamps", entry_count, entry_count, true);
        }
    }
    if (build_events) {
        event_builder = std::make_unique<EventBuilder>(
            std::move(buffers), alignment_entries, event_trigger,
            -reference_time_advance_ns, bgo_minus_labr_offset_ns);
        if (monitor) {
            monitor->register_event_build_histograms(*event_builder);
            monitor->show_coincidence_panels(event_builder->histogram_directory());
        }
    }
    const auto& timed_hits = event_builder ? event_builder->hits() : singles;

    tree->SetBranchStatus(adc->GetBranch()->GetName(), true);
    tree->SetBranchStatus("user_info", true);
    tree->SetBranchStatus("analog_probe1", true);
    ULong64_t user_info[4]{};
    std::vector<Short_t> waveform;
    auto* input_waveform = &waveform;
    if (tree->SetBranchAddress("user_info", user_info) < 0
        || tree->SetBranchAddress("analog_probe1", &input_waveform) < 0) {
        throw std::runtime_error("Cannot bind user_info or analog_probe1");
    }

    int trigger_index = -1;
    std::unique_ptr<OnlineOutput> online_output;
    if (monitor) {
        online_output = std::make_unique<OnlineOutput>(output_path);
    }
    const char* write_path = online_output ? online_output->path().c_str() : output_path;
    TFile output(write_path, "CREATE");
    if (output.IsZombie()) {
        throw std::runtime_error(std::string("Cannot create output ROOT file: ") + output_path);
    }
    TTree output_tree("tree", build_events ? "Built coincidence events" : "Individual signals");
    if (build_events
        && !output_tree.Branch("trigger_index", &trigger_index, "trigger_index/I")) {
        throw std::runtime_error("Cannot create trigger index branch");
    }

    const bool save_processed_waveforms = verbose_level == 1;
    silicon_analysis.add_branches(output_tree, save_processed_waveforms);
    labr_analysis.add_branches(output_tree);
    bgo_analysis.add_branches(output_tree);
    reference_analysis.add_branches(output_tree, save_processed_waveforms);

    const char* analysis_phase = build_events ? "Building and analyzing events"
                                              : "Analyzing individual signals";
    Progress analysis_progress(analysis_phase, static_cast<Long64_t>(timed_hits.size()));
    std::size_t event_number = 0;
    for (std::size_t first = 0; first < timed_hits.size(); ++event_number) {
        silicon_analysis.clear_event();
        labr_analysis.clear_event();
        bgo_analysis.clear_event();
        reference_analysis.clear_event();
        trigger_index = -1;
        const int packed_anchor = event_builder
            ? event_builder->trigger_index(event_number) : -1;
        const std::size_t end = event_builder ? event_builder->event_end(event_number) : first + 1;
        for (std::size_t index = first; index < end; ++index) {
            const auto& raw = timed_hits[index];
            const auto& address = lut.at({raw.module, raw.channel});
            const auto detector_type = static_cast<ana::DetectorType>(address.detector_type);
            const bool is_scintillator = detector_type == DetectorType::LaBr || detector_type == DetectorType::BGO;
            if (adc->GetBranch()->GetEntry(raw.entry) <= 0
                || (!is_scintillator && (user_info_branch->GetEntry(raw.entry) <= 0
                                 || waveform_branch->GetEntry(raw.entry) <= 0))) {
                throw std::runtime_error("Cannot read hit payload for entry " + std::to_string(raw.entry));
            }
            const auto adc_value = static_cast<UShort_t>(adc->GetValue());
            const bool is_reference = detector_type == DetectorType::ReferenceSignal;
            if (packed_anchor >= 0 && !is_scintillator && !is_reference
                && index - first == static_cast<std::size_t>(packed_anchor)) {
                trigger_index = silicon_analysis.stored_hit_count();
            }
            switch (detector_type) {
            case DetectorType::Silicon:
                silicon_analysis.analyze(address, raw, adc_value, user_info, *input_waveform);
                break;
            case DetectorType::LaBr:
                labr_analysis.analyze(address.detector_seg, raw.module, raw.channel,
                                      raw.timestamp_ns, raw.corrected_ns, adc_value);
                break;
            case DetectorType::ReferenceSignal:
                reference_analysis.analyze(raw.module, raw.channel, raw.timestamp_ns,
                                           raw.corrected_ns, *input_waveform);
                break;
            case DetectorType::BGO:
                bgo_analysis.analyze(address.detector_seg, raw.module, raw.channel,
                                     raw.timestamp_ns, raw.corrected_ns, adc_value);
                break;
            case DetectorType::Unclassified:
            default:
                silicon_analysis.store_unhandled_hit(raw, adc_value, user_info, *input_waveform);
                break;
            }
        }

        if (build_events) {
            labr_analysis.match_bgo(bgo_analysis);
        }

        const bool ref_all1 = reference_analysis.finalize_event(build_events);
        if (build_events && ref_all1) {
            silicon_analysis.fill_time_resolution(reference_analysis);
        }

        const bool has_output_hits = silicon_analysis.stored_hit_count() > 0 || labr_analysis.size() > 0
            || bgo_analysis.size() > 0;
        const bool has_standalone_reference = !build_events && timed_hits[first].is_reference;
        if (event_builder || has_output_hits || has_standalone_reference) {
            if (output_tree.Fill() < 0) {
                throw std::runtime_error("Cannot write output event");
            }
        }
        if (event_builder) {
            event_builder->record_event(event_number, first, end, silicon_analysis.size(),
                                        labr_analysis.size(), bgo_analysis.size());
        }
        first = end;
        analysis_progress.update(static_cast<Long64_t>(first));
        if (monitor) {
            monitor->update("Analyzing signals", first, timed_hits.size());
        }
    }

    reference_analysis.print_summary(build_events);

    if (timed_hits.empty()) {
        analysis_progress.update(0);
    }
    std::cerr << "Writing ROOT output: " << output_path << '\n';
    silicon_analysis.write(output);
    labr_analysis.write(output);
    bgo_analysis.write(output);
    reference_analysis.write_histograms(output);
    if (event_builder) {
        event_builder->visit_histograms([&](const char* path, TH1& histogram) {
            auto& directory = make_directory(output, path);
            if (directory.WriteTObject(&histogram) <= 0) {
                throw std::runtime_error("Cannot write coincidence histogram");
            }
        });
        const double window_ns = event_trigger.before_ns + event_trigger.after_ns;
        const TParameter<double> window("coincidence_window_ns", window_ns);
        const TParameter<double> before("trigger_before_ns", event_trigger.before_ns);
        const TParameter<double> after("trigger_after_ns", event_trigger.after_ns);
        if (output.WriteTObject(&before) <= 0 || output.WriteTObject(&after) <= 0) {
            throw std::runtime_error("Cannot write trigger windows");
        }
        const TParameter<double> reference_shift("reference_time_shift_ns", -reference_time_advance_ns);
        const TParameter<double> bgo_offset("bgo_minus_labr_offset_ns", bgo_minus_labr_offset_ns);
        if (output.WriteTObject(&window) <= 0 || output.WriteTObject(&reference_shift) <= 0
            || output.WriteTObject(&bgo_offset) <= 0) {
            throw std::runtime_error("Cannot write coincidence settings");
        }
    }
    if (monitor) {
        monitor->update("Writing ROOT output", timed_hits.size(), timed_hits.size(), true);
    }
    if (output.WriteTObject(&output_tree) <= 0) {
        throw std::runtime_error(std::string("Cannot write output tree: ") + output_path);
    }
    output_tree.SetDirectory(nullptr);
    tree->ResetBranchAddresses();
    output.Close();
    if (output.TestBit(TFile::kWriteError)) {
        return 1;
    }
    if (monitor) {
        online_output->publish();
        online_output.reset();
        monitor->wait_for_interrupt(timed_hits.size());
    }
    return 0;
}
