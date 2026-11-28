#include "inc/analyzer.hpp"
#include "inc/silicon_analysis.hpp"
#include "inc/detector_id_lookup.hpp"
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
#include <TSystem.h>
#include <TParameter.h>
#include <TLeaf.h>
#include <TTree.h>

#include <array>
#include <chrono>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {

volatile std::sig_atomic_t monitor_interrupted = 0;

void stop_monitor(int)
{
    monitor_interrupted = 1;
}

class OnlineMonitor {
public:
    OnlineMonitor(int port, const std::string& address, ana::SiliconAnalysis& silicon,
                  ana::ReferenceAnalysis& reference)
        : silicon(silicon),
          reference(reference),
          server(server_options(port, address).c_str()),
          url("http://" + (address.empty() ? "127.0.0.1" : address) + ":" + std::to_string(port) + "/")
    {
        if (!server.IsAnyEngine()) {
            throw std::runtime_error("Cannot start HTTP server on port " + std::to_string(port));
        }
        server.SetTimer(0);
        server.Register("analysis", &status);
        silicon.register_histograms(server);
        reference.register_histograms(server);
        if (address.empty() || address == "127.0.0.1") {
            register_reset_command();
        } else {
            server.AddLocation("currentdir/", "/dev/null/");
        }
        server.SetItemField("/", "_monitoring", "1000");
        server.SetItemField("/", "_layout", "grid2x2");
        server.SetItemField("/", "_drawitem",
                            "[Objects/silicon/hit/hitmap_seg,Objects/silicon/hit/junction,"
                            "Objects/silicon/hit/ohmic,Objects/silicon/silicon_quadrant_comparison]");
        server.SetItemField("/", "_drawopt", "[hist,colz l,colz l,colz text]");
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

    void register_coincidence_histogram(const char* directory, TH1& histogram)
    {
        if (!server.Register(directory, &histogram)) {
            throw std::runtime_error("Cannot register coincidence histogram");
        }
    }

    void show_coincidence_panels(const std::string& directory)
    {
        const auto prefix = "Objects/" + directory;
        const auto items = "[Objects/silicon/hit/hitmap_seg,Objects/silicon/hit/junction,"
            "Objects/silicon/hit/ohmic,Objects/silicon/silicon_quadrant_comparison,"
            + prefix + "/multi," + prefix + "/trigger_time_vs_event]";
        server.SetItemField("/", "_layout", "grid2x3");
        server.SetItemField("/", "_drawitem", items.c_str());
        server.SetItemField("/", "_drawopt", "[hist,colz l,colz l,colz text,hist,colz]");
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
        if (!server.RegisterCommand(reset_command, action.c_str(), "button;rootsys/icons/ed_delete.png")) {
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
            reset_request.SetTitle("");
            std::cerr << "Online analysis histograms reset\n";
        }
    }

    ana::SiliconAnalysis& silicon;
    ana::ReferenceAnalysis& reference;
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
    auto* directory = parent.mkdir(name);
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

struct BuiltEvent {
    int multiplicity = 0;
    std::vector<int> module, channel, si_seg, si_ch;
    std::vector<UShort_t> adc;
    std::vector<double> timestamp_ns, timestamp_corrected_ns, energy;
    std::vector<double> timing_cfd, adc_fir, amax;
    std::vector<std::vector<ULong64_t>> amax_hard;
    std::vector<std::vector<Short_t>> waveform;

    void clear()
    {
        multiplicity = 0;
        module.clear();
        channel.clear();
        si_seg.clear();
        si_ch.clear();
        adc.clear();
        timestamp_ns.clear();
        timestamp_corrected_ns.clear();
        energy.clear();
        amax_hard.clear();
        waveform.clear();
        timing_cfd.clear();
        adc_fir.clear();
        amax.clear();
    }
};

} // namespace

int ana::analyze_run(const char* input_path, const char* output_path, const char* lut_path,
                     bool build_events, Long64_t alignment_entries,
                     int online_port, const std::string& online_address)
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

    const auto lut = ana::load_all_module_luts(lut_path);
    ana::SiliconAnalysis silicon_analysis("calib/silicon/param/calib_param.txt");
    std::unique_ptr<EventBuilder> event_builder;
    ReferenceAnalysis reference_analysis;
    std::unique_ptr<OnlineMonitor> monitor;
    if (online_port != 0) {
        monitor = std::make_unique<OnlineMonitor>(online_port, online_address, silicon_analysis,
                                                  reference_analysis);
    }
    tree->SetBranchStatus("*", false);
    for (const auto* leaf : {static_cast<const TLeaf*>(module),
                            static_cast<const TLeaf*>(module_channel), timestamp}) {
        tree->SetBranchStatus(leaf->GetBranch()->GetName(), true);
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
        if (!address || address->detector_id < 0) {
            continue;
        }
        const bool is_reference = address->detector_id == static_cast<int>(DetectorType::ReferenceSignal);
        if (is_reference) {
            if (address->detector_seg != module_number || address->detector_ch != channel_number
                || module_number < 0 || module_number >= ReferenceAnalysis::board_count) {
                throw std::runtime_error("Invalid reference signal address for module "
                                         + std::to_string(module_number) + ", channel "
                                         + std::to_string(channel_number));
            }
        }
        const bool is_trigger = build_events && event_trigger.matches(*address, module_number);
        const bool detector_signal = address->detector_seg >= 0 && address->detector_ch >= 0;
        if (!detector_signal && !is_trigger) {
            continue;
        }
        const double time_ns = timestamp->GetValue();
        if (!std::isfinite(time_ns)) {
            throw std::runtime_error("Invalid timestamp at entry " + std::to_string(entry));
        }
        const ana::TimedHit hit{
            entry, module_number, channel_number, time_ns, time_ns, is_trigger,
            detector_signal && !is_reference, is_reference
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
            -reference_time_advance_ns);
        if (monitor) {
            const auto& directory = event_builder->histogram_directory();
            event_builder->visit_histograms([&](TH1& histogram) {
                monitor->register_coincidence_histogram(directory.c_str(), histogram);
            });
            monitor->show_coincidence_panels(directory);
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

    BuiltEvent event;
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

    if (!output_tree.Branch("multi", &event.multiplicity, "multi/I")
        || !output_tree.Branch("module", &event.module)
        || !output_tree.Branch("channel", &event.channel)
        || !output_tree.Branch("timestamp_ns", &event.timestamp_ns)
        || !output_tree.Branch("timestamp_corrected_ns", &event.timestamp_corrected_ns)
        || !output_tree.Branch("adc_hard", &event.adc)
        || !output_tree.Branch("energy_hard", &event.energy)
        || !output_tree.Branch("amax_hard", &event.amax_hard)
        || !output_tree.Branch("waveform", &event.waveform)
        || !output_tree.Branch("si_seg", &event.si_seg)
        || !output_tree.Branch("si_ch", &event.si_ch)
        || !output_tree.Branch("timing", &event.timing_cfd)
        || !output_tree.Branch("adc_fir", &event.adc_fir)
        || !output_tree.Branch("amax", &event.amax)) {
        throw std::runtime_error("Cannot create coincidence output branches");
    }

    reference_analysis.add_branches(output_tree);

    const char* analysis_phase = build_events ? "Building and analyzing events"
                                              : "Analyzing individual signals";
    Progress analysis_progress(analysis_phase, static_cast<Long64_t>(timed_hits.size()));
    std::size_t event_number = 0;
    for (std::size_t first = 0; first < timed_hits.size(); ++event_number) {
        event.clear();
        reference_analysis.clear_event();
        trigger_index = -1;
        const int packed_anchor = event_builder
            ? event_builder->trigger_index(event_number) : -1;
        const std::size_t end = event_builder ? event_builder->event_end(event_number) : first + 1;
        for (std::size_t index = first; index < end; ++index) {
            const auto& raw = timed_hits[index];
            if (adc->GetBranch()->GetEntry(raw.entry) <= 0 || user_info_branch->GetEntry(raw.entry) <= 0
                || waveform_branch->GetEntry(raw.entry) <= 0) {
                throw std::runtime_error("Cannot read hit payload for entry " + std::to_string(raw.entry));
            }
            const auto& address = lut.at({raw.module, raw.channel});
            const auto adc_value = static_cast<UShort_t>(adc->GetValue());
            ana::SiliconEvent silicon;
            switch (static_cast<ana::DetectorType>(address.detector_id)) {
            case ana::DetectorType::Silicon:
                silicon = silicon_analysis.analyze(address, {raw.module, raw.channel},
                                                   adc_value, user_info[0], *input_waveform);
                break;
            case ana::DetectorType::LaBr:
                break;
            case ana::DetectorType::BGO:
                break;
            case ana::DetectorType::ReferenceSignal:
                reference_analysis.analyze(address.detector_seg, raw.timestamp_ns,
                                           raw.corrected_ns, *input_waveform);
                continue;
            case ana::DetectorType::Unclassified:
            default:
                break;
            }
            if (packed_anchor >= 0 && index - first == static_cast<std::size_t>(packed_anchor)) {
                trigger_index = static_cast<int>(event.module.size());
            }
            event.module.push_back(raw.module);
            event.channel.push_back(raw.channel);
            event.adc.push_back(adc_value);
            event.timestamp_ns.push_back(raw.timestamp_ns);
            event.timestamp_corrected_ns.push_back(raw.corrected_ns);
            event.amax_hard.emplace_back(user_info, user_info + 4);
            event.waveform.push_back(*input_waveform);
            event.si_seg.push_back(silicon.seg);
            event.si_ch.push_back(silicon.channel);
            event.energy.push_back(silicon.energy);
            event.timing_cfd.push_back(silicon.timing_cfd);
            event.adc_fir.push_back(silicon.adc_fir);
            event.amax.push_back(silicon.amax);
        }
        event.multiplicity = static_cast<int>(event.module.size());
        // A standalone reference signal contributes to the CFD histograms only.
        if (event_builder || event.multiplicity > 0) {
            if (output_tree.Fill() < 0) {
                throw std::runtime_error("Cannot write output event");
            }
        }
        if (event_builder) {
            event_builder->record_event(event_number, first, end, event.multiplicity);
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
    if (event_builder) {
        auto& directory = make_directory(output, event_builder->histogram_directory().c_str());
        event_builder->visit_histograms([&](TH1& histogram) {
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
        if (output.WriteTObject(&window) <= 0 || output.WriteTObject(&reference_shift) <= 0) {
            throw std::runtime_error("Cannot write coincidence settings");
        }
    }
    silicon_analysis.write(output);
    reference_analysis.write_histograms(output);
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
