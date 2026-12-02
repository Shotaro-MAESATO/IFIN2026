#pragma once

#include "event_builder.hpp"
#include "reference_analysis.hpp"
#include "scintillator_analysis.hpp"
#include "silicon_analysis.hpp"

#include <TH1.h>
#include <THttpServer.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TSystem.h>

#include <chrono>
#include <csignal>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace ana {

constexpr const char* online_analysis_directory = "analysis";

inline std::string online_event_build_directory(const std::string& coin_directory)
{
    return std::string("build_stats")
        + coin_directory.substr(std::string_view("coin").size());
}

inline volatile std::sig_atomic_t monitor_interrupted = 0;

inline void stop_monitor(int)
{
    monitor_interrupted = 1;
}

class OnlineMonitor {
public:
    OnlineMonitor(int port, const std::string& address, bool build_events,
                  ana::SiliconAnalysis& silicon,
                  ana::ReferenceAnalysis& reference, ana::ScintillatorAnalysis& labr,
                  ana::ScintillatorAnalysis& bgo, bool follow = false)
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
        if (follow && !build_events) {
            server.SetItemField("/", "_drawitem",
                "[Objects/ROSPHERE/A/adc/labr_adc_A1,Objects/BGO/A/adc/bgo_adc_A1,"
                "Objects/silicon/hit/ohmic,Objects/silicon/hit/junction]");
        }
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

} // namespace ana
