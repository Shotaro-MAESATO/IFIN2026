// .x macro/carbon12_strip_angular_distribution.C+("rootfile/event0307.root")
// .x macro/carbon12_strip_cross_section.C+("rootfile/event0307.root")
// Converts existing *_strip_angular_distribution.root per-sr graphs, without rereading events.
// Optional arguments: distribution file, target ug/cm2, efficiency, DAQ live fraction,
// hide_seg1 (display only), include_recovered (same as the third strip macro argument).
// Target thickness is along the beam, perpendicular to the foil.
// Approximate 12C abundance (98.9%): https://ciaaw.org/carbon.htm
// Only CM is drawn. Both Lab and CM graphs retain vertical statistical errors.
#include "carbon12_angles.hpp"
#include <TError.h>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TParameter.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace carbon12_normalization
{

// Each h_current entry is a pulse. Its weighted integral is not the pulse count.
double beam_pulses(TFile& file, double particles_per_pulse)
{
    auto* tree = file.Get<TTree>("tree");
    auto* current = file.Get<TH1>("beam/h_current");
    if (!tree || !current || !(current->GetEntries() > 0))
        throw std::runtime_error("Missing tree or no beam pulses in beam/h_current");
    const double pulses = current->GetEntries();
    const bool has_count = tree->GetBranch("beam_pulse_count");
    const bool has_particles = tree->GetBranch("beam_particle_count");
    if (has_count != has_particles)
        throw std::runtime_error("Incomplete beam counter branches");
    if (!has_count) {
        std::cerr << "Warning: legacy tree, beam normalization uses h_current and beam_monitor.hpp only.\n";
        return pulses;
    }
    TTreeReader reader(tree);
    TTreeReaderValue<ULong64_t> count(reader, "beam_pulse_count");
    TTreeReaderValue<Double_t> particles(reader, "beam_particle_count");
    if (tree->GetEntries() == 0 || reader.SetEntry(tree->GetEntries() - 1) != TTreeReader::kEntryValid ||
        !count.Get() || !particles.Get())
        throw std::runtime_error("Cannot read the final beam counters");
    const double expected = *count * particles_per_pulse;
    if (!std::isfinite(*particles) || std::abs(*particles - expected) > 1.e-9 * expected)
        throw std::runtime_error("Stored beam particles disagree with charge settings in beam_monitor.hpp");
    if (*count > pulses)
        throw std::runtime_error(
            "h_current has fewer pulses than the last event. Check for histogram resets.");
    if (*count < pulses)
        std::cerr << "Warning: h_current has " << pulses - *count
                  << " pulses beyond the last event counter. Using the full run.\n";
    return pulses;
}

} // namespace carbon12_normalization

void carbon12_strip_cross_section(const char* event_file = "rootfile/event0307.root",
                                  const char* distribution_file = "", double target_ug_cm2 = 42.0,
                                  double efficiency = 1.0, double live_fraction = 1.0, bool hide_seg1 = false,
                                  bool include_recovered = true) try
{
    using namespace carbon12_angles;
    load_angular_mask();
    constexpr double avogadro = 6.02214076e23;
    constexpr double elementary_charge_c = 1.602176634e-19;
    constexpr double carbon_molar_mass = 12.011; // g/mol, natural carbon.
    constexpr double carbon12_fraction = 0.989;
    namespace fs = std::filesystem;
    if (!std::isfinite(target_ug_cm2) || target_ug_cm2 <= 0 || !std::isfinite(efficiency) ||
        efficiency <= 0 || efficiency > 1 || !std::isfinite(live_fraction) || live_fraction <= 0 ||
        live_fraction > 1)
        throw std::invalid_argument(
            "Specify positive target thickness and 0 < efficiency, live fraction <= 1");
    if (ana::beam_config::charge_per_pulse_nc <= 0 || ana::beam_config::beam_charge_state <= 0)
        throw std::runtime_error("Configure beam charge and nC per pulse in beam_monitor.hpp");

    TFile events(event_file, "READ");
    if (events.IsZombie())
        throw std::runtime_error("Cannot open event file");
    const auto geometry = read_geometry(events);
    const std::string uuid = events.GetUUID().AsString();
    const double particles_per_pulse = ana::beam_config::charge_per_pulse_nc * 1.e-9 /
                                       (ana::beam_config::beam_charge_state * elementary_charge_c);
    const double pulses = carbon12_normalization::beam_pulses(events, particles_per_pulse);
    const double charge_nc = pulses * ana::beam_config::charge_per_pulse_nc;
    const double beam_particles = pulses * particles_per_pulse;
    const double target_nuclei = target_ug_cm2 * 1.e-6 / carbon_molar_mass * avogadro * carbon12_fraction;
    const double scale = 1.e27 / (beam_particles * target_nuclei * efficiency * live_fraction);
    events.Close();

    const fs::path source(event_file);
    const auto suffix = selection_suffix(include_recovered);
    const std::string prefix = (source.parent_path() / (source.stem().string() + "_strip_cross_section" +
                                                        suffix + (hide_seg1 ? "_without_seg1" : "")))
                                   .string();
    const std::string distribution =
        *distribution_file ? distribution_file
                           : (source.parent_path() /
                              (source.stem().string() + "_strip_angular_distribution" + suffix + ".root"))
                                 .string();
    TFile input(distribution.c_str(), "READ");
    if (input.IsZombie())
        throw std::runtime_error("Cannot open per-strip angular-distribution file");
    const auto* origin = input.Get<TNamed>("source_event_uuid");
    const auto* selection = input.Get<TParameter<int>>("include_recovered");
    if (!origin || uuid != origin->GetTitle() || !selection || selection->GetVal() != include_recovered)
        throw std::runtime_error(
            "Old or incompatible distribution. Rerun carbon12_strip_angular_distribution.C with the same "
            "event file and include_recovered.");
    const auto* mask = input.Get<TNamed>("dead_channels");
    if (!mask || dead_mask() != mask->GetTitle())
        throw std::runtime_error("Dead mask changed. Rebuild the strip distribution.");
    const auto recorded = read_geometry(input);
    if (recorded.x != geometry.x || recorded.y != geometry.y || recorded.z != geometry.z)
        throw std::runtime_error("Silicon geometry differs from the strip distribution");
    TGraphErrors* graphs[state_count][2][4]{}; // State, frame, segment.
    for (int state = 0; state < state_count; ++state) {
        for (int frame = 0; frame < 2; ++frame) {
            for (int seg = 0; seg < 4; ++seg) {
                const auto name = std::string(Form("g_%s_%s_seg%d_per_sr", gates[state].branch_label,
                                                   frame == 0 ? "lab" : "cm", seg + 1));
                auto* original = input.Get<TGraphErrors>(name.c_str());
                if (!original)
                    throw std::runtime_error("Missing graph: " + name);
                const std::string converted_name = Form("g_%s_%s_seg%d_mb_sr", gates[state].branch_label,
                                                        frame == 0 ? "lab" : "cm", seg + 1);
                auto* graph = static_cast<TGraphErrors*>(original->Clone(converted_name.c_str()));
                for (int point = 0; point < graph->GetN(); ++point) {
                    graph->SetPoint(point, original->GetPointX(point), original->GetPointY(point) * scale);
                    graph->SetPointError(point, 0.0, original->GetErrorY(point) * scale);
                }
                graphs[state][frame][seg] = graph;
            }
        }
    }
    input.Close();

    auto* canvas = new TCanvas(
        ("c_cross_section_" + source.stem().string() + suffix + (hide_seg1 ? "_without_seg1" : "")).c_str(),
        "12C differential cross section, CM", 850, 650);
    {
        constexpr int frame = 1; // CM display only.
        double xmin = 35.0;
        double xmax = 70.0;
        auto* pad = canvas->cd();
        pad->SetLogy();
        pad->SetLeftMargin(0.13);
        pad->SetRightMargin(0.26);
        auto* legend = new TLegend(0.76, 0.20, 0.995, 0.89);
        legend->SetTextSize(0.026);
        TGraphErrors* first = nullptr;
        double ymin = std::numeric_limits<double>::infinity(), ymax = 0;
        TGraphErrors* views[state_count][4]{};
        for (int state = 0; state < state_count; ++state) {
            for (int seg = 0; seg < 4; ++seg) {
                if (hide_seg1 && seg == 0)
                    continue; // Display only; preserve all data graphs.
                const auto* graph = graphs[state][frame][seg];
                auto* view = new TGraphErrors;
                views[state][seg] = view;
                view->SetName((std::string(graph->GetName()) + "_log_view").c_str());
                view->SetMarkerColor(colors[state]);
                view->SetLineColor(colors[state]);
                view->SetMarkerStyle(20 + seg);
                for (int point = 0; point < graph->GetN(); ++point) {
                    const double y = graph->GetPointY(point);
                    if (y <= 0)
                        continue;
                    const double x = graph->GetPointX(point);
                    xmin = std::min(xmin, x - 1.0);
                    xmax = std::max(xmax, x + 1.0);
                    const int next = view->GetN();
                    view->SetPoint(next, x, y);
                    view->SetPointError(next, 0.0, graph->GetErrorY(point));
                    ymin = std::min(ymin, y);
                    ymax = std::max(ymax, y + graph->GetErrorY(point));
                }
                if (view->GetN() == 0)
                    continue;
                if (!first)
                    first = view;
                legend->AddEntry(view, Form("%s Seg%d", state_label(state).c_str(), seg + 1), "p");
            }
        }
        if (!first)
            throw std::runtime_error("No accepted particles to display");
        first->SetTitle(
            Form("^{12}C, natC %g #mug/cm^{2} (#epsilon=%g, L=%g);#theta_{%s} [deg];d#sigma/d#Omega [mb/sr]",
                 target_ug_cm2, efficiency, live_fraction, frame == 0 ? "lab" : "cm"));
        first->SetMinimum(ymin * 0.5);
        first->SetMaximum(ymax * 2.0);
        first->Draw("AP");
        first->GetXaxis()->SetLimits(xmin, xmax);
        for (const auto& state : views)
            for (auto* view : state)
                if (view && view != first && view->GetN() > 0)
                    view->Draw("P SAME");
        legend->Draw();
    }
    canvas->Update();
    canvas->SaveAs((prefix + ".png").c_str());

    TFile output((prefix + ".root").c_str(), "RECREATE");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create cross-section file");
    std::ofstream table(prefix + ".txt");
    if (!table)
        throw std::runtime_error("Cannot create cross-section table");
    table << std::setprecision(17) << "# Include recovered: " << include_recovered << '\n'
          << "# Right-handed XYZ [mm]: " << geometry.x << " " << geometry.y << " " << geometry.z << '\n'
          << "# Beam pulses: " << pulses << "; nC/pulse: " << ana::beam_config::charge_per_pulse_nc
          << "; charge nC: " << charge_nc << "; beam particles: " << beam_particles << '\n'
          << "# 12C nuclei/cm2: " << target_nuclei << "; target ug/cm2: " << target_ug_cm2 << '\n'
          << "# Efficiency: " << efficiency << "; live fraction: " << live_fraction << "; scale: " << scale
          << '\n'
          << "# Statistical errors only. Source distribution's dead mask and geometric solid angles are "
             "retained.\n"
          << "state\tframe\tsegment\tgraph_point\ttheta_deg\tcross_section_mb_sr\terror_mb_sr\n";
    for (int state = 0; state < state_count; ++state) {
        for (int frame = 0; frame < 2; ++frame) {
            for (int seg = 0; seg < 4; ++seg) {
                auto* graph = graphs[state][frame][seg];
                graph->Write();
                for (int point = 0; point < graph->GetN(); ++point)
                    table << gates[state].branch_label << '\t' << (frame == 0 ? "lab" : "cm") << '\t'
                          << seg + 1 << '\t' << point << '\t' << graph->GetPointX(point) << '\t'
                          << graph->GetPointY(point) << '\t' << graph->GetErrorY(point) << '\n';
            }
        }
    }
    canvas->Write();
    write_selection(geometry, uuid, include_recovered);
    TNamed("dead_channels", dead_mask().c_str()).Write();
    TParameter<double>("beam_pulses", pulses).Write();
    TParameter<double>("charge_per_pulse_nc", ana::beam_config::charge_per_pulse_nc).Write();
    TParameter<double>("integrated_charge_nc", charge_nc).Write();
    TParameter<double>("beam_particles", beam_particles).Write();
    TParameter<double>("target_carbon12_nuclei_cm2", target_nuclei).Write();
    TParameter<double>("efficiency", efficiency).Write();
    TParameter<double>("live_fraction", live_fraction).Write();
    TParameter<double>("particles_per_sr_to_mb_sr", scale).Write();
    TNamed("source_event_file", event_file).Write();
    TNamed("source_distribution_file", distribution.c_str()).Write();
    TNamed("display_frame", "cm").Write();
    TNamed("display_segments", hide_seg1 ? "2,3,4" : "1,2,3,4").Write();
    TNamed("normalization",
           "natC target perpendicular to beam; 12C fraction 0.989; no beam/target systematic errors included")
        .Write();
    output.Close();
    table.close();
    std::cout << std::setprecision(12) << "Beam pulses: " << pulses << "\nCharge: " << charge_nc
              << " nC\nBeam alpha particles: " << beam_particles << "\n12C nuclei/cm2: " << target_nuclei
              << "\nparticles/sr -> mb/sr: multiply by " << scale << "\nSaved " << prefix
              << ".root/.txt/.png\n";
}
catch (const std::exception& error)
{
    ::Error("carbon12_strip_cross_section", "%s", error.what());
}
