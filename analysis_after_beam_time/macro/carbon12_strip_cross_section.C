// .x macro/carbon12_strip_cross_section.C+("rootfile/event0307.root")
// Converts existing *_strip_angular_distribution.root per-sr graphs, without rereading events.
// Optional arguments: distribution file, target ug/cm2, efficiency, DAQ live fraction, hide_seg1.
// Target thickness is assumed along the beam; the foil is perpendicular to the beam.
// 12C abundance: approx. 98.9%; https://ciaaw.org/carbon.htm
// Horizontal error bars are hidden. Vertical errors are statistical only.
// The canvas displays CM only; both Lab and CM graphs remain in the ROOT file.
#include "../beam_monitor.hpp"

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

void carbon12_strip_cross_section(const char* event_file = "rootfile/event0307.root",
                                 const char* distribution_file = "",
                                 double target_ug_cm2 = 42.0,
                                 double efficiency = 1.0,
                                 double live_fraction = 1.0, bool hide_seg1 = false)
{
    constexpr double display_angle_min_deg = 35.0;
    constexpr double display_angle_max_deg = 70.0;
    constexpr double avogadro = 6.02214076e23;
    constexpr double elementary_charge_c = 1.602176634e-19;
    constexpr double carbon_molar_mass = 12.011; // g/mol, natural carbon.
    constexpr double carbon12_fraction = 0.989;
    namespace fs = std::filesystem;
    if (!std::isfinite(target_ug_cm2) || target_ug_cm2 <= 0
        || !std::isfinite(efficiency) || efficiency <= 0 || efficiency > 1
        || !std::isfinite(live_fraction) || live_fraction <= 0 || live_fraction > 1)
        throw std::invalid_argument("Specify positive target thickness and 0 < efficiency, live fraction <= 1");
    if (ana::beam_config::charge_per_pulse_nc <= 0 || ana::beam_config::beam_charge_state <= 0)
        throw std::runtime_error("Configure beam charge and nC per pulse in beam_monitor.hpp");

    TFile events(event_file, "READ");
    auto* current = events.Get<TH1>("beam/h_current");
    if (events.IsZombie() || !current) throw std::runtime_error("Missing beam/h_current");
    // Each observed beam pulse contributes one Fill; do not use the weighted Integral.
    const double pulses = current->GetEntries();
    if (pulses <= 0) throw std::runtime_error("No recorded beam pulses");
    const double charge_nc = pulses * ana::beam_config::charge_per_pulse_nc;
    const double beam_particles = charge_nc * 1.e-9
        / (ana::beam_config::beam_charge_state * elementary_charge_c);
    const double target_nuclei = target_ug_cm2 * 1.e-6
        / carbon_molar_mass * avogadro * carbon12_fraction;
    const double scale = 1.e27 / (beam_particles * target_nuclei * efficiency * live_fraction);
    events.Close();

    const fs::path source(event_file);
    const std::string prefix = (source.parent_path()
        / (source.stem().string() + "_strip_cross_section" + (hide_seg1 ? "_without_seg1" : ""))).string();
    const std::string distribution = *distribution_file ? distribution_file
        : (source.parent_path() / (source.stem().string() + "_strip_angular_distribution.root")).string();
    TFile input(distribution.c_str(), "READ");
    if (input.IsZombie()) throw std::runtime_error("Cannot open per-strip angular-distribution file");
    const char* states[2] = {"gs", "4p44"};
    const char* labels[2] = {"g.s.", "4.44 MeV"};
    TGraphErrors* graphs[2][2][4]{}; // State, frame, segment.
    for (int state = 0; state < 2; ++state) {
        for (int frame = 0; frame < 2; ++frame) {
            for (int seg = 0; seg < 4; ++seg) {
                const auto name = std::string(Form("g_%s_%s_seg%d_per_sr", states[state],
                                                  frame == 0 ? "lab" : "cm", seg + 1));
                auto* original = input.Get<TGraphErrors>(name.c_str());
                if (!original) throw std::runtime_error("Missing graph: " + name);
                const std::string converted_name = Form("g_%s_%s_seg%d_mb_sr", states[state],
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

    auto* canvas = new TCanvas(("c_cross_section_" + source.stem().string() + (hide_seg1 ? "_without_seg1" : "")).c_str(),
                               "12C differential cross section, CM", 850, 650);
    for (int frame = 1; frame < 2; ++frame) { // CM display only.
        auto* pad = canvas->cd();
        pad->SetLogy();
        pad->SetLeftMargin(0.13);
        pad->SetRightMargin(0.26);
        auto* legend = new TLegend(0.76, 0.57, 0.995, 0.89);
        legend->SetTextSize(0.026);
        TGraphErrors* first = nullptr;
        double ymin = std::numeric_limits<double>::infinity(), ymax = 0;
        TGraphErrors* views[2][4]{};
        for (int state = 0; state < 2; ++state) {
            for (int seg = 0; seg < 4; ++seg) {
                if (hide_seg1 && seg == 0) continue; // Display only; preserve all data graphs.
                const auto* graph = graphs[state][frame][seg];
                auto* view = new TGraphErrors;
                views[state][seg] = view;
                view->SetName((std::string(graph->GetName()) + "_log_view").c_str());
                view->SetMarkerColor(state == 0 ? kBlue + 1 : kRed + 1);
                view->SetLineColor(state == 0 ? kBlue + 1 : kRed + 1);
                view->SetMarkerStyle(20 + seg);
                for (int point = 0; point < graph->GetN(); ++point) {
                    const double y = graph->GetPointY(point);
                    if (y <= 0) continue;
                    const double x = graph->GetPointX(point);
                    const int next = view->GetN();
                    view->SetPoint(next, x, y);
                    view->SetPointError(next, 0.0, graph->GetErrorY(point));
                    ymin = std::min(ymin, y);
                    ymax = std::max(ymax, y + graph->GetErrorY(point));
                }
                if (view->GetN() == 0) continue;
                if (!first) first = view;
                legend->AddEntry(view, Form("%s Seg%d", labels[state], seg + 1), "p");
            }
        }
        if (!first) continue;
        first->SetTitle(Form("^{12}C, natC %g #mug/cm^{2} (#epsilon=%g, L=%g);#theta_{%s} [deg];d#sigma/d#Omega [mb/sr]",
                             target_ug_cm2, efficiency, live_fraction, frame == 0 ? "lab" : "cm"));
        first->SetMinimum(ymin * 0.5);
        first->SetMaximum(ymax * 2.0);
        first->Draw("AP");
        first->GetXaxis()->SetLimits(display_angle_min_deg, display_angle_max_deg);
        for (const auto& state : views)
            for (auto* view : state)
                if (view && view != first && view->GetN() > 0) view->Draw("P SAME");
        legend->Draw();
    }
    canvas->Update();
    canvas->SaveAs((prefix + ".png").c_str());

    TFile output((prefix + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot create cross-section file");
    std::ofstream table(prefix + ".txt");
    if (!table) throw std::runtime_error("Cannot create cross-section table");
    table << std::setprecision(17)
          << "# Beam pulses: " << pulses << "; nC/pulse: " << ana::beam_config::charge_per_pulse_nc
          << "; charge nC: " << charge_nc << "; beam particles: " << beam_particles << '\n'
          << "# 12C nuclei/cm2: " << target_nuclei << "; target ug/cm2: " << target_ug_cm2 << '\n'
          << "# Efficiency: " << efficiency << "; live fraction: " << live_fraction << "; scale: " << scale << '\n'
          << "# Statistical errors only. Source distribution's dead mask and geometric solid angles are retained.\n"
          << "state\tframe\tsegment\tgraph_point\ttheta_deg\tcross_section_mb_sr\terror_mb_sr\n";
    for (int state = 0; state < 2; ++state) {
        for (int frame = 0; frame < 2; ++frame) {
            for (int seg = 0; seg < 4; ++seg) {
                auto* graph = graphs[state][frame][seg];
                graph->Write();
                for (int point = 0; point < graph->GetN(); ++point)
                    table << states[state] << '\t' << (frame == 0 ? "lab" : "cm") << '\t' << seg + 1
                          << '\t' << point << '\t' << graph->GetPointX(point)
                          << '\t' << graph->GetPointY(point) << '\t' << graph->GetErrorY(point) << '\n';
            }
        }
    }
    canvas->Write();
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
    TNamed("normalization", "natC target perpendicular to beam; 12C fraction 0.989; no beam/target systematic errors included").Write();
    output.Close();
    table.close();
    std::cout << std::setprecision(12) << "Beam pulses: " << pulses << "\nCharge: " << charge_nc
              << " nC\nBeam alpha particles: " << beam_particles << "\n12C nuclei/cm2: " << target_nuclei
              << "\nparticles/sr -> mb/sr: multiply by " << scale
              << "\nSaved " << prefix << ".root/.txt/.png\n";
}
