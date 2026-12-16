#pragma once

#include "inc/run_title.hpp"

#include <array>
#include <cmath>
#include <TCutG.h>
#include <string>

namespace ana::carbon12 {

// Empty path disables polygon acceptance: no particles pass the alpha gate.
// Select the alpha polygon ROOT file here. Paths are relative to the analysis directory.
inline const std::string alpha_cut_file = "cutg/amax_cuts_run0184.root";
inline constexpr double yield_excitation_center_mev = 4.44;
inline constexpr double yield_excitation_half_width_mev = 0.4;

// Geometry and masses follow univ/work/simulation/alpha_12C_scatt_gamma_decay_with_detector.cpp.
// Beam energy is at the reaction point. Measured energy is the full scattered-alpha kinetic energy.
inline constexpr double beam_energy_mev = 25.0;
// Right-handed silicon center relative to the reaction point: upstream view +X left, +Y up.
// Positive z is downstream; the silicon plane is perpendicular to the beam.
// Provisional geometry fitted to the 4.44 MeV peak in event0178 with current calibration.
// At fixed z = 40.4 mm, X/Y minimize strip peak-energy residuals.
// Scan results: rootfile/event0178_center_z_scan.txt (legacy upstream-display X, opposite sign).
inline constexpr double detector_x_mm = -0.956664;
inline constexpr double detector_y_mm = -1.19793;
inline constexpr double detector_z_mm = 40.4;
inline constexpr double alpha_mass_mev = 3727.379;
inline constexpr double carbon_mass_mev = 11174.862; // 12C nuclear mass.
// Same Z: use the neutral-atom mass difference to obtain the 13C nuclear mass.
// https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=C
// https://physics.nist.gov/cuu/Constants/Table/allascii.txt
inline constexpr double carbon13_nuclear_mass_mev =
    carbon_mass_mev + (13.00335483507 - 12.0) * 931.49410372;

// 16O nuclear mass = neutral atom minus eight electron masses plus total ionization energy.
// https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=O
// https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=O&units=1
inline constexpr double oxygen16_nuclear_mass_mev =
    15.99491461957 * 931.49410372 - 8.0 * 0.51099895069 + 0.002043843;

// Histogram axis in MeV. Negative values are retained to diagnose calibration offsets.
inline constexpr int excitation_bins = 1500;
inline constexpr double excitation_min_mev = -5.0;
inline constexpr double excitation_max_mev = 25.0;

// Shared Z scale for the three excitation maps. Higher counts saturate only in the display.
inline constexpr double excitation_z_min = 1.0;
inline constexpr double excitation_z_max = 5000.0;
inline constexpr int excitation_color_levels = 120;

// Kinematics axes: laboratory angle in degrees and scattered-alpha energy in MeV.
inline constexpr int junction_ring_count = 16;
// The displaced annulus sets the angular range of the plots only.
inline constexpr int kinetic_energy_bins = 500;
inline constexpr double kinetic_energy_min_mev = 0.0;
inline constexpr double kinetic_energy_max_mev = 25.0;

// Vertical gates on both kinema plots: |E_J - E_theory(theta)| <= half_width_mev.
struct KinematicGate {
    const char* state;       // Matches the suffix of kinema/alpha_12C_<state>.txt.
    double half_width_mev;
    const char* branch_label; // Identifier used in per-particle ROOT gate branches.
};
inline constexpr std::array<KinematicGate, 4> kinematic_gates{{
    {"g.s", 0.3, "gs"},
    {"4.44", 0.3, "4p44"},
    {"7.65", 0.3, "7p65"},
    {"9.65", 0.3, "9p65"},
}};
// Category 0: All reconstructed Junction particles. Category 1: Junction waveform present.
inline constexpr std::array<const char*, 2> waveform_suffix{"", "_with_waveform"};
using GateFlags = std::array<std::array<bool, kinematic_gates.size()>, waveform_suffix.size()>;

// The caller selects cut_seg<seg>_ch<ch> for the leading Junction strip.
// Polygon axes match make_amax_cuts.C: X=energy_hard [MeV], Y=soft Amax.
// Missing polygons, missing waveforms, and nonfinite values reject the hit.
// amax_hard is user_info[0], retained for future hardware-based PID conditions.
inline bool accepts_alpha(double energy_mev, double amax_soft, double amax_hard,
                          const TCutG* alpha_cut)
{
    return alpha_cut && std::isfinite(energy_mev) && std::isfinite(amax_soft)
        && alpha_cut->IsInside(energy_mev, amax_soft);
}

} // namespace ana::carbon12

#include "beam_monitor.hpp"
#include "inc/silicon_hists.hpp"
#include "inc/event_data.hpp"
#include "inc/histogram_directory.hpp"

#include <TCanvas.h>
#include <TColor.h>
#include <TROOT.h>
#include <TExec.h>
#include <TH1D.h>
#include <TCutG.h>
#include <TFile.h>
#include <TH2D.h>
#include <TGraph.h>
#include <TList.h>
#include <TLegend.h>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <cmath>
#include <limits>

namespace ana {

class Carbon12Analysis {
    static constexpr int rings = carbon12::junction_ring_count;
    static constexpr double pitch_mm = (detail::outer_radius - detail::inner_radius) / rings;

    static double angle_deg(double radius)
    {
        return std::atan2(radius, carbon12::detector_z_mm) * 180.0 / std::acos(-1.0);
    }

    static std::array<double, rings + 1> angle_edges()
    {
        std::array<double, rings + 1> edges{};
        for (int i = 0; i <= rings; ++i) {
            edges[i] = angle_deg(detail::inner_radius + i * pitch_mm);
        }
        // All azimuths share one axis. Include the displaced detector at both edges.
        const double offset = std::hypot(carbon12::detector_x_mm, carbon12::detector_y_mm);
        edges.front() = angle_deg(std::max(0.0, detail::inner_radius - offset));
        edges.back() = angle_deg(detail::outer_radius + offset);
        return edges;
    }

    static void set_excitation_scale(TH2D& map)
    {
        map.SetMinimum(carbon12::excitation_z_min);
        map.SetMaximum(carbon12::excitation_z_max);
        map.SetContour(carbon12::excitation_color_levels);
    }

    // A spectrum and its angular distribution always use the same particles.
    struct ExcitationSpectra {
        const std::string directory;
        const std::string canvas_name;
        TH1D spectrum;
        TH2D vs_theta_lab;

        ExcitationSpectra(const std::string& isotope, const std::string& title)
            : directory("analysis/" + isotope + "_Ex"),
              canvas_name("c_" + isotope + "_Ex_vs_theta_lab"),
              spectrum(("h_" + isotope + "_Ex").c_str(),
                       (title + ";E_{x} [MeV];Reconstructed particles").c_str(),
                       carbon12::excitation_bins, carbon12::excitation_min_mev, carbon12::excitation_max_mev),
              vs_theta_lab(("h_" + isotope + "_Ex_vs_theta_lab").c_str(),
                           (title + ";#theta_{lab} [deg];E_{x} [MeV];Reconstructed particles").c_str(),
                           rings, angle_edges().data(),
                           carbon12::excitation_bins, carbon12::excitation_min_mev, carbon12::excitation_max_mev)
        {
            spectrum.SetDirectory(nullptr);
            vs_theta_lab.SetDirectory(nullptr);
            vs_theta_lab.SetOption("COLZ");
            vs_theta_lab.SetStats(false);
        }

        void fill(double theta_lab_deg, double excitation_mev)
        {
            if (!std::isfinite(excitation_mev)) return;
            spectrum.Fill(excitation_mev);
            vs_theta_lab.Fill(theta_lab_deg, excitation_mev);
        }

        template<class Visitor>
        void visit_histograms(Visitor& visit)
        {
            visit(directory.c_str(), spectrum);
            visit(directory.c_str(), vs_theta_lab);
        }

        void write_canvas(TDirectory& output)
        {
            TVirtualPad::TContext pad_context;
            const bool was_batch = gROOT->IsBatch();
            gROOT->SetBatch(true);
            TCanvas canvas(canvas_name.c_str(), vs_theta_lab.GetTitle(), 850, 620);
            gROOT->SetBatch(was_batch);
            canvas.SetLogz();
            canvas.SetLeftMargin(0.13);
            canvas.SetBottomMargin(0.13);
            canvas.SetRightMargin(0.16);
            canvas.SetTicks();

            auto* view = static_cast<TH2D*>(vs_theta_lab.DrawCopy("COLZ"));
            set_excitation_scale(*view);
            view->GetZaxis()->SetTitle("");
            view->GetZaxis()->SetLabelSize(0.033);
            view->GetXaxis()->SetNdivisions(506);

            // Apply Viridis only while ROOT paints this map, then restore the default palette.
            // https://root.cern.ch/doc/PR/multipalette_8C.html
            auto* viridis = new TExec("excitation_viridis", "gStyle->SetPalette(kViridis);");
            viridis->SetBit(TObject::kCanDelete);
            canvas.GetListOfPrimitives()->AddFirst(viridis);
            auto* restore = new TExec("restore_palette", "gStyle->SetPalette(kBird);");
            restore->SetBit(TObject::kCanDelete);
            canvas.GetListOfPrimitives()->Add(restore);

            if (histogram_directory(output, directory).WriteTObject(&canvas) <= 0) {
                throw std::runtime_error("Cannot write excitation canvas " + canvas_name);
            }
        }
    };

public:
    void apply_run_title(const RunTitle& title)
    {
        run_title = title;
        visit_histograms(title);
    }

    Carbon12Analysis()
        : with_waveform("h_12C_Ex_with_waveform",
              "^{12}C excitation, alpha gate with Junction waveform;E_{x} [MeV];Reconstructed particles",
              carbon12::excitation_bins, carbon12::excitation_min_mev, carbon12::excitation_max_mev),
          excitation_carbon12("12C", "^{12}C excitation, all reconstructed particles"),
          excitation_carbon13("13C", "^{13}C target hypothesis, all reconstructed particles"),
          excitation_oxygen16("16O", "^{16}O target hypothesis, all reconstructed particles"),
          kinema_with_waveform("kinema_with_waveform",
              "^{12}C kinematics, reconstructed Junction with waveform;#theta_{lab} [deg];E_{#alpha} [MeV]",
              rings, angle_edges().data(),
              carbon12::kinetic_energy_bins, carbon12::kinetic_energy_min_mev, carbon12::kinetic_energy_max_mev),
          kinema_all("kinema",
              "^{12}C kinematics, reconstructed Junction;#theta_{lab} [deg];E_{#alpha} [MeV]",
              rings, angle_edges().data(),
              carbon12::kinetic_energy_bins, carbon12::kinetic_energy_min_mev, carbon12::kinetic_energy_max_mev),
          kinema_alpha("kinema_alpha",
              "^{12}C kinematics, alpha gate;#theta_{lab} [deg];E_{#alpha} [MeV]",
              rings, angle_edges().data(),
              carbon12::kinetic_energy_bins, carbon12::kinetic_energy_min_mev, carbon12::kinetic_energy_max_mev)
    {
        if (!carbon12::alpha_cut_file.empty()) {
            TDirectory::TContext context;
            TFile input(carbon12::alpha_cut_file.c_str());
            if (input.IsZombie()) throw std::runtime_error("Cannot open alpha cut file");
            int loaded = 0;
            for (int seg = 1; seg <= 4; ++seg) {
                for (int ch = 0; ch < 16; ++ch) {
                    auto* cut = input.Get<TCutG>(Form("cut_seg%d_ch%d", seg, ch));
                    if (cut) {
                        alpha_cuts[seg-1][ch].reset(static_cast<TCutG*>(cut->Clone()));
                        ++loaded;
                    }
                }
            }
            if (!loaded) throw std::runtime_error("No Junction alpha cuts found");
        }
        gated_excitation.SetDirectory(nullptr);
        beam_counts.SetDirectory(nullptr);
        beam_counts.SetOption("E1 P");
        beam_counts.SetMarkerStyle(20);
        beam_counts.SetMarkerSize(1.0);
        beam_counts.SetMarkerColor(kBlue + 1);
        beam_counts.SetLineColor(kBlue + 1);
        beam_counts.SetStats(false);
        beam_counts.SetMinimum(0);
        with_waveform.SetDirectory(nullptr);
        load_theory_tables();
        for (auto* histogram : {&kinema_with_waveform, &kinema_all, &kinema_alpha}) {
            histogram->SetDirectory(nullptr);
            histogram->SetOption("COLZ");
            histogram->SetStats(false);
            add_theory_curves(*histogram);
        }
    }

    static double reaction_radius_mm(double radius_mm, double phi_rad)
    {
        if (carbon12::detector_x_mm == 0.0 && carbon12::detector_y_mm == 0.0) return radius_mm;
        return std::hypot(carbon12::detector_x_mm + radius_mm * std::cos(phi_rad),
                          carbon12::detector_y_mm + radius_mm * std::sin(phi_rad));
    }

    static double excitation_energy(double radius_mm, double kinetic_energy,
                                    double target_mass_mev = carbon12::carbon_mass_mev)
    {
        if (!std::isfinite(radius_mm) || radius_mm < 0 || !std::isfinite(kinetic_energy) || kinetic_energy < 0) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        const double cos_theta = carbon12::detector_z_mm
            / std::hypot(carbon12::detector_z_mm, radius_mm);
        const double incident_momentum = std::sqrt(carbon12::beam_energy_mev
            * (carbon12::beam_energy_mev + 2.0 * carbon12::alpha_mass_mev));
        const double scattered_momentum = std::sqrt(kinetic_energy
            * (kinetic_energy + 2.0 * carbon12::alpha_mass_mev));
        const double recoil_momentum_squared = incident_momentum * incident_momentum
            + scattered_momentum * scattered_momentum
            - 2.0 * incident_momentum * scattered_momentum * cos_theta;
        const double transferred_energy = carbon12::beam_energy_mev - kinetic_energy;
        const double mass_squared_difference = 2.0 * target_mass_mev * transferred_energy
            + transferred_energy * transferred_energy - recoil_momentum_squared;
        const double missing_mass_squared = target_mass_mev * target_mass_mev
            + mass_squared_difference;
        if (missing_mass_squared <= 0 || target_mass_mev + transferred_energy <= 0) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        // Equivalent to sqrt(P_recoil^2) - M(target), with reduced cancellation.
        return mass_squared_difference
            / (std::sqrt(missing_mass_squared) + target_mass_mev);
    }

    bool accepts_alpha(int seg, int ch, double energy, double amax, double hard_amax = 0.0) const
    {
        return seg >= 1 && seg <= 4 && ch >= 0 && ch < 16
            && carbon12::accepts_alpha(energy, amax, hard_amax, alpha_cuts[seg-1][ch].get());
    }

    void normalize(double beam_pulses, double elapsed_seconds)
    {
        if (!std::isfinite(beam_pulses) || beam_pulses < 0
            || !std::isfinite(elapsed_seconds) || elapsed_seconds < 0) return;
        const double lower = carbon12::yield_excitation_center_mev - carbon12::yield_excitation_half_width_mev;
        const double upper = carbon12::yield_excitation_center_mev + carbon12::yield_excitation_half_width_mev;
        // Select histogram bins whose centers lie within the requested interval.
        const auto* axis = gated_excitation.GetXaxis();
        int first = axis->FindFixBin(lower);
        int last = axis->FindFixBin(upper);
        if (axis->GetBinCenter(first) < lower) ++first;
        if (axis->GetBinCenter(last) > upper) --last;
        const double count = gated_excitation.Integral(first, last);
        const double ratio = beam_pulses > 0 ? count / beam_pulses : 0;
        // Preserve one-second bins while extending the elapsed-time axis.
        while (elapsed_seconds >= beam_counts.GetXaxis()->GetXmax()) beam_counts.LabelsInflate();
        const int bin = beam_counts.FindFixBin(elapsed_seconds);
        beam_counts.SetBinContent(bin, ratio);
        const double error = beam_pulses > 0 ? std::sqrt(count) / beam_pulses : 0;
        beam_counts.SetBinError(bin, error);
        const auto title = beam_pulses > 0
            ? Form("^{12}C 4.44 #pm 0.4 MeV, alpha + kinema / beam pulse = %.5g (%.0f / %.0f)", ratio, count, beam_pulses)
            : Form("^{12}C 4.44 #pm 0.4 MeV, alpha + kinema / beam pulse: unavailable (%.0f / 0)", count);
        run_title.set(beam_counts, title);
        const double maximum = beam_counts.GetBinContent(beam_counts.GetMaximumBin());
        beam_counts.SetMaximum(maximum > 0 ? 1.5 * (maximum + error) : 1.0);
        const int right = std::max(beam_config::elapsed_display_bins, bin);
        beam_counts.GetXaxis()->SetRange(right - beam_config::elapsed_display_bins + 1, right);
    }

    void analyze_particle(ReconstructedParticle& particle)
    {
        // A merged Junction pulse has no particle-resolved Amax for the alpha cut.
        particle.alpha_gate = !particle.junction_merged && accepts_alpha(particle.segment, particle.channel,
            particle.leading_energy_mev, particle.amax_soft, particle.amax_hard);
        particle.kinema_gates.assign(theory_tables.size(), false);
        const double transverse = reaction_radius_mm(particle.radius_mm, particle.phi_rad);
        particle.theta_deg = angle_deg(transverse);
        const double x_mm = carbon12::detector_x_mm + particle.radius_mm * std::cos(particle.phi_rad);
        const double y_mm = carbon12::detector_y_mm + particle.radius_mm * std::sin(particle.phi_rad);
        // Use the same target-centered coordinates as theta; azimuth is [0, 360) degrees.
        particle.phi_deg = std::atan2(y_mm, x_mm) * 180.0 / std::acos(-1.0);
        if (particle.phi_deg < 0.0) particle.phi_deg += 360.0;
        particle.excitation_mev = excitation_energy(transverse, particle.energy_mev);
        if (!std::isfinite(particle.excitation_mev)) return;

        // Use the same particle for all target hypotheses. Only 12C is stored in the tree.
        excitation_carbon12.fill(particle.theta_deg, particle.excitation_mev);

        const double ex13_mev = excitation_energy(
            transverse, particle.energy_mev, carbon12::carbon13_nuclear_mass_mev);
        excitation_carbon13.fill(particle.theta_deg, ex13_mev);

        const double ex16_mev = excitation_energy(
            transverse, particle.energy_mev, carbon12::oxygen16_nuclear_mass_mev);
        excitation_oxygen16.fill(particle.theta_deg, ex16_mev);

        // Shared hits are displayed in the leading strip's angular bin.
        const double display_radius = detail::inner_radius + (particle.channel + 0.5) * pitch_mm;
        const double display_theta = angle_deg(reaction_radius_mm(display_radius, particle.phi_rad));
        kinema_all.Fill(display_theta, particle.energy_mev);
        if (particle.has_waveform) kinema_with_waveform.Fill(display_theta, particle.energy_mev);
        if (!particle.alpha_gate) return;
        if (particle.has_waveform) with_waveform.Fill(particle.excitation_mev);
        kinema_alpha.Fill(display_theta, particle.energy_mev);

        bool accepted_kinema = false;
        for (size_t i = 0; i < theory_tables.size(); ++i) {
            const double delta = particle.energy_mev - theory_tables[i].Eval(particle.theta_deg);
            if (std::abs(delta) <= carbon12::kinematic_gates[i].half_width_mev) {
                particle.kinema_gates[i] = true;
                accepted_kinema = true;
                event_gates[0][i] = true;
                if (particle.has_waveform) event_gates[1][i] = true;
            }
        }
        if (accepted_kinema) gated_excitation.Fill(particle.excitation_mev);
    }

    // LOGZ and PAL are JSROOT options. Native ROOT stores these settings on the canvas.
    void configure_online_excitation_maps()
    {
        const auto option = "COLZ LOGZ PAL" + std::to_string(kViridis);
        for (auto* map : excitation_maps()) {
            set_excitation_scale(*map);
            map->SetOption(option.c_str());
        }
    }

    void write_excitation_canvases(TDirectory& output)
    {
        excitation_carbon12.write_canvas(output);
        excitation_carbon13.write_canvas(output);
        excitation_oxygen16.write_canvas(output);
    }

    void clear_event() { event_gates = {}; }
    const carbon12::GateFlags& gates() const { return event_gates; }

    template<class Visitor>
    void visit_histograms(Visitor visit)
    {
        visit("beam", beam_counts);
        excitation_carbon12.visit_histograms(visit);
        visit(excitation_carbon12.directory.c_str(), with_waveform);
        visit(excitation_carbon12.directory.c_str(), gated_excitation);
        excitation_carbon13.visit_histograms(visit);
        excitation_oxygen16.visit_histograms(visit);
        visit("analysis/kinematics", kinema_all);
        visit("analysis/kinematics", kinema_with_waveform);
        visit("analysis/kinematics", kinema_alpha);
    }

private:
    std::array<TH2D*, 3> excitation_maps()
    {
        return {&excitation_carbon12.vs_theta_lab,
                &excitation_carbon13.vs_theta_lab,
                &excitation_oxygen16.vs_theta_lab};
    }

    std::array<std::array<std::unique_ptr<TCutG>, 16>, 4> alpha_cuts;
    RunTitle run_title;
    TH1D beam_counts{"h_12C_444_per_beam_pulse",
        "^{12}C 4.44 #pm 0.4 MeV, alpha + kinema / beam pulse;Elapsed time [s];12C_444 / beam pulse", beam_config::elapsed_display_bins, 0,
        beam_config::elapsed_display_bins * beam_config::bin_seconds};
    TH1D gated_excitation{"h_12C_Ex_alpha_kinema",
        "Alpha and kinematics gates;E_{x} [MeV];Particles",
        carbon12::excitation_bins, carbon12::excitation_min_mev, carbon12::excitation_max_mev};
    carbon12::GateFlags event_gates{};
    // Physics uses the full tables. Each histogram owns a separate display graph.
    std::array<TGraph, carbon12::kinematic_gates.size()> theory_tables;

    void load_theory_tables()
    {
        const auto& gates = carbon12::kinematic_gates;
        const auto detector_edges = angle_edges();
        for (size_t state = 0; state < gates.size(); ++state) {
            const std::string path = std::string("kinema/alpha_12C_") + gates[state].state + ".txt";
            std::ifstream input(path);
            if (!input) throw std::runtime_error("Cannot open kinematics table: " + path);
            std::vector<std::pair<double, double>> points;
            std::string line;
            while (std::getline(input, line)) {
                line = line.substr(0, line.find('#'));
                std::istringstream row(line);
                row >> std::ws;
                if (row.eof()) continue;
                double theta, energy;
                std::string extra;
                if (!(row >> theta >> energy) || (row >> extra)
                    || !std::isfinite(theta) || !std::isfinite(energy)) {
                    throw std::runtime_error("Invalid kinematics row in " + path);
                }
                points.emplace_back(theta, energy);
            }
            std::sort(points.begin(), points.end());
            if (input.bad() || points.size() < 2
                || points.front().first > detector_edges.front()
                || points.back().first < detector_edges.back()) {
                throw std::runtime_error("Kinematics table does not cover the detector: " + path);
            }
            auto& table = theory_tables[state];
            for (const auto& [theta, energy] : points) {
                table.SetPoint(table.GetN(), theta, energy);
            }
            table.SetBit(TGraph::kIsSortedX);
        }
    }

    void add_theory_curves(TH2D& histogram) const
    {
        const auto& gates = carbon12::kinematic_gates;
        const int colors[] = {kRed + 1, kOrange + 7, kGreen + 2, kMagenta + 1};
        const double theta_min = histogram.GetXaxis()->GetXmin();
        const double theta_max = histogram.GetXaxis()->GetXmax();
        auto legend = std::make_unique<TLegend>(0.62, 0.72, 0.88, 0.90);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        for (size_t state = 0; state < gates.size(); ++state) {
            const auto& table = theory_tables[state];
            const double low = std::max(theta_min, table.GetPointX(0));
            const double high = std::min(theta_max, table.GetPointX(table.GetN() - 1));
            if (low >= high) continue;

            auto graph = std::make_unique<TGraph>();
            graph->SetName((std::string("theory_") + gates[state].state).c_str());
            graph->SetTitle(gates[state].state);
            graph->SetLineColor(colors[state]);
            graph->SetLineWidth(2);
            graph->SetPoint(0, low, table.Eval(low));
            for (int i = 0; i < table.GetN(); ++i) {
                const double theta = table.GetPointX(i);
                if (theta > low && theta < high) {
                    graph->SetPoint(graph->GetN(), theta, table.GetPointY(i));
                }
            }
            graph->SetPoint(graph->GetN(), high, table.Eval(high));
            const std::string label = state == 0 ? "g.s." : std::string("E_{x} = ") + gates[state].state + " MeV";
            graph->SetBit(TGraph::kIsSortedX);
            legend->AddEntry(graph.get(), label.c_str(), "l");
            histogram.GetListOfFunctions()->Add(graph.release(), "L SAME");
        }
        histogram.GetListOfFunctions()->Add(legend.release());
    }

    TH1D with_waveform;
    ExcitationSpectra excitation_carbon12;
    ExcitationSpectra excitation_carbon13;
    ExcitationSpectra excitation_oxygen16;
    TH2D kinema_with_waveform;
    TH2D kinema_all;
    TH2D kinema_alpha;
};

} // namespace ana
