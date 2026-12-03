#pragma once

#include "../carbon12_analysis.hpp"
#include "silicon_hists.hpp"

#include <TH1D.h>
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
public:
    Carbon12Analysis()
        : with_waveform("h_12C_Ex_with_waveform",
              "^{12}C excitation, Ohmic waveform present;E_{x} [MeV];Reconstructed particles",
              carbon12::excitation_bins, carbon12::excitation_min_mev, carbon12::excitation_max_mev),
          without_waveform("h_12C_Ex",
              "^{12}C excitation, Ohmic waveform absent;E_{x} [MeV];Reconstructed particles",
              carbon12::excitation_bins, carbon12::excitation_min_mev, carbon12::excitation_max_mev),
          kinema_with_waveform("kinema_with_waveform",
              "^{12}C kinematics, waveform present;#theta_{lab} [deg];E_{#alpha} [MeV]",
              carbon12::theta_bins, carbon12::theta_min_deg, carbon12::theta_max_deg,
              carbon12::kinetic_energy_bins, carbon12::kinetic_energy_min_mev, carbon12::kinetic_energy_max_mev),
          kinema_without_waveform("kinema",
              "^{12}C kinematics, waveform absent;#theta_{lab} [deg];E_{#alpha} [MeV]",
              carbon12::theta_bins, carbon12::theta_min_deg, carbon12::theta_max_deg,
              carbon12::kinetic_energy_bins, carbon12::kinetic_energy_min_mev, carbon12::kinetic_energy_max_mev)
    {
        with_waveform.SetDirectory(nullptr);
        without_waveform.SetDirectory(nullptr);
        for (auto* histogram : {&kinema_with_waveform, &kinema_without_waveform}) {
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

    static double excitation_energy(double radius_mm, double kinetic_energy)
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
        const double mass_squared_difference = 2.0 * carbon12::carbon_mass_mev * transferred_energy
            + transferred_energy * transferred_energy - recoil_momentum_squared;
        const double missing_mass_squared = carbon12::carbon_mass_mev * carbon12::carbon_mass_mev
            + mass_squared_difference;
        if (missing_mass_squared <= 0 || carbon12::carbon_mass_mev + transferred_energy <= 0) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        // Equivalent to sqrt(P_recoil^2) - M(12C), with reduced cancellation.
        return mass_squared_difference
            / (std::sqrt(missing_mass_squared) + carbon12::carbon_mass_mev);
    }

    void fill_excitation(double radius_mm, double phi_rad, double energy, double soft_amax, double hard_amax,
                         bool has_waveform)
    {
        const double excitation = excitation_energy(reaction_radius_mm(radius_mm, phi_rad), energy);
        if (!std::isfinite(excitation)
            || !carbon12::accepts_alpha(energy, soft_amax, hard_amax)) return;
        auto& histogram = has_waveform ? with_waveform : without_waveform;
        histogram.Fill(excitation);
    }

    void fill_junction_kinematics(int segment, int strip, double energy, double soft_amax,
                                  double hard_amax, bool has_waveform)
    {
        if (segment < 1 || segment > 4 || strip < 0 || strip >= 16) return;
        const double radius = detail::inner_radius
            + (strip + 0.5) * (detail::outer_radius - detail::inner_radius) / 16.0;
        // A Junction hit alone identifies a quadrant, so use its center azimuth.
        const double phi = detail::sector_angle(segment - 0.5, 4);
        const double transverse = reaction_radius_mm(radius, phi);
        if (!std::isfinite(excitation_energy(transverse, energy))
            || !carbon12::accepts_alpha(energy, soft_amax, hard_amax)) return;
        const double theta = std::atan2(transverse, carbon12::detector_z_mm) * 180.0 / std::acos(-1.0);
        auto& kinema = has_waveform ? kinema_with_waveform : kinema_without_waveform;
        kinema.Fill(theta, energy);
        if (theta < carbon12::theta_min_deg || theta > carbon12::theta_max_deg) return;
        for (size_t i = 0; i < curves.size(); ++i) {
            const double delta = energy - curves[i]->Eval(theta);
            if (std::abs(delta) <= carbon12::kinematic_gates[i].half_width_mev)
                event_gates[has_waveform ? 1 : 0][i] = true;
        }
    }

    void clear_event() { event_gates = {}; }
    const carbon12::GateFlags& gates() const { return event_gates; }

    template<class Visitor>
    void visit_histograms(Visitor visit)
    {
        visit("analysis", with_waveform);
        visit("analysis", without_waveform);
        visit("analysis", kinema_with_waveform);
        visit("analysis", kinema_without_waveform);
    }

private:
    carbon12::GateFlags event_gates{};
    // Non-owning views of the curves attached to the ordinary kinema histogram.
    std::array<const TGraph*, carbon12::kinematic_gates.size()> curves{};
    void add_theory_curves(TH2D& histogram)
    {
        const auto& gates = carbon12::kinematic_gates;
        const int colors[] = {kRed + 1, kOrange + 7, kGreen + 2, kMagenta + 1};
        auto legend = std::make_unique<TLegend>(0.62, 0.72, 0.88, 0.90);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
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
                || points.front().first > carbon12::theta_min_deg
                || points.back().first < carbon12::theta_max_deg) {
                throw std::runtime_error("Kinematics table does not cover the histogram: " + path);
            }
            TGraph full;
            for (const auto& [theta, energy] : points) full.SetPoint(full.GetN(), theta, energy);
            auto graph = std::make_unique<TGraph>();
            graph->SetName((std::string("theory_") + gates[state].state).c_str());
            graph->SetTitle(gates[state].state);
            graph->SetLineColor(colors[state]);
            graph->SetLineWidth(2);
            graph->SetPoint(0, carbon12::theta_min_deg, full.Eval(carbon12::theta_min_deg));
            for (const auto& [theta, energy] : points) {
                if (theta > carbon12::theta_min_deg && theta < carbon12::theta_max_deg) {
                    graph->SetPoint(graph->GetN(), theta, energy);
                }
            }
            graph->SetPoint(graph->GetN(), carbon12::theta_max_deg, full.Eval(carbon12::theta_max_deg));
            const std::string label = state == 0 ? "g.s." : std::string("E_{x} = ") + gates[state].state + " MeV";
            graph->SetBit(TGraph::kIsSortedX);
            if (&histogram == &kinema_without_waveform) curves[state] = graph.get();
            legend->AddEntry(graph.get(), label.c_str(), "l");
            histogram.GetListOfFunctions()->Add(graph.release(), "L SAME");
        }
        histogram.GetListOfFunctions()->Add(legend.release());
    }

    TH1D with_waveform;
    TH1D without_waveform;
    TH2D kinema_with_waveform;
    TH2D kinema_without_waveform;
};

} // namespace ana
