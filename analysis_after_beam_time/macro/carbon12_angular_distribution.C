// From the analysis directory:
// .x macro/carbon12_angular_distribution.C+("rootfile/event0184.root")
// Optional second argument: output prefix (without extension).
// Saves counts at prefix / prefix_2deg, plus solid-angle-normalized results at *_per_sr.
// Counts one reconstructed particle per accepted gate, without extra waveform/gamma cuts.
// CM graphs keep the Lab-bin counts and transform the bin edges for each final state.
// Kinematics: https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf

#include "../carbon12_analysis.hpp"
#include "../inc/silicon_hists.hpp"

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TNamed.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <utility>

namespace carbon12_angles {

// Use the stored reconstructed angles, including the detector offset.
constexpr double angle_min_deg = 30.0;
constexpr double angle_max_deg = 50.0;

// User-specified dead channels: {silicon segment, silicon channel}.
const std::array<std::pair<int, int>, 6> dead_channels{{
    {1, 0}, {1, 5}, {1, 13}, {4, 15}, {5, 1}, {5, 14}
}};

bool is_dead(int segment, int channel)
{
    return std::find(dead_channels.begin(), dead_channels.end(),
                     std::pair<int, int>{segment, channel}) != dead_channels.end();
}

// Match the beam energy and nuclear masses used by the analyzer (MeV, c = 1).
constexpr double beam_energy = ana::carbon12::beam_energy_mev;
constexpr double alpha_mass = ana::carbon12::alpha_mass_mev;
constexpr double carbon_mass = ana::carbon12::carbon_mass_mev;

// Return the scattered alpha's CM angle for a two-body final state of excitation ex.
double cm_angle(double lab_degrees, double ex)
{
    const double pi = std::acos(-1.0);
    const double beam_total = alpha_mass + beam_energy;
    const double beam_momentum = std::sqrt(beam_energy * (beam_energy + 2 * alpha_mass));
    const double s = alpha_mass * alpha_mass + carbon_mass * carbon_mass
        + 2 * carbon_mass * beam_total;
    const double recoil_mass = carbon_mass + ex;
    const double energy_cm = (s + alpha_mass * alpha_mass - recoil_mass * recoil_mass)
        / (2 * std::sqrt(s));
    const double momentum_squared = energy_cm * energy_cm - alpha_mass * alpha_mass;
    if (momentum_squared <= 0) throw std::runtime_error("Final state is below threshold");
    const double momentum_cm = std::sqrt(momentum_squared);
    const double beta = beam_momentum / (beam_total + carbon_mass);
    const double gamma = 1 / std::sqrt(1 - beta * beta);
    if (momentum_cm <= beta * energy_cm)
        throw std::runtime_error("This simple angle inversion requires a single-valued Lab-CM mapping");

    // Boost CM momenta to Lab and invert the angle by bisection.
    double low = 0;
    double high = pi;
    for (int step = 0; step < 60; ++step) {
        const double theta = 0.5 * (low + high);
        const double transverse = momentum_cm * std::sin(theta);
        const double longitudinal = gamma * (momentum_cm * std::cos(theta) + beta * energy_cm);
        const double lab = std::atan2(transverse, longitudinal) * 180 / pi;
        if (lab < lab_degrees) low = theta;
        else high = theta;
    }
    return 0.5 * (low + high) * 180 / pi;
}

// Ideal annular detector only: no dead channels, gaps, or efficiency correction.
double azimuth_fraction(double theta_lab)
{
    const double rho = ana::carbon12::detector_z_mm * std::tan(theta_lab);
    const double offset = std::hypot(ana::carbon12::detector_x_mm, ana::carbon12::detector_y_mm);
    auto inside = [&](double radius) {
        if (offset == 0) return rho <= radius ? 1.0 : 0.0;
        if (rho == 0) return offset <= radius ? 1.0 : 0.0;
        const double edge = (rho * rho + offset * offset - radius * radius) / (2 * rho * offset);
        if (edge <= -1) return 1.0;
        if (edge >= 1) return 0.0;
        return std::acos(edge) / std::acos(-1.0);
    };
    return inside(ana::detail::outer_radius) - inside(ana::detail::inner_radius);
}

// Sample rays on a Lab cone and reject pixels needing a dead Junction or Ohmic strip.
double live_azimuth_fraction(double theta_lab)
{
    constexpr int samples = 4096;
    const double pi = std::acos(-1.0);
    static const auto directions = [=] {
        std::array<std::pair<double, double>, samples> values{};
        for (int i = 0; i < samples; ++i) {
            const double phi = 2 * pi * (i + 0.5) / samples;
            values[i] = {std::cos(phi), std::sin(phi)};
        }
        return values;
    }();
    const double rho = ana::carbon12::detector_z_mm * std::tan(theta_lab);
    const double pitch = (ana::detail::outer_radius - ana::detail::inner_radius) / 16;
    int accepted = 0;
    for (const auto& direction : directions) {
        const double x = rho * direction.first - ana::carbon12::detector_x_mm;
        const double y = rho * direction.second - ana::carbon12::detector_y_mm;
        const double radius = std::hypot(x, y);
        if (radius < ana::detail::inner_radius || radius >= ana::detail::outer_radius) continue;
        const int junction = static_cast<int>((radius - ana::detail::inner_radius) / pitch);
        double phi = std::atan2(y, -x) - pi / 2; // Channel lookup uses the upstream display.
        if (phi < 0) phi += 2 * pi;
        const int ohmic = std::min(15, static_cast<int>(phi * 16 / (2 * pi)));
        const int segment = ohmic / 4 + 1;
        if (!is_dead(segment, junction) && !is_dead(5, ohmic)) ++accepted;
    }
    return static_cast<double>(accepted) / samples;
}

// Integrate accepted azimuth over each angular interval in Lab and CM.
std::array<double, 2> solid_angles(double low_deg, double high_deg, double excitation, bool exclude_dead = false)
{
    const int steps = exclude_dead ? 200 : 4000;
    const double pi = std::acos(-1.0);
    const double step_deg = (high_deg - low_deg) / steps;
    double previous_lab_cos = std::cos(low_deg * pi / 180);
    double previous_cm_cos = std::cos(cm_angle(low_deg, excitation) * pi / 180);
    std::array<double, 2> omega{};
    for (int step = 0; step < steps; ++step) {
        const double upper = low_deg + (step + 1) * step_deg;
        const double theta = (upper - 0.5 * step_deg) * pi / 180;
        const double fraction = exclude_dead ? live_azimuth_fraction(theta) : azimuth_fraction(theta);
        const double lab_cos = std::cos(upper * pi / 180);
        const double cm_cos = std::cos(cm_angle(upper, excitation) * pi / 180);
        omega[0] += 2 * pi * fraction * (previous_lab_cos - lab_cos);
        omega[1] += 2 * pi * fraction * (previous_cm_cos - cm_cos);
        previous_lab_cos = lab_cos;
        previous_cm_cos = cm_cos;
    }
    return omega;
}

} // namespace carbon12_angles

void carbon12_angular_distribution_binned(const char* input_file,
                                         const char* output_prefix, double bin_width_deg,
                                         bool per_sr = false, bool exclude_dead = false)
{
    namespace fs = std::filesystem;
    if (!std::isfinite(bin_width_deg) || bin_width_deg <= 0)
        throw std::runtime_error("Angular bin width must be positive");
    std::vector<double> edges;
    for (int bin = 0; carbon12_angles::angle_min_deg + bin * bin_width_deg
                        < carbon12_angles::angle_max_deg; ++bin)
        edges.push_back(carbon12_angles::angle_min_deg + bin * bin_width_deg);
    edges.push_back(carbon12_angles::angle_max_deg);
    if (edges.size() < 2) throw std::runtime_error("Configure at least two angular edges");
    for (size_t i = 0; i < edges.size(); ++i) {
        if (!std::isfinite(edges[i]) || edges[i] < 0 || edges[i] > 180
            || (i > 0 && edges[i] <= edges[i - 1]))
            throw std::runtime_error("Angular edges must increase within 0 to 180 degrees");
    }
    const int bin_count = static_cast<int>(edges.size()) - 1;
    const fs::path source(input_file);
    const std::string prefix = *output_prefix ? output_prefix
        : (source.parent_path() / (source.stem().string() + "_angular_distribution")).string();
    if (fs::absolute(prefix + ".root").lexically_normal() == fs::absolute(source).lexically_normal())
        throw std::runtime_error("Output ROOT file must differ from the input");

    TFile input(input_file, "READ");
    if (input.IsZombie()) throw std::runtime_error("Cannot open input ROOT file");
    auto* tree = input.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Missing input tree: tree");

    std::vector<double>* theta = nullptr;
    std::vector<bool>* gate_gs = nullptr;
    std::vector<bool>* gate_444 = nullptr;
    tree->SetBranchStatus("*", false);
    for (const char* name : {"theta_deg_si", "kinema_gate_gs_si", "kinema_gate_4p44_si"}) {
        if (!tree->GetBranch(name))
            throw std::runtime_error(std::string("Missing reconstructed-particle branch: ") + name);
        tree->SetBranchStatus(name, true);
    }
    if (tree->SetBranchAddress("theta_deg_si", &theta) < 0
        || tree->SetBranchAddress("kinema_gate_gs_si", &gate_gs) < 0
        || tree->SetBranchAddress("kinema_gate_4p44_si", &gate_444) < 0)
        throw std::runtime_error("Cannot bind angle or gate branches");

    std::vector<int> *segments = nullptr, *channels = nullptr;
    std::vector<int> *junction = nullptr, *neighbor = nullptr, *ohmic = nullptr;
    if (exclude_dead) {
        const char* names[] = {"seg_si", "ch_si", "junction_index_si", "junction_neighbor_index_si", "ohmic_index_si"};
        std::vector<int>** addresses[] = {&segments, &channels, &junction, &neighbor, &ohmic};
        for (int i = 0; i < 5; ++i) {
            if (!tree->GetBranch(names[i])) throw std::runtime_error(std::string("Missing branch: ") + names[i]);
            tree->SetBranchStatus(names[i], true);
            if (tree->SetBranchAddress(names[i], addresses[i]) < 0)
                throw std::runtime_error(std::string("Cannot bind branch: ") + names[i]);
        }
    }
    long long rejected_dead[2] = {0, 0};
    std::vector<double> counts[2] = {std::vector<double>(bin_count), std::vector<double>(bin_count)};
    long long outside[2] = {0, 0};
    for (Long64_t event = 0; event < tree->GetEntries(); ++event) {
        if (tree->GetEntry(event) <= 0) throw std::runtime_error("Cannot read input event");
        if (theta->size() != gate_gs->size() || theta->size() != gate_444->size())
            throw std::runtime_error("Particle angles and gate vectors have different sizes");
        if (exclude_dead && (junction->size() != theta->size() || neighbor->size() != theta->size()
            || ohmic->size() != theta->size() || segments->size() != channels->size()))
            throw std::runtime_error("Particle and strip-index vectors have different sizes");

        for (size_t particle = 0; particle < theta->size(); ++particle) {
            const double angle = theta->at(particle);
            const bool accepted[2] = {gate_gs->at(particle), gate_444->at(particle)};
            if (exclude_dead) {
                auto dead_hit = [&](int index) {
                    return index >= 0 && carbon12_angles::is_dead(segments->at(index), channels->at(index));
                };
                if (dead_hit(junction->at(particle)) || dead_hit(neighbor->at(particle))
                    || dead_hit(ohmic->at(particle))) {
                    for (int state = 0; state < 2; ++state) rejected_dead[state] += accepted[state];
                    continue;
                }
            }
            if (!std::isfinite(angle) || angle < edges.front() || angle > edges.back()) {
                for (int state = 0; state < 2; ++state) outside[state] += accepted[state];
                continue;
            }
            int bin = std::upper_bound(edges.begin(), edges.end(), angle) - edges.begin() - 1;
            if (bin == bin_count) --bin; // Include the upper edge in the last bin.
            for (int state = 0; state < 2; ++state) {
                if (accepted[state]) counts[state][bin] += 1;
            }
        }
    }
    input.Close();

    const auto parent = fs::path(prefix).parent_path();
    if (!parent.empty()) fs::create_directories(parent);
    std::ofstream table(prefix + ".txt");
    if (!table) throw std::runtime_error("Cannot create count table");
    table << "# Source: " << source << '\n'
          << "# Counts use stored alpha-plus-kinematics gates. Errors are sqrt(N).\n"
          << "# CM bins correspond to the same Lab bins; no cross-section normalization.\n"
          << "# Solid angle: displaced annulus; " << (exclude_dead ? "specified dead channels masked" : "all channels live") << "; no efficiency correction.\n"
          << "# Dead-channel correction: " << (exclude_dead ? "1/0,1/5,1/13,4/15,5/1,5/14; reject associated particles and mask solid angle" : "none") << '\n'
          << "# Y unit: " << (per_sr ? "particles/sr" : "particles/bin") << '\n'
          << "state\tlab_low_deg\tlab_high_deg\ttheta_lab_deg\thalf_lab_deg"
          << "\ttheta_cm_deg\thalf_cm_deg\tcount\tcount_error"
          << "\tomega_lab_sr\tomega_cm_sr\ty_lab\terror_lab\ty_cm\terror_cm\n" << std::setprecision(12);

    auto* canvas = new TCanvas(Form("c_angles_%s_%gdeg%s", source.stem().c_str(), bin_width_deg, exclude_dead ? "_live_per_sr" : (per_sr ? "_per_sr" : "")),
                              Form("12C angular distributions (%g degree bins), %s", bin_width_deg, per_sr ? "particles/sr" : "counts"), 1200, 800);
    canvas->Divide(2, 2);
    TGraphErrors* graphs[2][2]{}; // [state: gs/444][frame: Lab/CM].
    const char* states[2] = {"gs", "4p44"};
    const char* labels[2] = {"g.s.", "4.44 MeV"};
    const double excitations[2] = {0.0, 4.44};
    for (int state = 0; state < 2; ++state) {
        for (int frame = 0; frame < 2; ++frame) {
            auto* graph = new TGraphErrors(bin_count);
            graphs[state][frame] = graph;
            const std::string frame_name = frame == 0 ? "lab" : "cm";
            graph->SetName((std::string("g_") + states[state] + "_" + frame_name).c_str());
            graph->SetTitle((std::string("^{12}C ") + labels[state] + (exclude_dead ? ", dead channels masked" : "") + ";#theta_{"
                + frame_name + "} [deg];" + (per_sr ? "Particles / sr" : "Particles per angular interval")).c_str());
            graph->SetMarkerStyle(20);
            graph->SetMarkerColor(state == 0 ? kBlue + 1 : kRed + 1);
            graph->SetLineColor(state == 0 ? kBlue + 1 : kRed + 1);
            graph->SetMinimum(0);
        }
        double total = 0;
        for (int bin = 0; bin < bin_count; ++bin) {
            const double lab_low = edges[bin];
            const double lab_high = edges[bin + 1];
            const double cm_low = carbon12_angles::cm_angle(lab_low, excitations[state]);
            const double cm_high = carbon12_angles::cm_angle(lab_high, excitations[state]);
            const double lab = 0.5 * (lab_low + lab_high);
            const double cm = 0.5 * (cm_low + cm_high);
            const double count = counts[state][bin];
            const double error = std::sqrt(count);
            const auto omega = carbon12_angles::solid_angles(lab_low, lab_high, excitations[state], exclude_dead);
            if (omega[0] <= 0 || omega[1] <= 0)
                throw std::runtime_error("Angular bin has no geometric acceptance");
            const double scale_lab = per_sr ? 1 / omega[0] : 1;
            const double scale_cm = per_sr ? 1 / omega[1] : 1;
            graphs[state][0]->SetPoint(bin, lab, count * scale_lab);
            graphs[state][0]->SetPointError(bin, 0.5 * (lab_high - lab_low), error * scale_lab);
            graphs[state][1]->SetPoint(bin, cm, count * scale_cm);
            graphs[state][1]->SetPointError(bin, 0.5 * (cm_high - cm_low), error * scale_cm);
            table << states[state] << '\t' << lab_low << '\t' << lab_high << '\t' << lab
                  << '\t' << 0.5 * (lab_high - lab_low) << '\t' << cm
                  << '\t' << 0.5 * (cm_high - cm_low) << '\t' << count << '\t' << error
                  << '\t' << omega[0] << '\t' << omega[1]
                  << '\t' << count * scale_lab << '\t' << error * scale_lab
                  << '\t' << count * scale_cm << '\t' << error * scale_cm << '\n';
            total += count;
        }
        std::cout << labels[state] << ": " << total << " particles; outside angle bins: " << outside[state]
                  << "; rejected dead-channel particles: " << rejected_dead[state] << '\n';
        for (int frame = 0; frame < 2; ++frame) {
            canvas->cd(2 * state + frame + 1);
            graphs[state][frame]->Draw("AP");
        }
    }
    table.close();
    if (!table) throw std::runtime_error("Cannot finish count table");
    canvas->Update();
    canvas->SaveAs((prefix + ".png").c_str());
    TFile output((prefix + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot create output ROOT file");
    for (const auto& state : graphs)
        for (auto* graph : state) graph->Write();
    canvas->Write();
    TNamed("source_file", source.string().c_str()).Write();
    TNamed("cm_mapping", "State-specific two-body CM alpha angle; same counts as corresponding Lab interval").Write();
    TNamed("solid_angle_geometry", Form("Annulus: x=%g mm, y=%g mm, z=%g mm, inner=%g mm, outer=%g mm; see dead_channels mask; no efficiency correction",
        ana::carbon12::detector_x_mm, ana::carbon12::detector_y_mm, ana::carbon12::detector_z_mm,
        ana::detail::inner_radius, ana::detail::outer_radius)).Write();
    TNamed("dead_channels", exclude_dead ? "1/0,1/5,1/13,4/15,5/1,5/14; ideal live pixel acceptance" : "none").Write();
    TNamed("y_unit", per_sr ? "particles/sr" : "particles/bin").Write();
    output.Close();
    std::cout << "Saved " << prefix << ".root, .txt, .png\n";
    // Canvas and graphs stay alive for interactive use after the files close.
}

// Produce both binnings. The original filenames retain the 1-degree results.
void carbon12_angular_distribution(const char* input_file = "rootfile/event0184.root",
                                  const char* output_prefix = "")
{
    const std::filesystem::path source(input_file);
    const std::string prefix = *output_prefix ? output_prefix
        : (source.parent_path() / (source.stem().string() + "_angular_distribution")).string();
    carbon12_angular_distribution_binned(input_file, prefix.c_str(), 1.0);
    carbon12_angular_distribution_binned(input_file, (prefix + "_2deg").c_str(), 2.0);
    carbon12_angular_distribution_binned(input_file, (prefix + "_per_sr").c_str(), 1.0, true);
    carbon12_angular_distribution_binned(input_file, (prefix + "_2deg_per_sr").c_str(), 2.0, true);
    carbon12_angular_distribution_binned(input_file, (prefix + "_dead_corrected_per_sr").c_str(), 1.0, true, true);
    carbon12_angular_distribution_binned(input_file, (prefix + "_2deg_dead_corrected_per_sr").c_str(), 2.0, true, true);
}
