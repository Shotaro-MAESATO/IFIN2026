#pragma once

#include "../carbon12_analysis.hpp"
#include "../inc/detector_lookup.hpp"
#include "../inc/silicon_hists.hpp"

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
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

namespace carbon12_angles
{

inline constexpr auto& gates = ana::carbon12::kinematic_gates;
inline constexpr int state_count = gates.size();
inline constexpr int colors[] = {kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1};
static_assert(state_count == std::size(colors), "Assign a color to every state");

inline double excitation_mev(int state)
{
    const std::string name = gates.at(state).state;
    return name == "g.s" ? 0.0 : std::stod(name);
}

inline std::string state_label(int state)
{
    const std::string name = gates.at(state).state;
    return name == "g.s" ? "g.s." : name + " MeV";
}

struct Geometry {
    double x, y, z; // mm, right-handed frame

    std::pair<double, double> range_deg() const
    {
        const double offset = std::hypot(x, y);
        const double near =
            std::max({0.0, ana::detail::inner_radius - offset, offset - ana::detail::outer_radius});
        const double far = ana::detail::outer_radius + offset;
        return {std::atan2(near, z) * 180 / std::acos(-1.0), std::atan2(far, z) * 180 / std::acos(-1.0)};
    }
};

inline Geometry read_geometry(TFile& file)
{
    auto* x = file.Get<TParameter<double>>("silicon_detector_x_mm");
    auto* y = file.Get<TParameter<double>>("silicon_detector_y_mm");
    auto* z = file.Get<TParameter<double>>("silicon_detector_z_mm");
    if (!x && !y && !z) {
        std::cerr << "Warning: no stored silicon XYZ. Verify the geometry in carbon12_analysis.hpp before "
                     "using these results.\n";
        return {ana::carbon12::detector_x_mm, ana::carbon12::detector_y_mm, ana::carbon12::detector_z_mm};
    }
    if (!x || !y || !z || !std::isfinite(x->GetVal()) || !std::isfinite(y->GetVal()) ||
        !std::isfinite(z->GetVal()) || z->GetVal() <= 0)
        throw std::runtime_error("Incomplete or invalid silicon geometry");
    const double sign = ana::silicon_coordinates::file_is_right_handed(file) ? 1 : -1;
    return {sign * x->GetVal(), y->GetVal(), z->GetVal()};
}

inline void write_selection(const Geometry& geometry, const std::string& uuid, bool include_recovered)
{
    TNamed("source_event_uuid", uuid.c_str()).Write();
    TNamed(ana::silicon_coordinates::frame_key, ana::silicon_coordinates::frame_name).Write();
    TParameter<double>("silicon_detector_x_mm", geometry.x).Write();
    TParameter<double>("silicon_detector_y_mm", geometry.y).Write();
    TParameter<double>("silicon_detector_z_mm", geometry.z).Write();
    TParameter<int>("include_recovered", include_recovered).Write();
}

inline std::string selection_suffix(bool include_recovered)
{
    return include_recovered ? "" : "_without_recovered";
}

inline ana::DeadSiliconChannels dead_channels;

inline void load_angular_mask()
{
    dead_channels = ana::load_dead_channels("lut/dead_channels.txt");
    // Preserve the two additional exclusions used only for angular acceptance.
    dead_channels.emplace(1, 0);
    dead_channels.emplace(5, 14);
}

inline std::string dead_mask()
{
    std::string mask;
    for (const auto& [segment, channel] : dead_channels) {
        if (!mask.empty())
            mask += ",";
        mask += std::to_string(segment) + "/" + std::to_string(channel);
    }
    return mask;
}

inline bool is_dead(int segment, int channel)
{
    return dead_channels.count({segment, channel}) != 0;
}

// Match the beam energy and nuclear masses used by the analyzer (MeV, c = 1).
constexpr double beam_energy = ana::carbon12::beam_energy_mev;
constexpr double alpha_mass = ana::carbon12::alpha_mass_mev;
constexpr double carbon_mass = ana::carbon12::carbon_mass_mev;

// Return the scattered alpha's CM angle for a two-body final state of excitation ex.
inline double cm_angle(double lab_degrees, double ex)
{
    const double pi = std::acos(-1.0);
    const double beam_total = alpha_mass + beam_energy;
    const double beam_momentum = std::sqrt(beam_energy * (beam_energy + 2 * alpha_mass));
    const double s = alpha_mass * alpha_mass + carbon_mass * carbon_mass + 2 * carbon_mass * beam_total;
    const double recoil_mass = carbon_mass + ex;
    const double energy_cm = (s + alpha_mass * alpha_mass - recoil_mass * recoil_mass) / (2 * std::sqrt(s));
    const double momentum_squared = energy_cm * energy_cm - alpha_mass * alpha_mass;
    if (momentum_squared <= 0)
        throw std::runtime_error("Final state is below threshold");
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
        if (lab < lab_degrees)
            low = theta;
        else
            high = theta;
    }
    return 0.5 * (low + high) * 180 / pi;
}

struct Particle {
    double theta_deg;
    int segment, channel;
    int neighbor_segment, neighbor_channel;
    bool dead;
};

// A particle index addresses the gates and recovered flag. Strip indices address Si hits.
template <class Fill> void for_each_particle(TFile& file, bool include_recovered, Fill fill)
{
    auto* tree = file.Get<TTree>("tree");
    if (!tree)
        throw std::runtime_error("Missing input tree");
    TTreeReader reader(tree);
    using Indices = TTreeReaderValue<std::vector<int>>;
    using Flags = TTreeReaderValue<std::vector<bool>>;
    TTreeReaderValue<std::vector<double>> theta(reader, "theta_deg_si");
    Indices segments(reader, "seg_si");
    Indices channels(reader, "ch_si");
    Indices junction(reader, "junction_index_si");
    Indices neighbor(reader, "junction_neighbor_index_si");
    Indices ohmic(reader, "ohmic_index_si");
    std::unique_ptr<Indices> ohmic_neighbor;
    if (tree->GetBranch("ohmic_neighbor_index_si"))
        ohmic_neighbor = std::make_unique<Indices>(reader, "ohmic_neighbor_index_si");

    std::unique_ptr<Flags> recovered;
    if (!include_recovered) {
        if (!tree->GetBranch("recovered_si"))
            throw std::runtime_error("Cannot exclude recovered particles without recovered_si");
        recovered = std::make_unique<Flags>(reader, "recovered_si");
    }
    std::array<std::unique_ptr<Flags>, state_count> flags;
    for (int state = 0; state < state_count; ++state) {
        const std::string name = std::string("kinema_gate_") + gates[state].branch_label + "_si";
        if (!tree->GetBranch(name.c_str()))
            throw std::runtime_error("Missing branch: " + name);
        flags[state] = std::make_unique<Flags>(reader, name.c_str());
    }

    Long64_t entries = 0;
    while (reader.Next()) {
        ++entries;
        const auto size = theta->size();
        if (segments->size() != channels->size() || junction->size() != size || neighbor->size() != size ||
            ohmic->size() != size || (ohmic_neighbor && (**ohmic_neighbor).size() != size) ||
            (recovered && (**recovered).size() != size))
            throw std::runtime_error("Inconsistent particle or hit vectors");
        for (const auto& gate : flags) {
            if ((**gate).size() != size)
                throw std::runtime_error("Gate size differs from theta_deg_si");
        }

        for (size_t i = 0; i < size; ++i) {
            if (recovered && (**recovered).at(i))
                continue;
            const int j = junction->at(i);
            const int n = neighbor->at(i);
            const int o = ohmic->at(i);
            const int on = ohmic_neighbor ? (**ohmic_neighbor).at(i) : -1;
            auto valid_hit = [&](int index, bool is_junction) {
                if (index < 0 || size_t(index) >= segments->size())
                    return false;
                const int seg = segments->at(index);
                const int ch = channels->at(index);
                return ch >= 0 && ch < 16 && (is_junction ? seg >= 1 && seg <= 4 : seg == 5);
            };
            if (!valid_hit(j, true) || !valid_hit(o, false) || (n >= 0 && !valid_hit(n, true)) ||
                (on >= 0 && !valid_hit(on, false)))
                throw std::runtime_error("Invalid Si strip index at entry " + std::to_string(entries - 1));
            bool dead = false;
            for (int hit : {j, n, o, on}) {
                if (hit >= 0 && is_dead(segments->at(hit), channels->at(hit)))
                    dead = true;
            }
            const Particle particle{theta->at(i),
                                    segments->at(j),
                                    channels->at(j),
                                    n < 0 ? -1 : segments->at(n),
                                    n < 0 ? -1 : channels->at(n),
                                    dead};
            for (int state = 0; state < state_count; ++state) {
                if (!(**flags[state]).at(i))
                    continue;
                if (!std::isfinite(particle.theta_deg))
                    throw std::runtime_error("Nonfinite gated angle");
                fill(state, particle);
            }
        }
    }
    if (entries != tree->GetEntries())
        throw std::runtime_error("Could not read all particle entries");
}

} // namespace carbon12_angles
