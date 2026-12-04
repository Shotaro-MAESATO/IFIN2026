#include "inc/silicon_reconstruction.hpp"
#include "inc/silicon_hists.hpp"
#include "silicon_reconstruction.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace ana::si_reco {
namespace {

using Mask = std::uint32_t;
static_assert(max_strips < 32);
Mask bit(int index) { return Mask{1} << index; }

struct Cluster {
    int first, second;
    double energy;
    bool shared() const { return second >= 0; }
};

bool adjacent(const Strip& a, const Strip& b)
{
    if (a.segment != b.segment) return false;
    const int distance = std::abs(a.channel - b.channel);
    return distance == 1 || (a.segment == 5 && distance == 15);
}

std::vector<Cluster> clusters(const std::vector<int>& indices, const std::vector<Strip>& strips)
{
    std::vector<Cluster> result;
    for (auto i : indices) {
        result.push_back({i, -1, strips[i].energy});
        for (auto j : indices) {
            if (j <= i || !adjacent(strips[i], strips[j])) continue;
            // Put the lower strip first, except for the circular Ohmic 15/0 boundary.
            bool forward = strips[j].channel == (strips[i].channel + 1) % 16;
            result.push_back({forward ? i : j, forward ? j : i, strips[i].energy + strips[j].energy});
        }
    }
    return result;
}

int leading(const Cluster& cluster, const std::vector<Strip>& strips)
{
    if (cluster.shared() && strips[cluster.second].energy > strips[cluster.first].energy)
        return cluster.second;
    return cluster.first;
}

struct Candidate {
    Mask hits;
    Particle particle;
    bool validated;
};

// Enumerate disjoint assignments covering all silicon strips; a second solution
// suffices to establish ambiguity. Never publish a partial search as unique.
struct Search {
    const std::vector<Candidate>& candidates;
    unsigned steps = 0, solutions = 0;
    bool busy = false;
    std::vector<int> path, solution;

    void run(Mask remaining)
    {
        if (busy || solutions >= 2) return;
        if (++steps > max_search_steps) {
            busy = true;
            return;
        }
        if (!remaining) {
            ++solutions;
            solution = path;
            return;
        }
        const Mask first = remaining & (0u - remaining);
        for (size_t i = 0; i < candidates.size(); ++i) {
            const Mask hits = candidates[i].hits;
            if (!(hits & first) || (hits & remaining) != hits) continue;
            path.push_back(i);
            run(remaining ^ hits);
            path.pop_back();
            if (busy || solutions >= 2) break;
        }
    }
};

} // namespace

Reconstruction::Reconstruction()
    : energy_11("energy_j1_o1","J1 O1;Ohmic energy [MeV];Junction energy [MeV]",250,0,25,250,0,25),
      energy_21("energy_j2_o1","Adjacent J2 O1;Ohmic energy [MeV];Junction sum [MeV]",250,0,25,250,0,25),
      energy_12("energy_j1_o2","J1 adjacent O2;Ohmic sum [MeV];Junction energy [MeV]",250,0,25,250,0,25),
      energy_22("energy_j2_o2","Adjacent J2 O2;Ohmic sum [MeV];Junction sum [MeV]",250,0,25,250,0,25),
      junction_fraction("sharing_j","J2 O1;Second strip energy fraction;Junction sum - Ohmic [MeV]",100,0,1,400,-2,2),
      ohmic_fraction("sharing_o","J1 O2;Second strip energy fraction;Junction - Ohmic sum [MeV]",100,0,1,400,-2,2),
      single_energy_difference("de_j1_o1","J1 O1;Junction - Ohmic [MeV];Events",800,-2,2),
      timestamp_difference("dt_ts","J1 O1 corrected timestamps;Junction - Ohmic [ns];Events",200,-100,100),
      cfd_difference("dt_cfd","J1 O1 with valid CFD;Junction - Ohmic [ns];Events",200,-100,100),
      outcome("status","Silicon reconstruction;Assignment status;Events with silicon",6,-0.5,5.5),
      energy("energy","Reconstructed silicon energy;Junction energy [MeV];Particles",1250,0,25),
      position(detail::make_annular_hist("position", "Reconstructed position (upstream view);x [mm];y [mm]",
                                         16, 16, true)),
      match_success("si_match_success", "Silicon matching success;;Built events with silicon [%]", 1, 0, 1),
      match_failure("si_match_failure", "Silicon matching failure;;Built events with silicon [%]", 1, 0, 1)
{
    for (auto* h : histograms()) h->SetDirectory(nullptr);
    for (auto* rate : {&match_success, &match_failure}) {
        rate->SetDirectory(nullptr);
        rate->SetMinimum(0.);
        rate->SetMaximum(100.);
        rate->SetOption("HIST TEXT");
        rate->SetStats(false);
    }
    match_success.GetXaxis()->SetBinLabel(1, "Unique assignment");
    match_failure.GetXaxis()->SetBinLabel(1, "No unique assignment");
    int bin = 1;
    for (auto label : {"Unmatched","Unique","Ambiguous","Unsupported sharing","Busy","Invalid"})
        outcome.GetXaxis()->SetBinLabel(bin++, label);
}

std::array<TH1*, 12> Reconstruction::histograms()
{
    return {&energy_11,&energy_21,&energy_12,&energy_22,&junction_fraction,&ohmic_fraction,
            &single_energy_difference,&timestamp_difference,&cfd_difference,&outcome,&energy,position.get()};
}

Result Reconstruction::analyze(const std::vector<Strip>& strips)
{
    Result result;
    auto finish = [&](Status status) {
        result.status = status;
        outcome.Fill(static_cast<int>(status));
        // Fill both profiles once per silicon event so their means are complementary percentages.
        const bool matched = status == Status::Unique;
        match_success.Fill(0.5, matched ? 100.0 : 0.0);
        match_failure.Fill(0.5, matched ? 0.0 : 100.0);
        return result;
    };
    if (strips.empty()) return result;
    if (strips.size() > max_strips) return finish(Status::Busy);

    std::vector<int> junction, ohmic;
    for (size_t i = 0; i < strips.size(); ++i) {
        const auto& s = strips[i];
        if (s.segment < 1 || s.segment > 5 || s.channel < 0 || s.channel >= 16 ||
            !std::isfinite(s.energy) || s.energy <= 0 || !std::isfinite(s.timestamp_ns))
            return finish(Status::Invalid);
        (s.segment == 5 ? ohmic : junction).push_back(i);
    }
    const auto jgroups = clusters(junction, strips);
    const auto ogroups = clusters(ohmic, strips);
    std::vector<Candidate> candidates;
    for (const auto& j : jgroups) {
        for (const auto& o : ogroups) {
            const int quadrant = strips[j.first].segment - 1;
            if (strips[o.first].channel / 4 != quadrant &&
                (!o.shared() || strips[o.second].channel / 4 != quadrant)) continue;
            const auto& jl = strips[leading(j,strips)];
            const auto& ol = strips[leading(o,strips)];
            const double de = j.energy - o.energy;
            const double dt = jl.timestamp_ns - ol.timestamp_ns;
            const bool cfd = std::isfinite(jl.timing_ns) && jl.timing_ns >= 0 &&
                             std::isfinite(ol.timing_ns) && ol.timing_ns >= 0;
            const double dt_fine = dt + (jl.timing_ns - ol.timing_ns);

            // Pure topology diagnostics are filled before timing and energy selection.
            if (junction.size() == (j.shared() ? 2u : 1u) && ohmic.size() == (o.shared() ? 2u : 1u)) {
                auto& correlation = j.shared() ? (o.shared() ? energy_22 : energy_21)
                                               : (o.shared() ? energy_12 : energy_11);
                correlation.Fill(o.energy,j.energy);
                if (j.shared() && !o.shared()) junction_fraction.Fill(strips[j.second].energy/j.energy,de);
                if (o.shared() && !j.shared()) ohmic_fraction.Fill(strips[o.second].energy/o.energy,de);
                if (!j.shared() && !o.shared()) {
                    single_energy_difference.Fill(de);
                    timestamp_difference.Fill(dt);
                    if (cfd) cfd_difference.Fill(dt_fine);
                }
            }
            if (j.shared() && std::abs(strips[j.first].timestamp_ns - strips[j.second].timestamp_ns)
                                  > junction_neighbor_time_ns) continue;
            if (!(cfd ? cfd_time_ns.contains(dt_fine) : timestamp_ns.contains(dt))) continue;
            if (o.shared()) {
                const double half_width = j.shared() ? j2_o2_half_width_mev : j1_o2_half_width_mev;
                if (std::abs(de) > half_width) continue;
            } else {
                const Gate& gate = j.shared() ? shared_junction_energy_mev : single_energy_mev;
                if (!gate.contains(de)) continue;
            }

            Mask mask = bit(j.first) | bit(o.first);
            if (j.shared()) mask |= bit(j.second);
            if (o.shared()) mask |= bit(o.second);
            const double pitch = (detail::outer_radius - detail::inner_radius) / 16;
            const double ring = strips[j.first].channel + (j.shared() ? 1.0 : 0.5);
            Particle particle{j.first,j.second,o.first,j.energy,detail::inner_radius + ring*pitch,
                              detail::sector_angle(strips[o.first].channel + 0.5,16)};
            // A possible Ohmic split can veto uniqueness but cannot yield a particle.
            candidates.push_back({mask,particle,!o.shared()});
        }
    }
    Search search{candidates};
    search.run(bit(strips.size()) - 1);
    if (search.busy) return finish(Status::Busy);
    if (search.solutions == 0) return finish(Status::Unmatched);
    if (search.solutions > 1) return finish(Status::Ambiguous);
    for (int id : search.solution)
        if (!candidates[id].validated) return finish(Status::UnsupportedSharing);
    for (int id : search.solution) {
        const auto& p = candidates[id].particle;
        result.particles.push_back(p);
        energy.Fill(p.energy_mev);
        const int sector = strips[p.ohmic].channel;
        const double weight = p.neighbor < 0 ? 1.0 : 0.5;
        detail::fill_annular_hit(*position, strips[p.junction].channel, sector, 16, 16, weight);
        if (p.neighbor >= 0) {
            detail::fill_annular_hit(*position, strips[p.neighbor].channel, sector, 16, 16, weight);
        }
    }
    return finish(Status::Unique);
}

} // namespace ana::si_reco
