#include "inc/silicon_hists.hpp"
#include "silicon_reconstruction.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>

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
    std::vector<Particle> particles;
};

struct Group {
    Mask hits = 0;
    double energy = 0;
    std::vector<Cluster> particles;
};

// Enumerate disjoint clusters. Each cluster represents one particle and has one or two adjacent strips.
std::vector<Group> groups(const std::vector<Cluster>& clusters, bool& limited)
{
    std::vector<Group> result;
    std::function<void(size_t, Group)> append = [&](size_t start, Group group) {
        if (limited) return;
        if (!group.particles.empty()) result.push_back(group);
        if (result.size() >= max_candidates_per_segment) { limited = true; return; }
        if (group.particles.size() == max_particles_per_segment) return;
        for (size_t i = start; i < clusters.size(); ++i) {
            const auto& cluster = clusters[i];
            Mask mask = bit(cluster.first);
            if (cluster.shared()) mask |= bit(cluster.second);
            if (group.hits & mask) continue;
            Group next = group;
            next.hits |= mask;
            next.energy += cluster.energy;
            next.particles.push_back(cluster);
            append(i + 1, std::move(next));
            if (limited) return;
        }
    };
    append(0, {});
    return result;
}

bool time_matches(const Group& j, const Group& o, const std::vector<Strip>& strips)
{
    for (const auto& cluster : j.particles) {
        if (cluster.shared() && std::abs(strips[cluster.first].timestamp_ns - strips[cluster.second].timestamp_ns)
                                > junction_neighbor_time_ns) return false;
    }
    for (const auto& jc : j.particles) for (const auto& oc : o.particles) {
        const auto& a = strips[leading(jc, strips)];
        const auto& b = strips[leading(oc, strips)];
        const double dt = a.timestamp_ns - b.timestamp_ns;
        const bool fine = std::isfinite(a.timing_ns) && a.timing_ns >= 0
                       && std::isfinite(b.timing_ns) && b.timing_ns >= 0;
        if (!(fine ? cfd_time_ns.contains(dt + a.timing_ns - b.timing_ns)
                   : timestamp_ns.contains(dt))) return false;
    }
    return true;
}

Particle make_particle(const Cluster& j, const Cluster& o, const std::vector<Strip>& strips,
                       bool junction_merged, bool ohmic_merged)
{
    const double pitch = (detail::outer_radius - detail::inner_radius) / 16;
    const double ring = strips[j.first].channel + (j.shared() ? 1.0 : 0.5);
    double sector = strips[o.first].channel + (o.shared() ? 1.0 : 0.5);
    if (sector >= 16) sector -= 16;
    Particle result{j.first, j.second, o.first, junction_merged ? o.energy : j.energy,
                    detail::inner_radius + ring * pitch, detail::sector_angle(sector, 16)};
    result.ohmic_neighbor = o.second;
    result.junction_merged = junction_merged;
    result.ohmic_merged = ohmic_merged;
    result.energy_from_ohmic = junction_merged;
    return result;
}

// Enumerate disjoint assignments covering all silicon strips; a second solution
// suffices to establish ambiguity. Never publish a partial search as unique.
struct Search {
    const std::vector<Candidate>& candidates;
    unsigned steps = 0, solutions = 0;
    bool busy = false;
    std::vector<int> path, solution;

    void run(Mask remaining, unsigned particle_count = 0)
    {
        if (busy || solutions >= 2 || particle_count > max_particles_per_segment) return;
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
            run(remaining ^ hits, particle_count + candidates[i].particles.size());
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
      energy("energy","Reconstructed silicon energy;Adopted particle energy [MeV];Particles",1250,0,25),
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
        const bool matched = status == Status::Unique;
        match_success.Fill(0.5, matched ? 100.0 : 0.0);
        match_failure.Fill(0.5, matched ? 0.0 : 100.0);
        return result;
    };
    if (strips.empty()) return result;
    if (strips.size() > max_strips) return finish(Status::Busy);
    for (const auto& strip : strips) {
        if (strip.segment < 1 || strip.segment > 5 || strip.channel < 0 || strip.channel >= 16
            || !std::isfinite(strip.energy) || strip.energy <= 0 || !std::isfinite(strip.timestamp_ns))
            return finish(Status::Invalid);
    }
    Status event_status = Status::Unique;
    for (int segment = 1; segment <= 4; ++segment) {
        std::vector<int> junction, ohmic;
        Mask all_hits = 0;
        for (size_t i = 0; i < strips.size(); ++i) {
            const auto& strip = strips[i];
            if (strip.segment == segment) junction.push_back(i);
            else if (strip.segment == 5 && strip.channel / 4 == segment - 1) ohmic.push_back(i);
            else continue;
            all_hits |= bit(i);
        }
        if (!all_hits) continue;
        bool limited = false;
        const auto jgroups = groups(clusters(junction, strips), limited);
        const auto ogroups = groups(clusters(ohmic, strips), limited);
        std::vector<Candidate> candidates;
        for (const auto& j : jgroups) {
            if (limited) break;
            for (const auto& o : ogroups) {
                // Separate particles on both faces are matched through independent candidates.
                if (j.particles.size() > 1 && o.particles.size() > 1) continue;
                const bool merged = j.particles.size() > 1 || o.particles.size() > 1;
                const auto& jc = j.particles.front();
                const auto& oc = o.particles.front();
                const double de = j.energy - o.energy;
                if (!merged) {
                    const double dt = strips[leading(jc, strips)].timestamp_ns - strips[leading(oc, strips)].timestamp_ns;
                    if (junction.size() == j.particles.size() + jc.shared()
                        && ohmic.size() == o.particles.size() + oc.shared()) {
                        auto& hist = jc.shared() ? (oc.shared() ? energy_22 : energy_21)
                                                : (oc.shared() ? energy_12 : energy_11);
                        hist.Fill(o.energy, j.energy);
                        if (jc.shared() && !oc.shared()) junction_fraction.Fill(strips[jc.second].energy/j.energy, de);
                        if (oc.shared() && !jc.shared()) ohmic_fraction.Fill(strips[oc.second].energy/o.energy, de);
                        if (!jc.shared() && !oc.shared()) {
                            single_energy_difference.Fill(de);
                            timestamp_difference.Fill(dt);
                            const auto& a = strips[jc.first]; const auto& b = strips[oc.first];
                            if (std::isfinite(a.timing_ns) && a.timing_ns >= 0 && std::isfinite(b.timing_ns) && b.timing_ns >= 0)
                                cfd_difference.Fill(dt + a.timing_ns - b.timing_ns);
                        }
                    }
                }
                bool energy_ok = false;
                if (merged) energy_ok = std::abs(de) <= merged_energy_half_width_mev;
                else if (oc.shared()) energy_ok = std::abs(de) <= (jc.shared() ? j2_o2_half_width_mev : j1_o2_half_width_mev);
                else energy_ok = (jc.shared() ? shared_junction_energy_mev : single_energy_mev).contains(de);
                if (!energy_ok || !time_matches(j, o, strips)) continue;
                Candidate candidate{j.hits | o.hits, {}};
                if (j.particles.size() > 1) {
                    for (const auto& part : j.particles)
                        candidate.particles.push_back(make_particle(part, oc, strips, false, true));
                } else if (o.particles.size() > 1) {
                    for (const auto& part : o.particles)
                        candidate.particles.push_back(make_particle(jc, part, strips, true, false));
                } else candidate.particles.push_back(make_particle(jc, oc, strips, false, false));
                candidates.push_back(std::move(candidate));
                if (candidates.size() >= max_candidates_per_segment) { limited = true; break; }
            }
        }
        Search search{candidates};
        if (!limited) search.run(all_hits);
        Status status = Status::Unique;
        if (limited || search.busy) status = Status::Busy;
        else if (search.solutions == 0) status = Status::Unmatched;
        else if (search.solutions > 1) status = Status::Ambiguous;
        result.segment_status[segment - 1] = status;
        if (status != Status::Unique) { event_status = status; continue; }
        for (int id : search.solution) for (const auto& particle : candidates[id].particles) {
            result.particles.push_back(particle);
            energy.Fill(particle.energy_mev);
            const std::array<int, 2> js{particle.junction, particle.neighbor};
            const std::array<int, 2> os{particle.ohmic, particle.ohmic_neighbor};
            const double weight = 1.0 / ((particle.neighbor < 0 ? 1 : 2) * (particle.ohmic_neighbor < 0 ? 1 : 2));
            for (int j : js) for (int o : os) {
                if (j >= 0 && o >= 0)
                    detail::fill_annular_hit(*position, strips[j].channel, strips[o].channel, 16, 16, weight);
            }
        }
    }
    return finish(event_status);
}

} // namespace ana::si_reco
