#include "inc/silicon_hists.hpp"
#include "silicon_reconstruction.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <utility>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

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
            if (!allow_charge_sharing || j <= i || !adjacent(strips[i], strips[j])) continue;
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

bool time_matches(const Group& j, const Group& o, const std::vector<Strip>& strips,
                  Gate fine_gate = cfd_time_ns)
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
        if (!(fine ? fine_gate.contains(dt + a.timing_ns - b.timing_ns)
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
                    detail::inner_radius + ring * pitch, silicon_coordinates::reflect_phi_rad(detail::sector_angle(sector, 16))};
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

// Fixed 1 MeV bins match the independent J1-O1 validation study.
struct FittedEnergyBin {
    bool valid = false;
    double mean_mev = 0;
    double sigma_mev = 0;
};

std::string calibration_fingerprint(const std::string& path)
{
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("Cannot open silicon calibration: " + path);
    std::uint64_t hash = 14695981039346656037ULL;
    for (char byte; input.get(byte);) {
        hash ^= static_cast<unsigned char>(byte);
        hash *= 1099511628211ULL;
    }
    std::ostringstream result;
    result << std::hex << hash;
    return result.str();
}

class SegmentPatternGate {
public:
    explicit SegmentPatternGate(const std::string& calibration_path)
    {
        std::ifstream input(segment_pattern_energy_model_file);
        if (!input) throw std::runtime_error("Cannot open segment-pattern energy gates: " + std::string(segment_pattern_energy_model_file));
        std::string expected_fingerprint;
        std::array<bool, 36> seen{};
        int valid_count = 0;
        for (std::string line; std::getline(input, line);) {
            if (line.empty()) continue;
            if (line.front() == '#') {
                std::istringstream metadata(line);
                std::string marker, key;
                metadata >> marker >> key;
                if (key == "calibration_fnv1a64") metadata >> expected_fingerprint;
                continue;
            }
            if (line.rfind("segment", 0) == 0) continue;
            int segment, junction_count, ohmic_count, valid;
            double mean, sigma;
            std::istringstream row(line);
            if (!(row >> segment >> junction_count >> ohmic_count >> valid >> mean >> sigma)
                || segment < 1 || segment > 4 || junction_count < 1 || junction_count > 3
                || ohmic_count < 1 || ohmic_count > 3 || (valid != 0 && valid != 1)
                || (valid && (!std::isfinite(mean) || !std::isfinite(sigma) || sigma <= 0)))
                throw std::runtime_error("Invalid segment-pattern energy gate: " + line);
            const int key = (segment - 1) * 9 + (junction_count - 1) * 3 + ohmic_count - 1;
            if (seen[key]) throw std::runtime_error("Duplicate segment-pattern gate");
            seen[key] = true;
            bins_[key] = {bool(valid), mean, sigma};
            valid_count += valid;
        }
        if (!valid_count || std::find(seen.begin(), seen.end(), false) != seen.end())
            throw std::runtime_error("Segment-pattern energy gate table is incomplete");
        if (expected_fingerprint != calibration_fingerprint(calibration_path))
            throw std::runtime_error("Segment-pattern gates do not match the silicon calibration; regenerate the gate table");
    }

    bool accepts(int segment, int junction_count, int ohmic_count, double difference,
                 bool allow_unmodeled_sector) const
    {
        if (segment < 1 || segment > 4 || junction_count < 1 || junction_count > 3 || ohmic_count < 1 || ohmic_count > 3)
            return allow_unmodeled_sector;
        const auto& bin = bins_[(segment - 1) * 9 + (junction_count - 1) * 3 + ohmic_count - 1];
        if (bin.valid) return std::abs(difference - bin.mean_mev) <= energy_sigma_multiplier * bin.sigma_mev;
        // Unfitted patterns cannot validate a candidate. A missing whole-sector model
        // adds no extra cut when independently calibrated subgroups cover the sector.
        return allow_unmodeled_sector;
    }

private:
    std::array<FittedEnergyBin, 36> bins_{};
};

class FittedSinglePairGate {
public:
    FittedSinglePairGate(const std::string& model_path, const std::string& calibration_path)
    {
        std::ifstream input(model_path);
        if (!input) throw std::runtime_error("Cannot open J1-O1 energy-gate model: " + model_path);
        std::string expected_fingerprint;
        int valid_bins = 0;
        std::array<std::array<bool, 25>, 256> seen{};
        for (std::string line; std::getline(input, line);) {
            if (line.empty()) continue;
            if (line.front() == '#') {
                std::istringstream metadata(line);
                std::string marker, key;
                metadata >> marker >> key;
                if (key == "calibration_fnv1a64") metadata >> expected_fingerprint;
                continue;
            }
            if (line.rfind("segment", 0) == 0) continue;
            int segment, junction_channel, ohmic_channel, low, high, valid;
            double training_count, mean, sigma;
            std::istringstream row(line);
            if (!(row >> segment >> junction_channel >> ohmic_channel >> low >> high
                      >> training_count >> valid >> mean >> sigma))
                throw std::runtime_error("Invalid J1-O1 model row: " + line);
            if (segment < 1 || segment > 4 || junction_channel < 0 || junction_channel > 15
                || ohmic_channel < 0 || ohmic_channel > 15 || ohmic_channel / 4 != segment - 1
                || low < 0 || high != low + 1 || high > 25 || (valid != 0 && valid != 1)
                || (valid && (!std::isfinite(mean) || !std::isfinite(sigma) || sigma <= 0)))
                throw std::runtime_error("Invalid J1-O1 model address or parameters: " + line);
            const int pair = ((segment - 1) * 16 + junction_channel) * 4 + ohmic_channel % 4;
            if (seen[pair][low]) throw std::runtime_error("Duplicate J1-O1 model bin");
            seen[pair][low] = true;
            bins_[pair][low] = {bool(valid), mean, sigma};
            valid_bins += valid;
        }
        if (!valid_bins) throw std::runtime_error("J1-O1 energy-gate model has no valid bins");
        if (expected_fingerprint.empty() || expected_fingerprint != calibration_fingerprint(calibration_path))
            throw std::runtime_error("J1-O1 energy-gate model does not match the silicon calibration. "
                                     "Regenerate the model or disable use_fitted_single_pair_gate in silicon_reconstruction.hpp");
    }

    bool accepts(const Strip& junction, const Strip& ohmic) const
    {
        const double difference = junction.energy - ohmic.energy;
        const double energy = (junction.energy + ohmic.energy) / 2;
        const bool cfd = std::isfinite(junction.timing_ns) && junction.timing_ns >= 0
                      && std::isfinite(ohmic.timing_ns) && ohmic.timing_ns >= 0;
        // The fit was validated only for CFD pairs in this energy/residual domain.
        if (!cfd || energy < 0 || energy >= 25 || std::abs(difference) >= 1)
            return single_energy_mev.contains(difference);
        const int pair = ((junction.segment - 1) * 16 + junction.channel) * 4 + ohmic.channel % 4;
        const auto& bin = bins_[pair][static_cast<int>(energy)];
        if (!bin.valid) return single_energy_mev.contains(difference);
        return std::abs(difference - bin.mean_mev) <= single_pair_sigma_multiplier * bin.sigma_mev;
    }

private:
    std::array<std::array<FittedEnergyBin, 25>, 256> bins_{};
};

} // namespace

ReconstructionOptions configured_options(const std::string& calibration_path, bool use_pattern_model)
{
    ReconstructionOptions options;
    if (use_pattern_model) {
        const auto model = std::make_shared<const SegmentPatternGate>(calibration_path);
        options.pattern_energy_match = [model](int segment, int nj, int no, double difference) {
            return model->accepts(segment, nj, no, difference, false);
        };
        options.sector_energy_match = [model](int segment, int nj, int no, double difference) {
            return model->accepts(segment, nj, no, difference, true);
        };
        return options;
    }
    if (!use_fitted_single_pair_gate) return options;
    const auto model = std::make_shared<const FittedSinglePairGate>(single_pair_energy_model_file, calibration_path);
    options.pair_cfd_time_ns = cfd_time_ns;
    options.single_pair_energy_match = [model](const Strip& junction, const Strip& ohmic) {
        return model->accepts(junction, ohmic);
    };
    return options;
}

Reconstruction::Reconstruction(ReconstructionOptions options)
    : options_(std::move(options)),
      energy_11("energy_j1_o1","J1 O1;Ohmic energy [MeV];Junction energy [MeV]",250,0,25,250,0,25),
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
      match_success("si_match_success", "Events with reconstructed silicon particles;;Built events [%]", 1, 0, 1),
      match_failure("si_match_failure", "Events without reconstructed silicon particles;;Built events [%]", 1, 0, 1)
{
    for (auto* h : histograms()) h->SetDirectory(nullptr);
    for (auto* rate : {&match_success, &match_failure}) {
        rate->SetDirectory(nullptr);
        rate->SetMinimum(0.);
        rate->SetMaximum(100.);
        rate->SetOption("HIST TEXT");
        rate->SetStats(false);
    }
    match_success.GetXaxis()->SetBinLabel(1, "At least one particle");
    match_failure.GetXaxis()->SetBinLabel(1, "No reconstructed particle");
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
        // Count an event once even if multiple particles or segments are reconstructed.
        const bool matched = !result.particles.empty();
        match_success.Fill(0.5, matched ? 100.0 : 0.0);
        match_failure.Fill(0.5, matched ? 0.0 : 100.0);
        return result;
    };
    if (strips.empty()) return finish(Status::Unmatched);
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
        if (options_.sector_energy_match && !junction.empty() && !ohmic.empty()) {
            double difference = 0;
            for (int index : junction) difference += strips[index].energy;
            for (int index : ohmic) difference -= strips[index].energy;
            if (!options_.sector_energy_match(segment, junction.size(), ohmic.size(), difference)) {
                result.segment_status[segment - 1] = Status::Unmatched;
                event_status = Status::Unmatched;
                continue;
            }
        }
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
                if (options_.pattern_energy_match) {
                    const int nj = __builtin_popcount(j.hits);
                    const int no = __builtin_popcount(o.hits);
                    energy_ok = options_.pattern_energy_match(segment, nj, no, de);
                }
                else if (merged && options_.merged_pair_energy_match) {
                    std::vector<int> junction_indices, ohmic_indices;
                    for (size_t index = 0; index < strips.size(); ++index) {
                        if (j.hits & bit(index)) junction_indices.push_back(index);
                        if (o.hits & bit(index)) ohmic_indices.push_back(index);
                    }
                    energy_ok = options_.merged_pair_energy_match(strips, junction_indices, ohmic_indices);
                }
                else if (merged) energy_ok = std::abs(de) <= merged_energy_half_width_mev;
                else if ((jc.shared() || oc.shared()) && options_.shared_pair_energy_match)
                    energy_ok = options_.shared_pair_energy_match(strips[jc.first], jc.shared() ? &strips[jc.second] : nullptr,
                                                                 strips[oc.first], oc.shared() ? &strips[oc.second] : nullptr);
                else if (oc.shared()) energy_ok = std::abs(de) <= (jc.shared() ? j2_o2_half_width_mev : j1_o2_half_width_mev);
                else if (!jc.shared() && options_.single_pair_energy_match)
                    energy_ok = options_.single_pair_energy_match(strips[jc.first], strips[oc.first]);
                else energy_ok = (jc.shared() ? shared_junction_energy_mev : single_energy_mev).contains(de);
                if (!energy_ok || !time_matches(j, o, strips, options_.pair_cfd_time_ns)) continue;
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
