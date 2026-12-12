// .x macro/breakdown_reconstruction_failures.C("rootfile/event0178.root")
// Diagnose events with no accepted particles and no ambiguous segment.
// Relax energy and timing separately using the production candidate and search types.
#include "../silicon_reconstruction.cpp"
#include <TFile.h>
#include <TTree.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>

namespace reconstruction_failure_check {
using namespace ana::si_reco;

bool energy_matches(const Group& j, const Group& o)
{
    const auto& jc = j.particles.front();
    const auto& oc = o.particles.front();
    const double residual = j.energy - o.energy;
    if (j.particles.size() > 1 || o.particles.size() > 1)
        return std::abs(residual) <= merged_energy_half_width_mev;
    if (oc.shared())
        return std::abs(residual) <= (jc.shared() ? j2_o2_half_width_mev : j1_o2_half_width_mev);
    return (jc.shared() ? shared_junction_energy_mev : single_energy_mev).contains(residual);
}

// Four existence tests: topology only, energy only, timing only, both cuts.
std::array<bool, 4> possible_assignments(const std::vector<ana::si_reco::Strip>& hits, bool& limited)
{
    std::vector<int> junction, ohmic;
    for (size_t i = 0; i < hits.size(); ++i)
        (hits[i].segment == 5 ? ohmic : junction).push_back(i);
    const auto jgroups = groups(clusters(junction, hits), limited);
    const auto ogroups = groups(clusters(ohmic, hits), limited);
    std::array<std::vector<Candidate>, 4> candidates;
    for (const auto& j : jgroups) {
        if (limited) break;
        for (const auto& o : ogroups) {
            if (j.particles.size() > 1 && o.particles.size() > 1) continue;
            const bool energy_ok = energy_matches(j, o);
            const bool timing_ok = time_matches(j, o, hits);
            Candidate candidate{j.hits | o.hits, {}};
            candidate.particles.resize(std::max(j.particles.size(), o.particles.size()));
            candidates[0].push_back(candidate);
            if (energy_ok) candidates[1].push_back(candidate);
            if (timing_ok) candidates[2].push_back(candidate);
            if (energy_ok && timing_ok) candidates[3].push_back(candidate);
            if (candidates[0].size() >= max_candidates_per_segment) { limited = true; break; }
        }
    }
    std::array<bool, 4> possible{};
    if (limited) return possible;
    for (int mode = 0; mode < 4; ++mode) {
        Search search{candidates[mode]};
        search.run((1u << hits.size()) - 1);
        if (search.busy) limited = true;
        possible[mode] = search.solutions > 0;
    }
    return possible;
}
}

void breakdown_reconstruction_failures(const char* input_file = "rootfile/event0178.root")
{
    using namespace reconstruction_failure_check;
    TFile file(input_file);
    auto* tree = file.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Missing input tree");
    std::vector<int> *seg = nullptr, *ch = nullptr, *status = nullptr;
    std::vector<double> *energy = nullptr, *ts = nullptr, *timing = nullptr, *reco = nullptr;
    tree->SetBranchStatus("*", false);
    auto bind = [&](const char* name, auto* value) {
        if (!tree->GetBranch(name)) throw std::runtime_error(name);
        tree->SetBranchStatus(name, true);
        if (tree->SetBranchAddress(name, value) < 0) throw std::runtime_error(name);
    };
    bind("seg_si", &seg); bind("ch_si", &ch); bind("energy_hard", &energy);
    bind("ts_corr_ns_si", &ts); bind("timing_ns_si", &timing);
    bind("reco_energy_mev_si", &reco); bind("reco_status_by_segment_si", &status);
    std::map<std::string, Long64_t> counts;
    Long64_t targets = 0;
    for (Long64_t row = 0; row < tree->GetEntries(); ++row) {
        if (tree->GetEntry(row) <= 0) throw std::runtime_error("Read failure");
        if (!reco->empty()) continue;
        bool ambiguous = false;
        for (int code : *status) if (code == static_cast<int>(Status::Ambiguous)) ambiguous = true;
        if (ambiguous) continue;
        ++targets;
        std::array<bool, 4> possible{};
        bool both_faces_present = false, limited = false, invalid = false;
        for (int sector = 1; sector <= 4; ++sector) {
            std::vector<ana::si_reco::Strip> hits;
            int nj = 0, no = 0;
            for (size_t h = 0; h < seg->size(); ++h) {
                if (seg->at(h) != sector && !(seg->at(h) == 5 && ch->at(h) / 4 == sector - 1)) continue;
                if (!std::isfinite(energy->at(h)) || energy->at(h) <= 0 || !std::isfinite(ts->at(h))) {
                    invalid = true; continue;
                }
                hits.push_back({seg->at(h), ch->at(h), energy->at(h), ts->at(h), timing->at(h)});
                if (seg->at(h) == 5) ++no; else ++nj;
            }
            if (!nj || !no) continue;
            both_faces_present = true;
            if (hits.size() > max_strips) { limited = true; continue; }
            const auto passes = possible_assignments(hits, limited);
            for (int mode = 0; mode < 4; ++mode) possible[mode] = possible[mode] || passes[mode];
        }
        if (invalid) ++counts["invalid_input"];
        else if (limited) ++counts["diagnostic_search_limit"];
        else if (possible[3]) throw std::runtime_error("A failed event has a valid production assignment");
        else if (!both_faces_present) ++counts["no_sector_with_both_faces"];
        else if (!possible[0]) ++counts["unsupported_topology"];
        else if (!possible[1] && possible[2]) ++counts["energy_only_failure"];
        else if (possible[1] && !possible[2]) ++counts["timing_only_failure"];
        else if (!possible[1] && !possible[2]) ++counts["energy_and_timing_failure"];
        else ++counts["energy_and_timing_incompatible_assignments"];
    }
    const std::filesystem::path source(input_file);
    const auto output_path = source.parent_path() / (source.stem().string() + "_failure_breakdown.txt");
    std::ofstream output(output_path);
    output << "No reconstructed particles and no ambiguous segment: " << targets << '\n';
    output << "Existence tests over complete per-segment assignments; max 3 particles; sharing up to 2 adjacent strips.\n";
    Long64_t sum = 0;
    for (const auto& [name, count] : counts) {
        output << name << ' ' << count << ' ' << 100.0 * count / targets << "%\n";
        sum += count;
    }
    if (sum != targets) throw std::runtime_error("Failure counts do not sum to target count");
    output.close();
    std::ifstream report(output_path); std::cout << report.rdbuf();
}
