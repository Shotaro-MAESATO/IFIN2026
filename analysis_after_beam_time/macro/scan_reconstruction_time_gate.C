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

namespace reconstruction_time_scan {
using namespace ana::si_reco;
double half_width_ns = 0;
int joint_solutions = 0;
bool scan_time_matches(const Group& j, const Group& o, const std::vector<ana::si_reco::Strip>& hits)
{
    if (half_width_ns == 0) return time_matches(j, o, hits);
    for (const auto& cluster : j.particles)
        if (cluster.shared() && std::abs(hits[cluster.first].timestamp_ns-hits[cluster.second].timestamp_ns)
                                > junction_neighbor_time_ns) return false;
    for (const auto& jc : j.particles) for (const auto& oc : o.particles) {
        const auto& a=hits[leading(jc,hits)];const auto& b=hits[leading(oc,hits)];
        double dt=a.timestamp_ns-b.timestamp_ns;
        if(std::isfinite(a.timing_ns) && a.timing_ns>=0 && std::isfinite(b.timing_ns) && b.timing_ns>=0)
            dt+=a.timing_ns-b.timing_ns;
        if(std::abs(dt)>half_width_ns)return false;
    }
    return true;
}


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
            const bool timing_ok = scan_time_matches(j, o, hits);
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
        if(mode==3)joint_solutions=search.solutions;
    }
    return possible;
}
}

void scan_reconstruction_time_gate(const char* input_file = "rootfile/event0178.root")
{
    using namespace reconstruction_time_scan;
    TFile file(input_file);auto* tree=file.Get<TTree>("tree");
    if(!tree)throw std::runtime_error("Missing tree");
    std::vector<int> *seg=nullptr,*ch=nullptr;
    std::vector<double> *e=nullptr,*ts=nullptr,*timing=nullptr,*reco=nullptr;
    tree->SetBranchStatus("*",false);
    auto bind=[&](const char* n,auto* value){tree->SetBranchStatus(n,true);tree->SetBranchAddress(n,value);};
    bind("seg_si",&seg);bind("ch_si",&ch);bind("energy_hard",&e);
    bind("ts_corr_ns_si",&ts);bind("timing_ns_si",&timing);bind("reco_energy_mev_si",&reco);
    const std::array<double,6> widths{0,20,30,50,75,100};
    Long64_t accepted[6]{},gained[6]{},lost[6]{},ambiguous_only[6]{};
    for(Long64_t row=0;row<tree->GetEntries();++row){
        if(tree->GetEntry(row)<=0)throw std::runtime_error("Read failure");
        std::array<bool,6> any_unique{},any_ambiguous{};
        for(int sector=1;sector<=4;++sector){
            std::vector<ana::si_reco::Strip> hits;int nj=0,no=0;
            for(size_t h=0;h<seg->size();++h){
                if(seg->at(h)!=sector && !(seg->at(h)==5 && ch->at(h)/4==sector-1))continue;
                if(!std::isfinite(e->at(h)) || e->at(h)<=0 || !std::isfinite(ts->at(h)))continue;
                hits.push_back({seg->at(h),ch->at(h),e->at(h),ts->at(h),timing->at(h)});
                if(seg->at(h)==5)++no;else ++nj;
            }
            if(!nj || !no || hits.size()>max_strips)continue;
            bool limited=false;half_width_ns=0;
            const auto baseline=possible_assignments(hits,limited);
            if(limited)throw std::runtime_error("Diagnostic search limit");
            any_unique[0]=any_unique[0] || joint_solutions==1;
            any_ambiguous[0]=any_ambiguous[0] || joint_solutions>1;
            if(!baseline[1])continue;
            for(int w=1;w<6;++w){
                half_width_ns=widths[w];limited=false;
                possible_assignments(hits,limited);
                if(limited)throw std::runtime_error("Diagnostic search limit");
                any_unique[w]=any_unique[w] || joint_solutions==1;
                any_ambiguous[w]=any_ambiguous[w] || joint_solutions>1;
            }
        }
        const bool original=!reco->empty();
        if(original!=any_unique[0])throw std::runtime_error("Baseline mismatch");
        for(int w=0;w<6;++w){
            accepted[w]+=any_unique[w];gained[w]+=any_unique[w] && !original;
            lost[w]+=!any_unique[w] && original;
            ambiguous_only[w]+=!any_unique[w] && any_ambiguous[w];
        }
    }
    const std::filesystem::path source(input_file);
    const auto path=source.parent_path()/(source.stem().string()+"_reconstruction_time_scan.txt");
    std::ofstream out(path);
    out<<"Events "<<tree->GetEntries()<<". Existing energy gates and Junction neighbor limit 32 ns retained.\n"
       <<"half_width_ns accepted_events gained_events lost_events ambiguous_without_unique success_percent\n";
    for(int w=0;w<6;++w)out<<widths[w]<<' '<<accepted[w]<<' '<<gained[w]<<' '<<lost[w]<<' '
        <<ambiguous_only[w]<<' '<<100.0*accepted[w]/tree->GetEntries()<<'\n';
    out.close();std::ifstream report(path);std::cout<<report.rdbuf();
}
