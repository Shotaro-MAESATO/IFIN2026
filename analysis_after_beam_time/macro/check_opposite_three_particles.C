// .x macro/check_silicon_three_particles.C("rootfile/event0178.root")
// Diagnostic model: one particle may share charge across at most two adjacent strips per face.
// Merged pulses must satisfy the same timing cuts for every contributing J-O pair.
#include "../silicon_reconstruction.hpp"
#include <TFile.h>
#include <TTree.h>
#include <array>
#include <functional>
#include <fstream>
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>

namespace three_particle_check {
struct Candidate { unsigned mask; int particles; };
bool adjacent(const ana::si_reco::Strip& a,const ana::si_reco::Strip& b)
{
    const int gap=std::abs(a.channel-b.channel);
    return a.segment==b.segment && (gap==1 || (a.segment==5 && gap==15));
}
// All possible particle counts within a merged strip group. Two adjacent strips can share.
std::set<int> group_counts(const std::vector<int>& group,const std::vector<ana::si_reco::Strip>& hits)
{
    std::set<int> counts{static_cast<int>(group.size())};
    for(size_t a=0;a<group.size();++a)
        for(size_t b=a+1;b<group.size();++b)
            if(adjacent(hits[group[a]],hits[group[b]])) counts.insert(group.size()-1);
    return counts;
}
}
void check_opposite_three_particles(const char* input_file="rootfile/event0178.root")
{
    using namespace three_particle_check;
    TFile input(input_file);
    auto* tree=input.Get<TTree>("tree");
    if(!tree) throw std::runtime_error("Missing tree");
    std::vector<int> *seg=nullptr,*ch=nullptr;
    std::vector<double> *energy=nullptr,*ts=nullptr,*timing=nullptr;
    tree->SetBranchStatus("*",false);
    auto bind=[&](const char* name,auto* value){
        if(!tree->GetBranch(name)) throw std::runtime_error(name);
        tree->SetBranchStatus(name,true);tree->SetBranchAddress(name,value);
    };
    bind("seg_si",&seg);bind("ch_si",&ch);bind("energy_hard",&energy);
    bind("ts_corr_ns_si",&ts);bind("timing_ns_si",&timing);
    const std::array<std::pair<int,int>,5> patterns{{{3,3},{3,2},{2,3},{3,1},{1,3}}};
    struct Counts { Long64_t total=0, none=0, only_one=0, only_two=0, only_three=0, mixed=0, unique_three=0; };
    std::array<Counts,5> counts;
    Long64_t opposite[4][17][17]{};
    double opposite_energy[4]{};
    for(Long64_t entry=0;entry<tree->GetEntries();++entry){
        if(tree->GetEntry(entry)<=0)throw std::runtime_error("Read failure");
        for (int target_segment=1; target_segment<=4; ++target_segment) {
        std::vector<ana::si_reco::Strip> hits;
        std::vector<int> j,o;
        for(size_t h=0;h<seg->size();++h){
            if(seg->at(h)<1 || seg->at(h)>5 || !std::isfinite(energy->at(h)) || energy->at(h)<=0)continue;
            if (seg->at(h)==5 ? ch->at(h)/4!=target_segment-1 : seg->at(h)!=target_segment) continue;
            const int index=hits.size();
            hits.push_back({seg->at(h),ch->at(h),energy->at(h),ts->at(h),timing->at(h)});
            (seg->at(h)==5 ? o:j).push_back(index);
        }
        int pattern=-1;
        for(int p=0;p<5;++p)
            if(j.size()==patterns[p].first && o.size()==patterns[p].second)pattern=p;
        if(pattern<0)continue;
        // Restrict this study to a single Junction segment and its corresponding Ohmic quadrant.
        const int segment=hits[j[0]].segment;
        bool same_sector=true;
        for(int h:j)if(hits[h].segment!=segment)same_sector=false;
        for(int h:o)if(hits[h].channel/4!=segment-1)same_sector=false;
        if(!same_sector)continue;
        auto& stats=counts[pattern];++stats.total;
        std::vector<Candidate> candidates;
        for(unsigned jm=1;jm<(1u<<j.size());++jm){
            std::vector<int> jg;
            for(size_t k=0;k<j.size();++k)if(jm&(1u<<k))jg.push_back(j[k]);
            for(unsigned om=1;om<(1u<<o.size());++om){
                std::vector<int> og;
                for(size_t k=0;k<o.size();++k)if(om&(1u<<k))og.push_back(o[k]);
                std::set<int> particles;
                if(jg.size()==1)particles=group_counts(og,hits);
                else if(og.size()==1)particles=group_counts(jg,hits);
                else if(jg.size()==2 && og.size()==2 && adjacent(hits[jg[0]],hits[jg[1]])
                        && adjacent(hits[og[0]],hits[og[1]])) particles.insert(1);
                if(particles.empty())continue;
                bool time_ok=true;double ej=0,eo=0;unsigned mask=0;
                for(int h:jg){ej+=hits[h].energy;mask|=1u<<h;}
                for(int h:og){eo+=hits[h].energy;mask|=1u<<h;}
                for(int a:jg)for(int b:og){
                    const double dt=hits[a].timestamp_ns-hits[b].timestamp_ns;
                    const bool fine=std::isfinite(hits[a].timing_ns) && hits[a].timing_ns>=0
                        && std::isfinite(hits[b].timing_ns) && hits[b].timing_ns>=0;
                    const bool pass=fine ? ana::si_reco::cfd_time_ns.contains(dt+hits[a].timing_ns-hits[b].timing_ns)
                                         : ana::si_reco::timestamp_ns.contains(dt);
                    time_ok=time_ok && pass;
                }
                const bool single_pair=jg.size()==1 && og.size()==1;
                const bool energy_ok=single_pair ? ana::si_reco::single_energy_mev.contains(ej-eo)
                                                : std::abs(ej-eo)<=0.12;
                if(!time_ok || !energy_ok)continue;
                for(int n:particles)candidates.push_back({mask,n});
            }
        }
        std::array<int,4> solutions{};
        std::function<void(unsigned,int)> search=[&](unsigned remaining,int n){
            if(n>3)return;
            if(!remaining){++solutions[n];return;}
            const unsigned first=remaining & (0u-remaining);
            for(const auto& candidate:candidates)
                if((candidate.mask&first) && (candidate.mask&remaining)==candidate.mask)
                    search(remaining^candidate.mask,n+candidate.particles);
        };
        search((1u<<hits.size())-1,0);
        const int kinds=(solutions[1]>0)+(solutions[2]>0)+(solutions[3]>0);
        if(kinds==0)++stats.none;
        else if(kinds>1)++stats.mixed;
        else if(solutions[1])++stats.only_one;
        else if(solutions[2])++stats.only_two;
        else {
            ++stats.only_three;
            if(solutions[3]==1) {
                ++stats.unique_three;
                const int other=(target_segment+1)%4+1;
                int nj=0,no=0;double sum=0;
                for(size_t h=0;h<seg->size();++h) {
                    if(!std::isfinite(energy->at(h)) || energy->at(h)<=0)continue;
                    if(seg->at(h)==other){++nj;sum+=energy->at(h);}
                    if(seg->at(h)==5 && ch->at(h)/4==other-1)++no;
                }
                ++opposite[target_segment-1][std::min(nj,16)][std::min(no,16)];
                opposite_energy[target_segment-1]+=sum;
            }
        }
        }
    }
    const std::filesystem::path source(input_file);
    const auto path=source.parent_path()/(source.stem().string()+"_opposite_three_particles.txt");
    std::ofstream output(path);
    output << "Same Junction segment and matching Ohmic quadrant, all positive finite hits.\n"
           << "Sharing at most 2 adjacent strips per particle per face. At most 3 particles.\n"
           << "Energy +/-0.09 MeV for J1O1, +/-0.12 for sums; all pairwise existing timing cuts.\n"
           << "J O total no_solution only1 only2 only3 mixed_particle_counts unique3_assignment\n";
    for(int p=0;p<5;++p){auto& s=counts[p];output<<patterns[p].first<<' '<<patterns[p].second<<' '
        <<s.total<<' '<<s.none<<' '<<s.only_one<<' '<<s.only_two<<' '<<s.only_three<<' '<<s.mixed<<' '<<s.unique_three<<'\n';}
    output << "\nOpposite-sector study; selection is per segment, allowing hits in other segments.\n";
    for(int segment=1;segment<=4;++segment) {
        Long64_t total=0,with_j=0,with_o=0,with_both=0;
        for(int nj=0;nj<=16;++nj)for(int no=0;no<=16;++no) {
            const auto n=opposite[segment-1][nj][no];
            total+=n;if(nj)with_j+=n;if(no)with_o+=n;if(nj && no)with_both+=n;
            if(n)output << "SOURCE " << segment << " opposite_J=" << nj << " opposite_O=" << no << " events=" << n << '\n';
        }
        output << "SUMMARY source=" << segment << " opposite=" << (segment+1)%4+1
               << " triple_events=" << total << " J_present=" << with_j << " O_present=" << with_o
               << " both_present=" << with_both << " J_energy_sum_MeV=" << opposite_energy[segment-1] << '\n';
    }
    output.close();std::ifstream report(path);std::cout<<report.rdbuf();
}
