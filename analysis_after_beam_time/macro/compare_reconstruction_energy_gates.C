// Run from analysis_after_beam_time with ROOT ACLiC.
// Compare 3/4-sigma J1-O1 candidate gates using the production exact-cover search.
// Use odd source entries only: the models were fitted to even source entries.
// Requires rootfile/event0307_energy_gate_models.tsv from study_junction_ohmic_energy_gate.C.
#include "../silicon_reconstruction.cpp"
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TLegend.h>
#include <TTree.h>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>

namespace jo_reconstruction_comparison {
void plot_changes();
using namespace ana::si_reco;
struct Model {
    bool valid = false;
    double mean = 0;
    double sigma = 0;
};
using Models = std::array<std::array<Model,25>,256>;
struct CandidateCounts {
    Long64_t modeled = 0;
    Long64_t accepted = 0;
    Long64_t no_cfd = 0;
    Long64_t missing_model = 0;
    Long64_t outside_domain = 0;
};
struct Statistics {
    Long64_t events_with_particles = 0;
    Long64_t events_with_ambiguity = 0;
    Long64_t particles = 0;
    std::array<std::array<Long64_t,6>,4> status{};
    std::array<Long64_t,4> segment_particles{};
};
Models load_models()
{
    Models models;
    std::ifstream input("rootfile/event0307_energy_gate_models.tsv");
    if (!input) throw std::runtime_error("Missing energy models");
    std::string line;
    std::getline(input,line);
    while (std::getline(input,line)) {
        std::istringstream row(line);
        int segment,jch,och,low,high,valid;
        double count,mean,sigma;
        if (!(row>>segment>>jch>>och>>low>>high>>count>>valid>>mean>>sigma))
            throw std::runtime_error("Invalid model row");
        if (segment<1 || segment>4 || jch<0 || jch>15 || och/4!=segment-1 || low<0 || low>=25)
            throw std::runtime_error("Invalid model address");
        models[((segment-1)*16+jch)*4+och%4][low]={bool(valid),mean,sigma};
    }
    return models;
}
bool matches(const ana::si_reco::Strip& j,const ana::si_reco::Strip& o,const Models& models,double multiplier,CandidateCounts& counts)
{
    const double difference=j.energy-o.energy;
    const bool fine=std::isfinite(j.timing_ns) && j.timing_ns>=0
                 && std::isfinite(o.timing_ns) && o.timing_ns>=0;
    if (!fine) {
        ++counts.no_cfd;
        return single_energy_mev.contains(difference);
    }
    const double energy=(j.energy+o.energy)/2;
    if (energy<0 || energy>=25 || std::abs(difference)>=1) {
        ++counts.outside_domain;
        return single_energy_mev.contains(difference);
    }
    const int pair=((j.segment-1)*16+j.channel)*4+o.channel%4;
    const auto& model=models.at(pair).at(int(energy));
    if (!model.valid) {
        ++counts.missing_model;
        return single_energy_mev.contains(difference);
    }
    ++counts.modeled;
    const bool pass=std::abs(difference-model.mean)<=multiplier*model.sigma;
    counts.accepted+=pass;
    return pass;
}
void accumulate(const Result& result,const std::vector<ana::si_reco::Strip>& hits,Statistics& stats)
{
    stats.events_with_particles+=!result.particles.empty();
    stats.particles+=result.particles.size();
    bool ambiguous=false;
    std::array<bool,4> occupied{};
    for (const auto& hit:hits) {
        if (hit.segment>=1 && hit.segment<=4) occupied[hit.segment-1]=true;
        if (hit.segment==5 && hit.channel>=0 && hit.channel<16) occupied[hit.channel/4]=true;
    }
    // Invalid/Busy can be returned before per-segment status assignment.
    for (int s=0;s<4;++s) {
        if (!occupied[s]) continue;
        const auto status=result.status==Status::Invalid || hits.size()>max_strips
            ? result.status : result.segment_status[s];
        ++stats.status[s][static_cast<int>(status)];
        ambiguous|=status==Status::Ambiguous;
    }
    stats.events_with_ambiguity+=ambiguous;
    for (const auto& particle:result.particles) ++stats.segment_particles[hits[particle.junction].segment-1];
}
}

void compare_reconstruction_energy_gates(
    const char* input_path="../analysis/rootfile/event0307.root",Long64_t maximum_source_entries=0)
{
    using namespace jo_reconstruction_comparison;
    const auto models=load_models();
    std::array<CandidateCounts,2> candidate_counts;
    std::array<std::unique_ptr<Reconstruction>,2> analyzers;
    for (int mode=0;mode<2;++mode) {
        ReconstructionOptions options;
        options.pair_cfd_time_ns={-8,8};
        options.single_pair_energy_match=[&,mode](const ana::si_reco::Strip& j,const ana::si_reco::Strip& o) {
            return matches(j,o,models,mode==0?3.:4.,candidate_counts[mode]);
        };
        analyzers[mode]=std::make_unique<Reconstruction>(options);
    }
    TFile input(input_path);
    auto* tree=input.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Missing tree");
    std::vector<int> *segments=nullptr,*channels=nullptr;
    std::vector<double> *energies=nullptr,*timestamps=nullptr,*timings=nullptr;
    tree->SetBranchStatus("*",false);
    auto bind=[&](const char* name,auto* address) {
        if (!tree->GetBranch(name)) throw std::runtime_error(name);
        tree->SetBranchStatus(name,true);
        tree->SetBranchAddress(name,address);
    };
    bind("seg_si",&segments);
    bind("ch_si",&channels);
    bind("energy_hard",&energies);
    bind("ts_corr_ns_si",&timestamps);
    bind("timing_ns_si",&timings);
    std::array<Statistics,2> statistics;
    Long64_t evaluated=0,gained_events=0,lost_events=0,new_ambiguous_events=0,resolved_ambiguous_events=0;
    Long64_t particle_gained_in_both=0,particle_lost_in_both=0;
    Long64_t topology_11_events=0,topology_11_gained=0,topology_multi_events=0;
    std::array<std::array<std::array<Long64_t,6>,6>,4> transitions{};
    std::vector<ana::si_reco::Strip> hits;
    const auto entries=maximum_source_entries>0 ? std::min(maximum_source_entries,tree->GetEntries()) : tree->GetEntries();
    for (Long64_t entry=1;entry<entries;entry+=2) {
        if (evaluated%2500000==0) std::cout<<"Evaluating odd entry "<<entry<<'/'<<entries<<std::endl;
        if (tree->GetEntry(entry)<=0) throw std::runtime_error("Read failure");
        const auto size=segments->size();
        if (channels->size()!=size || energies->size()!=size || timestamps->size()!=size || timings->size()!=size)
            throw std::runtime_error("Inconsistent hit vector sizes");
        hits.clear();
        int jcount=0,ocount=0;
        std::array<bool,4> occupied{};
        for (size_t hit=0;hit<size;++hit) {
            hits.push_back({segments->at(hit),channels->at(hit),energies->at(hit),timestamps->at(hit),timings->at(hit)});
            const auto& strip=hits.back();
            if (strip.segment>=1 && strip.segment<=4) {++jcount;occupied[strip.segment-1]=true;}
            if (strip.segment==5 && strip.channel>=0 && strip.channel<16) {++ocount;occupied[strip.channel/4]=true;}
        }
        std::array<Result,2> results;
        std::array<bool,2> ambiguous{};
        for (int mode=0;mode<2;++mode) {
            results[mode]=analyzers[mode]->analyze(hits);
            accumulate(results[mode],hits,statistics[mode]);
            for (auto status:results[mode].segment_status) ambiguous[mode]|=status==Status::Ambiguous;
        }
        const bool passed_three=!results[0].particles.empty();
        const bool passed_four=!results[1].particles.empty();
        gained_events+=!passed_three && passed_four;
        lost_events+=passed_three && !passed_four;
        new_ambiguous_events+=!ambiguous[0] && ambiguous[1];
        resolved_ambiguous_events+=ambiguous[0] && !ambiguous[1];
        if (passed_three && passed_four) {
            const auto difference=static_cast<Long64_t>(results[1].particles.size())-static_cast<Long64_t>(results[0].particles.size());
            if (difference>0) particle_gained_in_both+=difference;
            if (difference<0) particle_lost_in_both-=difference;
        }
        if (jcount==1 && ocount==1) {
            ++topology_11_events;
            topology_11_gained+=!passed_three && passed_four;
        } else if (jcount>0 && ocount>0) ++topology_multi_events;
        for (int s=0;s<4;++s) {
            if (!occupied[s]) continue;
            std::array<Status,2> status;
            for (int mode=0;mode<2;++mode) status[mode]=results[mode].status==Status::Invalid || size>max_strips
                ? results[mode].status : results[mode].segment_status[s];
            ++transitions[s][static_cast<int>(status[0])][static_cast<int>(status[1])];
            if (status[0]==Status::Ambiguous && status[1]==Status::Unique)
                throw std::runtime_error("Non-nested reconstruction results");
        }
        ++evaluated;
    }
    if (statistics[1].events_with_particles-statistics[0].events_with_particles != gained_events-lost_events)
        throw std::runtime_error("Reconstructed event transitions do not balance");
    for (int s=0;s<4;++s) for (int before=0;before<6;++before) {
        Long64_t total=0;
        for (int after=0;after<6;++after) total+=transitions[s][before][after];
        if (total!=statistics[0].status[s][before]) throw std::runtime_error("Segment transitions do not balance");
    }
    std::ofstream report("rootfile/event0307_reconstruction_gate_comparison.txt");
    report<<std::setprecision(12)
        <<"Source "<<input_path<<"\nOnly odd source entries, independent of even-entry energy-model training.\n"
        <<"J1-O1 candidate CFD gate [-8,8] ns; unavailable CFD/model/domain uses legacy energy gate.\n"
        <<"Sharing/merged-candidate energy/time gates remain unchanged. No alpha/kinema/dead-channel cuts.\n"
        <<"Evaluated events "<<evaluated<<"\nGlobal J1 O1 events "<<topology_11_events<<"\nOther topologies with both faces "<<topology_multi_events
        <<"\nEvents newly reconstructed at 4sigma "<<gained_events<<"\nEvents losing all particles at 4sigma "<<lost_events
        <<"\nEvents newly containing an ambiguous segment "<<new_ambiguous_events
        <<"\nEvents losing all ambiguous segments "<<resolved_ambiguous_events
        <<"\nAdditional particles within events reconstructed in both "<<particle_gained_in_both
        <<"\nLost particles within events reconstructed in both "<<particle_lost_in_both
        <<"\nGlobal J1 O1 newly reconstructed at 4sigma "<<topology_11_gained<<'\n';
    for (int mode=0;mode<2;++mode) {
        const auto& stats=statistics[mode];
        const auto& count=candidate_counts[mode];
        report<<"Mode "<<mode+3<<"sigma: reconstructed_events "<<stats.events_with_particles
            <<" particles "<<stats.particles<<" events_with_ambiguity "<<stats.events_with_ambiguity
            <<" modeled_candidates "<<count.modeled<<" energy_accepted_candidates "<<count.accepted
            <<" fallback_no_cfd "<<count.no_cfd<<" fallback_missing_model "<<count.missing_model
            <<" fallback_outside_domain "<<count.outside_domain<<'\n';
        for (int s=0;s<4;++s) {
            report<<"Segment "<<s+1<<" mode "<<mode+3<<" particles "<<stats.segment_particles[s]<<" statuses";
            for (auto count:stats.status[s]) report<<' '<<count;
            report<<'\n';
        }
    }
    std::ofstream transition_report("rootfile/event0307_reconstruction_gate_transitions.tsv");
    transition_report<<"segment\tstatus_3sigma\tstatus_4sigma\tcount\n";
    for (int s=0;s<4;++s) for (int before=0;before<6;++before) for (int after=0;after<6;++after)
        transition_report<<s+1<<'\t'<<before<<'\t'<<after<<'\t'<<transitions[s][before][after]<<'\n';
    TFile output("rootfile/event0307_reconstruction_gate_comparison.root","RECREATE");
    TNamed definition("selection","Odd source entries; same production reconstruction; only single-strip candidate gate changed; no new reconstructed event tree.");
    definition.Write();
    for (int s=0;s<4;++s) {
        TH2D hist(Form("h_transition_seg%d",s+1),Form("Seg%d reconstruction;3 sigma status;4 sigma status",s+1),6,-.5,5.5,6,-.5,5.5);
        const char* names[]{"Unmatched","Unique","Ambiguous","Unsupported","Busy","Invalid"};
        for (int code=0;code<6;++code) {
            hist.GetXaxis()->SetBinLabel(code+1,names[code]);
            hist.GetYaxis()->SetBinLabel(code+1,names[code]);
        }
        for (int before=0;before<6;++before) for (int after=0;after<6;++after)
            hist.SetBinContent(before+1,after+1,transitions[s][before][after]);
        hist.Write();
    }
    report.close();
    output.Close();
    plot_changes();
    std::ifstream printed("rootfile/event0307_reconstruction_gate_comparison.txt");
    std::cout<<printed.rdbuf();
}

void jo_reconstruction_comparison::plot_changes()
{
 TFile file("rootfile/event0307_reconstruction_gate_comparison.root");
 const char* names[]{"Unmatched to Unique","Unique to Ambiguous","Unmatched to Ambiguous"};
 const int from[]{0,1,0};
 const int to[]{1,2,2};
 const int colors[]{kAzure+1,kRed-4,kOrange+1};
 std::array<std::unique_ptr<TH1D>,3> counts;
 double maximum=0;
 for(int kind=0;kind<3;++kind){
  counts[kind]=std::make_unique<TH1D>(Form("h_reco_change_%d",kind),"event0307: changes from 3 to 4 sigma;Junction segment;Segment assignments",4,.5,4.5);
  counts[kind]->SetDirectory(nullptr);
  counts[kind]->SetStats(false);
  counts[kind]->SetFillColor(colors[kind]);
  counts[kind]->SetLineColor(colors[kind]);
  counts[kind]->SetBarWidth(.24);
  counts[kind]->SetBarOffset(.1+.26*kind);
  for(int s=1;s<=4;++s){
   auto*h=file.Get<TH2>(Form("h_transition_seg%d",s));
   const double n=h->GetBinContent(from[kind]+1,to[kind]+1);
   counts[kind]->SetBinContent(s,n);
   counts[kind]->GetXaxis()->SetBinLabel(s,Form("Seg%d",s));
   maximum=std::max(maximum,n);
  }
 }
 TCanvas canvas("c_reco_gate_changes","Energy gate comparison",1000,700);
 canvas.SetLeftMargin(.14);
 canvas.SetTopMargin(.22);
 canvas.SetLogy();
 canvas.SetGridy();
 counts[0]->SetMinimum(.5);
 counts[0]->SetMaximum(maximum*8);
 for(int kind=0;kind<3;++kind) counts[kind]->Draw(kind==0?"BAR":"BAR SAME");
 TLegend legend(.45,.80,.9,.94);
 for(int kind=0;kind<3;++kind)legend.AddEntry(counts[kind].get(),names[kind],"f");
 legend.Draw();
 canvas.SaveAs("output/figures/event0307_reconstruction_3sigma_vs_4sigma.png");
}
