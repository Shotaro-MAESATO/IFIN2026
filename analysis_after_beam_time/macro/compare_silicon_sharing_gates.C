// Requires study_silicon_sharing_gates.C outputs. No raw-data rescan is needed.
// Compare the legacy sharing gate with energy/fraction-dependent 3/4-sigma gates.
#include "../silicon_reconstruction.cpp"
#include "../analysis_config.hpp"
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TTree.h>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace sharing_reconstruction_comparison {
namespace reco=ana::si_reco;
using SiliconStrip=reco::Strip;
struct Bin { bool valid=false;double mean=0,sigma=0; };
struct Book { std::array<std::array<std::array<std::array<Bin,6>,25>,256>,2> bins; };
struct Counts { Long64_t modeled=0,passed=0,fallback=0,fraction_used=0; };
struct Statistics {
    Long64_t events=0,particles=0,ambiguous=0,gained=0,lost=0,new_ambiguous=0;
};
std::shared_ptr<Book> load()
{
    auto book=std::make_shared<Book>();
    std::ifstream input("rootfile/event0307_sharing_gate_models.tsv");
    if(!input) throw std::runtime_error("Missing sharing models");
    std::string line;std::getline(input,line);
    while(std::getline(input,line)){
        int p,s,j,o,e,f,valid;double n,mean,sigma;
        std::istringstream row(line);
        if(!(row>>p>>s>>j>>o>>e>>f>>n>>valid>>mean>>sigma)) throw std::runtime_error("Invalid sharing model row");
        if(p<0 || p>1 || s<1 || s>4 || j<0 || j>15 || o/4!=s-1 || e<0 || e>24 || f< -1 || f>4)
            throw std::runtime_error("Invalid sharing model address");
        const int pair=((s-1)*16+j)*4+o%4;
        book->bins[p][pair][e][f+1]={bool(valid),mean,sigma};
    }
    return book;
}
bool accepts(const SiliconStrip& j,const SiliconStrip* j2,const SiliconStrip& o,const SiliconStrip* o2,
             const Book& book,bool use_fraction,double multiplier,Counts& counts)
{
    const double ej=j.energy+(j2?j2->energy:0),eo=o.energy+(o2?o2->energy:0);
    const double de=ej-eo;
    auto fallback=[&](){
        ++counts.fallback;
        if(j2 && !o2) return reco::shared_junction_energy_mev.contains(de);
        return std::abs(de)<=(j2?reco::j2_o2_half_width_mev:reco::j1_o2_half_width_mev);
    };
    if(bool(j2)==bool(o2)) return fallback(); // J2-O2 is not fitted in this first study.
    const auto& jl=j2 && j2->energy>j.energy?*j2:j;
    const auto& ol=o2 && o2->energy>o.energy?*o2:o;
    if(!std::isfinite(jl.timing_ns) || jl.timing_ns<0 || !std::isfinite(ol.timing_ns) || ol.timing_ns<0) return fallback();
    const double energy=(ej+eo)/2;
    if(energy<0 || energy>=25 || std::abs(de)>=2) return fallback();
    const int p=j2?0:1;
    const int pair=((j.segment-1)*16+j.channel)*4+o.channel%4;
    const auto& bins=book.bins[p][pair][int(energy)];
    if(!bins[0].valid) return fallback();
    const double fraction=j2?std::min(j.energy,j2->energy)/ej:std::min(o.energy,o2->energy)/eo;
    const int f=std::min(4,std::max(0,int(fraction/.500001*5)));
    const auto& model=use_fraction && bins[f+1].valid?bins[f+1]:bins[0];
    counts.fraction_used+=use_fraction && bins[f+1].valid;
    ++counts.modeled;
    const bool pass=std::abs(de-model.mean)<=multiplier*model.sigma;
    counts.passed+=pass;
    return pass;
}
}

void compare_silicon_sharing_gates()
{
    using namespace sharing_reconstruction_comparison;
    const auto book=load();
    const char* labels[]{"Legacy","Energy 3sigma","Energy 4sigma","Fraction 3sigma","Fraction 4sigma"};
    std::array<std::unique_ptr<reco::Reconstruction>,5> analyzers;
    std::array<Counts,5> candidate_counts;
    for(int mode=0;mode<5;++mode){
        auto options=reco::configured_options(ana::analysis_config::silicon_calibration, false);
        if(mode) options.shared_pair_energy_match=[&,mode](const SiliconStrip&j,const SiliconStrip*j2,const SiliconStrip&o,const SiliconStrip*o2){
            return accepts(j,j2,o,o2,*book,mode>=3,mode%2?3.:4.,candidate_counts[mode]);
        };
        analyzers[mode]=std::make_unique<reco::Reconstruction>(options);
    }
    TFile input("rootfile/event0307_sharing_candidates.root");
    auto* tree=input.Get<TTree>("tree");
    if(!tree) throw std::runtime_error("Missing sharing candidate cache");
    std::vector<int> *seg=nullptr,*ch=nullptr;
    std::vector<double> *energy=nullptr,*ts=nullptr,*timing=nullptr;
    tree->SetBranchAddress("seg_si",&seg);tree->SetBranchAddress("ch_si",&ch);
    tree->SetBranchAddress("energy_hard",&energy);tree->SetBranchAddress("ts_corr_ns_si",&ts);tree->SetBranchAddress("timing_ns_si",&timing);
    std::array<Statistics,5> stats;
    std::array<std::array<std::array<std::array<Long64_t,6>,6>,4>,5> transitions{};
    std::array<std::array<Long64_t,4>,5> matched_segments{},ambiguous_segments{};
    Long64_t no_cfd=0;
    std::vector<SiliconStrip> hits;
    for(Long64_t entry=0;entry<tree->GetEntries();++entry){
        if(entry%250000==0) std::cout<<"Comparing "<<entry<<'/'<<tree->GetEntries()<<std::endl;
        if(tree->GetEntry(entry)<=0) throw std::runtime_error("Cache read failure");
        hits.clear();std::array<bool,4> occupied{};
        for(size_t h=0;h<seg->size();++h){
            hits.push_back({seg->at(h),ch->at(h),energy->at(h),ts->at(h),timing->at(h)});
            if(seg->at(h)>=1 && seg->at(h)<=4) occupied[seg->at(h)-1]=true;
            if(seg->at(h)==5 && ch->at(h)>=0 && ch->at(h)<16) occupied[ch->at(h)/4]=true;
        }
        std::array<reco::Result,5> results;
        std::array<bool,5> passed{},ambiguous{};
        for(int mode=0;mode<5;++mode){
            results[mode]=analyzers[mode]->analyze(hits);
            passed[mode]=!results[mode].particles.empty();
            for(int s=0;s<4;++s){
                ambiguous[mode] |= results[mode].segment_status[s]==reco::Status::Ambiguous;
                matched_segments[mode][s]+=occupied[s] && results[mode].segment_status[s]==reco::Status::Unique;
                ambiguous_segments[mode][s]+=occupied[s] && results[mode].segment_status[s]==reco::Status::Ambiguous;
            }
            stats[mode].events+=passed[mode];
            stats[mode].particles+=results[mode].particles.size();
            stats[mode].ambiguous+=ambiguous[mode];
            stats[mode].gained+=!passed[0] && passed[mode];
            stats[mode].lost+=passed[0] && !passed[mode];
            stats[mode].new_ambiguous+=!ambiguous[0] && ambiguous[mode];
            for(int s=0;s<4;++s){
                if(!occupied[s]) continue;
                auto status=[&](int m){return results[m].status==reco::Status::Invalid || hits.size()>reco::max_strips?results[m].status:results[m].segment_status[s];};
                ++transitions[mode][s][static_cast<int>(status(0))][static_cast<int>(status(mode))];
            }
        }
        // Energy/fraction 3sigma candidate sets are nested in their 4sigma counterparts.
        for(auto modes:{std::pair<int,int>{1,2},{3,4}}) for(int s=0;s<4;++s)
            if(results[modes.first].segment_status[s]==reco::Status::Ambiguous && results[modes.second].segment_status[s]==reco::Status::Unique)
                throw std::runtime_error("Non-nested sharing reconstruction results");
    }
    std::ofstream out("rootfile/event0307_sharing_reconstruction_comparison.tsv");
    out<<"# Cached odd-entry sharing-eligible events only; all topologies use J-O +/-8ns.\n"
        <<"# J1-O1 uses configured current 4sigma model in every mode; merged and J2-O2 energy gates remain legacy.\n"
        <<"# Unmodeled/no-CFD sharing candidates use legacy +/-0.12 MeV in every mode.\n"
        <<"# Cached events "<<tree->GetEntries()<<"\n"
        <<"mode\tevents_with_particles\tparticles\tevents_with_ambiguity\tgained_events\tlost_events\tnew_ambiguous_events\tmodeled_candidates\tenergy_pass_candidates\tfraction_used\tfallback_candidates\n";
    for(int m=0;m<5;++m){
        if(stats[m].events-stats[0].events!=stats[m].gained-stats[m].lost) throw std::runtime_error("Event counts do not balance");
        out<<labels[m]<<'\t'<<stats[m].events<<'\t'<<stats[m].particles<<'\t'<<stats[m].ambiguous<<'\t'<<stats[m].gained<<'\t'<<stats[m].lost<<'\t'<<stats[m].new_ambiguous<<'\t'
            <<candidate_counts[m].modeled<<'\t'<<candidate_counts[m].passed<<'\t'<<candidate_counts[m].fraction_used<<'\t'<<candidate_counts[m].fallback<<'\n';
    }
    TFile output("rootfile/event0307_sharing_reconstruction_comparison.root","RECREATE");
    for(int m=1;m<5;++m) for(int s=0;s<4;++s){
        TH2D hist(Form("h_transition_m%d_seg%d",m,s+1),Form("Seg%d %s;Legacy status;Model status",s+1,labels[m]),6,-.5,5.5,6,-.5,5.5);
        for(int a=0;a<6;++a)for(int b=0;b<6;++b)hist.SetBinContent(a+1,b+1,transitions[m][s][a][b]);
        hist.Write();
    }
    TCanvas canvas("c_sharing_comparison","Sharing reconstruction comparison",1200,600);
    canvas.Divide(2,1);
    TH1D event_counts("h_reconstructed_events","Events with reconstructed particles;Sharing energy gate;Cached events",5,-.5,4.5);
    TH1D ambiguity_counts("h_ambiguous_events","Events with ambiguous segments;Sharing energy gate;Cached events",5,-.5,4.5);
    event_counts.SetStats(false);ambiguity_counts.SetStats(false);
    event_counts.SetMinimum(0);ambiguity_counts.SetMinimum(0);
    for(int m=0;m<5;++m){
        event_counts.GetXaxis()->SetBinLabel(m+1,labels[m]);ambiguity_counts.GetXaxis()->SetBinLabel(m+1,labels[m]);
        event_counts.SetBinContent(m+1,stats[m].events);ambiguity_counts.SetBinContent(m+1,stats[m].ambiguous);
    }
    canvas.cd(1)->SetLeftMargin(.15);event_counts.SetFillColor(kAzure-9);event_counts.Draw("HIST TEXT0");
    canvas.cd(2)->SetLeftMargin(.15);ambiguity_counts.SetFillColor(kOrange-2);ambiguity_counts.Draw("HIST TEXT0");
    canvas.SaveAs("output/figures/event0307_sharing_reconstruction_comparison.png");
    event_counts.Write();ambiguity_counts.Write();canvas.Write();
    out.close();std::ifstream report("rootfile/event0307_sharing_reconstruction_comparison.tsv");std::cout<<report.rdbuf();
}
