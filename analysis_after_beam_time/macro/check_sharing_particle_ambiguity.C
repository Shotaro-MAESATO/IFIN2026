// Use the same observed-strip energy model for sharing and merged-particle hypotheses.
// This diagnostic isolates apparent uniqueness caused by unequal energy gates.
#include "compare_silicon_sharing_gates.C"
#include <TParameter.h>

void check_sharing_particle_ambiguity(double sigma_multiplier=4.0)
{
    using namespace sharing_reconstruction_comparison;
    const auto book=load();
    std::array<std::unique_ptr<reco::Reconstruction>,2> analyzers;
    std::array<Counts,2> counts;
    Counts merged_counts;
    for(int mode=0;mode<2;++mode){
        auto options=reco::configured_options(ana::analysis_config::silicon_calibration, false);
        options.shared_pair_energy_match=[&,mode](const SiliconStrip&j,const SiliconStrip*j2,const SiliconStrip&o,const SiliconStrip*o2){
            return accepts(j,j2,o,o2,*book,false,sigma_multiplier,counts[mode]);
        };
        if(mode==1) options.merged_pair_energy_match=[&](const std::vector<SiliconStrip>& hits,const std::vector<int>& j,const std::vector<int>& o){
            double difference=0;
            for(int index:j) difference+=hits[index].energy;
            for(int index:o) difference-=hits[index].energy;
            auto fallback=[&](){return std::abs(difference)<=reco::merged_energy_half_width_mev;};
            if(!((j.size()==2 && o.size()==1) || (j.size()==1 && o.size()==2))) return fallback();
            auto sorted_j=j,sorted_o=o;
            auto order=[&](int a,int b){return hits[a].channel<hits[b].channel;};
            std::sort(sorted_j.begin(),sorted_j.end(),order);std::sort(sorted_o.begin(),sorted_o.end(),order);
            if(j.size()==2 && (hits[sorted_j[0]].segment!=hits[sorted_j[1]].segment
                || hits[sorted_j[1]].channel-hits[sorted_j[0]].channel!=1)) return fallback();
            if(o.size()==2 && (hits[sorted_o[1]].channel-hits[sorted_o[0]].channel!=1
                || hits[sorted_o[0]].channel/4!=hits[sorted_o[1]].channel/4)) return fallback();
            return accepts(hits[sorted_j[0]],j.size()==2?&hits[sorted_j[1]]:nullptr,
                           hits[sorted_o[0]],o.size()==2?&hits[sorted_o[1]]:nullptr,*book,false,sigma_multiplier,merged_counts);
        };
        analyzers[mode]=std::make_unique<reco::Reconstruction>(options);
    }
    TFile input("rootfile/event0307_sharing_candidates.root");
    auto* tree=input.Get<TTree>("tree");
    if(!tree) throw std::runtime_error("Missing sharing cache");
    std::vector<int>* seg=nullptr;std::vector<int>* ch=nullptr;
    std::vector<double>* energy=nullptr;std::vector<double>* ts=nullptr;std::vector<double>* timing=nullptr;
    tree->SetBranchAddress("seg_si",&seg);tree->SetBranchAddress("ch_si",&ch);
    tree->SetBranchAddress("energy_hard",&energy);tree->SetBranchAddress("ts_corr_ns_si",&ts);tree->SetBranchAddress("timing_ns_si",&timing);
    std::array<Statistics,2> stats;
    std::array<std::array<std::array<Long64_t,6>,6>,4> transitions{};
    std::array<std::array<std::array<Long64_t,6>,2>,2> pure{}; // pattern, policy, status.
    Long64_t lost_to_ambiguity=0;
    std::vector<SiliconStrip> hits;
    for(Long64_t entry=0;entry<tree->GetEntries();++entry){
        if(entry%500000==0) std::cout<<"Checking competing hypotheses "<<entry<<'/'<<tree->GetEntries()<<std::endl;
        if(tree->GetEntry(entry)<=0) throw std::runtime_error("Read failure");
        hits.clear();std::array<bool,4> occupied{};
        int nj=0,no=0,sector=-1;
        for(size_t h=0;h<seg->size();++h){
            hits.push_back({seg->at(h),ch->at(h),energy->at(h),ts->at(h),timing->at(h)});
            if(seg->at(h)>=1 && seg->at(h)<=4){occupied[seg->at(h)-1]=true;++nj;sector=seg->at(h)-1;}
            if(seg->at(h)==5 && ch->at(h)>=0 && ch->at(h)<16){occupied[ch->at(h)/4]=true;++no;}
        }
        std::array<reco::Result,2> result;
        std::array<bool,2> has_particles{},ambiguous{};
        for(int mode=0;mode<2;++mode){
            result[mode]=analyzers[mode]->analyze(hits);
            has_particles[mode]=!result[mode].particles.empty();
            for(auto status:result[mode].segment_status) ambiguous[mode]|=status==reco::Status::Ambiguous;
            stats[mode].events+=has_particles[mode];stats[mode].particles+=result[mode].particles.size();stats[mode].ambiguous+=ambiguous[mode];
            if(sector>=0 && hits.size()==3 && ((nj==2 && no==1)||(nj==1 && no==2))){
                const int pattern=nj==2?0:1;
                const auto status=result[mode].status==reco::Status::Invalid?result[mode].status:result[mode].segment_status[sector];
                ++pure[pattern][mode][static_cast<int>(status)];
            }
        }
        lost_to_ambiguity+=has_particles[0] && !has_particles[1] && ambiguous[1];
        for(int s=0;s<4;++s){
            if(!occupied[s]) continue;
            auto status=[&](int m){return result[m].status==reco::Status::Invalid?result[m].status:result[m].segment_status[s];};
            ++transitions[s][static_cast<int>(status(0))][static_cast<int>(status(1))];
        }
    }
    std::ofstream out(Form("rootfile/event0307_sharing_hypothesis_check_%gsigma.txt",sigma_multiplier));
    out<<"Cached validation events "<<tree->GetEntries()<<"\nBoth policies use +/-8 ns and the same observed-strip model.\n";
    for(int mode=0;mode<2;++mode) out<<(mode==0?"Sharing-only correction":"Same correction for sharing AND merged hypotheses")
        <<": reconstructed_events "<<stats[mode].events<<" particles "<<stats[mode].particles<<" ambiguous_events "<<stats[mode].ambiguous<<'\n';
    out<<"Previously reconstructed events lost to ambiguity "<<lost_to_ambiguity<<'\n';
    for(int p=0;p<2;++p)for(int mode=0;mode<2;++mode){
        out<<"Pure pattern "<<p<<" policy "<<mode<<" statuses";
        for(auto n:pure[p][mode])out<<' '<<n;
        out<<'\n';
    }
    TFile output(Form("rootfile/event0307_sharing_hypothesis_check_%gsigma.root",sigma_multiplier),"RECREATE");
    for(int s=0;s<4;++s){
        TH2D hist(Form("h_hypothesis_transition_seg%d",s+1),"Sharing versus merged hypotheses;Sharing-only correction status;Equal correction status",6,-.5,5.5,6,-.5,5.5);
        for(int a=0;a<6;++a)for(int b=0;b<6;++b)hist.SetBinContent(a+1,b+1,transitions[s][a][b]);
        hist.Write();
    }
    out.close();std::ifstream report(Form("rootfile/event0307_sharing_hypothesis_check_%gsigma.txt",sigma_multiplier));std::cout<<report.rdbuf();
}
