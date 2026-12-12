// Run from analysis_after_beam_time using ROOT ACLiC.
// First pass: fit pure adjacent J2-O1/J1-O2 events and cache odd-entry sharing candidates.
// Saved energies are recalculated with the same current calibration as the analyzer.
#include "../silicon_reconstruction.cpp"
#include "../analysis_config.hpp"
#include <TCanvas.h>
#include <TBox.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TH3I.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TTree.h>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>

namespace sharing_gate_study {
namespace reco = ana::si_reco;
using SiliconStrip = reco::Strip;
constexpr int pair_count = 256;
constexpr int energy_bins = 25;
constexpr int fraction_bins = 5;
constexpr int residual_bins = 800;
constexpr double residual_min = -2;
constexpr double residual_max = 2;
struct Spectra { std::array<std::unique_ptr<TH3I>,2> folds; };
struct Model {
    bool valid = false;
    double mean = 0;
    double sigma = 0;
    double chi2 = 0;
    int ndf = 0;
};
Model fit(TH1& hist)
{
    if (hist.Integral()<200) return {};
    hist.GetXaxis()->SetRangeUser(-.8,.8);
    const double peak=hist.GetBinCenter(hist.GetMaximumBin());
    const double amplitude=hist.GetMaximum();
    hist.GetXaxis()->SetRange(0,0);
    if(amplitude<10) return {};
    TF1 function("f_sharing_peak","gaus(0)+[3]",peak-.4,peak+.4);
    function.SetParameters(amplitude,peak,.12,0);
    function.SetParLimits(0,0,amplitude*5);
    function.SetParLimits(1,peak-.2,peak+.2);
    function.SetParLimits(2,.015,.4);
    function.SetParLimits(3,0,amplitude);
    auto result=hist.Fit(&function,"SQNR");
    const bool valid=int(result)==0 && result->CovMatrixStatus()>=2
        && function.GetParameter(0)>function.GetParameter(3)
        && function.GetParameter(2)>.0151 && function.GetParameter(2)<.399;
    return {valid,function.GetParameter(1),function.GetParameter(2),function.GetChisquare(),function.GetNDF()};
}
std::map<std::pair<int,int>,std::pair<double,double>> calibrations()
{
    std::ifstream input(ana::analysis_config::silicon_calibration);
    if(!input) throw std::runtime_error("Missing current silicon calibration");
    std::map<std::pair<int,int>,std::pair<double,double>> table;
    for(std::string line;std::getline(input,line);){
        if(line.empty() || line[0]=='#' || line.rfind("module",0)==0) continue;
        int module,channel,status;
        std::string offset,slope;
        std::istringstream row(line);
        if(!(row>>module>>channel>>status>>offset>>slope)) throw std::runtime_error("Invalid calibration row");
        if(status==0) table[{module,channel}]={std::stod(offset),std::stod(slope)};
    }
    return table;
}
bool adjacent(const SiliconStrip& a,const SiliconStrip& b)
{
    return a.segment==b.segment && std::abs(a.channel-b.channel)==1;
}
}

void study_silicon_sharing_gates(const char* input_path="../analysis/rootfile/event0307.root", bool use_cached_histograms=false)
{
    using namespace sharing_gate_study;
    const auto calibration=calibrations();
    TFile input(input_path);
    auto* tree=input.Get<TTree>("tree");
    if(!tree) throw std::runtime_error("Missing input tree");
    std::vector<int> *seg=nullptr,*ch=nullptr,*module=nullptr,*channel=nullptr;
    std::vector<UShort_t>* adc=nullptr;
    std::vector<double> *ts=nullptr,*timing=nullptr;
    tree->SetBranchStatus("*",false);
    auto bind=[&](const char* name,auto* address){
        if(!tree->GetBranch(name)) throw std::runtime_error(name);
        tree->SetBranchStatus(name,true);
        tree->SetBranchAddress(name,address);
    };
    bind("seg_si",&seg);bind("ch_si",&ch);
    bind("module_si",&module);bind("channel_si",&channel);bind("adc_hard",&adc);
    bind("ts_corr_ns_si",&ts);bind("timing_ns_si",&timing);
    std::unique_ptr<TFile> cache;
    std::unique_ptr<TTree> cached;
    Long64_t source_entry=0;
    std::vector<int> cached_seg,cached_ch;
    std::vector<double> cached_energy,cached_ts,cached_timing;
    if(!use_cached_histograms){
        cache=std::make_unique<TFile>("rootfile/event0307_sharing_candidates.root","RECREATE");
        cached=std::make_unique<TTree>("tree","Odd-entry events with possible same-sector adjacent sharing");
        cached->SetAutoFlush(10000);
        cached->SetMaxVirtualSize(32*1024*1024);
    cached->Branch("source_entry",&source_entry);
    cached->Branch("seg_si",&cached_seg);cached->Branch("ch_si",&cached_ch);
    cached->Branch("energy_hard",&cached_energy);cached->Branch("ts_corr_ns_si",&cached_ts);
    cached->Branch("timing_ns_si",&cached_timing);
    }
    std::array<std::array<Spectra,pair_count>,2> spectra;
    std::array<std::array<std::unique_ptr<TH2D>,4>,2> correlation,residual_fraction;
    std::array<std::array<Long64_t,4>,2> topology{},time_pass{},cfd_pass{};
    const char* labels[]{"Adjacent J2 O1","J1 adjacent O2"};
    for(int pattern=0;pattern<2;++pattern) for(int s=0;s<4;++s){
        correlation[pattern][s]=std::make_unique<TH2D>(Form("h_energy_p%d_seg%d",pattern,s+1),
            Form("Seg%d %s;Ohmic sum [MeV];Junction sum [MeV]",s+1,labels[pattern]),250,0,25,250,0,25);
        residual_fraction[pattern][s]=std::make_unique<TH2D>(Form("h_fraction_p%d_seg%d",pattern,s+1),
            Form("Seg%d %s;Smaller strip / shared-face sum;Junction sum - Ohmic sum [MeV]",s+1,labels[pattern]),50,0,.500001,800,-2,2);
        correlation[pattern][s]->SetDirectory(nullptr);
        residual_fraction[pattern][s]->SetDirectory(nullptr);
    }
    std::vector<SiliconStrip> hits;
    if(use_cached_histograms){
        TFile previous("rootfile/event0307_sharing_gate_study.root");
        if(previous.IsZombie()) throw std::runtime_error("Missing sharing cache histograms");
        for(int p=0;p<2;++p){
            for(int pair=0;pair<256;++pair) for(int fold=0;fold<2;++fold){
                auto* hist=previous.Get<TH3I>(Form("h_p%d_pair%d_fold%d",p,pair,fold));
                if(!hist) continue;
                spectra[p][pair].folds[fold].reset(static_cast<TH3I*>(hist->Clone()));
                spectra[p][pair].folds[fold]->SetDirectory(nullptr);
            }
            for(int s=0;s<4;++s){
                auto* c=previous.Get<TH2D>(Form("h_energy_p%d_seg%d",p,s+1));
                auto* f=previous.Get<TH2D>(Form("h_fraction_p%d_seg%d",p,s+1));
                if(!c || !f) throw std::runtime_error("Missing cached sharing plots");
                correlation[p][s].reset(static_cast<TH2D*>(c->Clone()));
                residual_fraction[p][s].reset(static_cast<TH2D*>(f->Clone()));
                correlation[p][s]->SetDirectory(nullptr);residual_fraction[p][s]->SetDirectory(nullptr);
            }
        }
        std::ifstream counts("rootfile/event0307_sharing_gate_summary.tsv");
        for(std::string line;std::getline(counts,line);){
            if(line.empty() || line[0]=='#' || line.rfind("pattern",0)==0) continue;
            int p,s,method;Long64_t n,nt,nc;
            std::istringstream row(line);
            if(row>>p>>s>>method>>n>>nt>>nc){topology[p][s-1]=n;time_pass[p][s-1]=nt;cfd_pass[p][s-1]=nc;}
        }
    }
    const auto entries=use_cached_histograms ? 0 : tree->GetEntries();
    for(source_entry=0;source_entry<entries;++source_entry){
        if(source_entry%10000000==0) std::cout<<"Reading "<<source_entry<<'/'<<entries<<std::endl;
        if(tree->GetEntry(source_entry)<=0) throw std::runtime_error("Read failure");
        const auto size=seg->size();
        if(ch->size()!=size || module->size()!=size || channel->size()!=size || adc->size()!=size || ts->size()!=size || timing->size()!=size)
            throw std::runtime_error("Inconsistent hit vector sizes");
        hits.clear();
        bool valid=true;
        for(size_t h=0;h<size;++h){
            const auto coefficients=calibration.find({module->at(h),channel->at(h)});
            const double energy=coefficients==calibration.end() ? NAN : coefficients->second.first+coefficients->second.second*adc->at(h);
            hits.push_back({seg->at(h),ch->at(h),energy,ts->at(h),timing->at(h)});
            valid &= seg->at(h)>=1 && seg->at(h)<=5 && ch->at(h)>=0 && ch->at(h)<16 && std::isfinite(energy) && energy>0 && std::isfinite(ts->at(h));
        }
        // Cache every odd-entry event whose reconstruction could change under a sharing gate.
        bool eligible=false;
        if(size>=3 && size<=reco::max_strips){
            for(int s=1;s<=4 && !eligible;++s){
                std::vector<int> j,o;
                for(size_t h=0;h<size;++h){
                    if(hits[h].segment==s) j.push_back(h);
                    if(hits[h].segment==5 && hits[h].channel/4==s-1) o.push_back(h);
                }
                if(j.empty() || o.empty()) continue;
                for(size_t a=0;a<j.size();++a) for(size_t b=a+1;b<j.size();++b) eligible |= adjacent(hits[j[a]],hits[j[b]]);
                for(size_t a=0;a<o.size();++a) for(size_t b=a+1;b<o.size();++b) eligible |= adjacent(hits[o[a]],hits[o[b]]);
            }
        }
        if(source_entry%2 && eligible){
            cached_seg=*seg;cached_ch=*ch;cached_ts=*ts;cached_timing=*timing;
            cached_energy.clear();for(const auto& hit:hits) cached_energy.push_back(hit.energy);
            if(cached->Fill()<0) throw std::runtime_error("Cannot write sharing cache");
        }
        if(!valid || size!=3) continue;
        std::vector<int> j,o;
        for(int h=0;h<3;++h) (hits[h].segment==5?o:j).push_back(h);
        int pattern=-1;
        if(j.size()==2 && o.size()==1 && adjacent(hits[j[0]],hits[j[1]])) pattern=0;
        if(j.size()==1 && o.size()==2 && adjacent(hits[o[0]],hits[o[1]]) && hits[o[0]].channel/4==hits[o[1]].channel/4) pattern=1;
        if(pattern<0) continue;
        std::sort(j.begin(),j.end(),[&](int a,int b){return hits[a].channel<hits[b].channel;});
        std::sort(o.begin(),o.end(),[&](int a,int b){return hits[a].channel<hits[b].channel;});
        const int s=hits[j[0]].segment-1;
        if(hits[o[0]].channel/4!=s) continue;
        ++topology[pattern][s];
        reco::Cluster jc{j[0],j.size()==2?j[1]:-1,0},oc{o[0],o.size()==2?o[1]:-1,0};
        for(int h:j) jc.energy+=hits[h].energy;
        for(int h:o) oc.energy+=hits[h].energy;
        reco::Group jgroup{0,jc.energy,{jc}},ogroup{0,oc.energy,{oc}};
        if(!reco::time_matches(jgroup,ogroup,hits)) continue;
        ++time_pass[pattern][s];
        const auto& jl=hits[reco::leading(jc,hits)];
        const auto& ol=hits[reco::leading(oc,hits)];
        if(!std::isfinite(jl.timing_ns) || jl.timing_ns<0 || !std::isfinite(ol.timing_ns) || ol.timing_ns<0) continue;
        ++cfd_pass[pattern][s];
        const double difference=jc.energy-oc.energy;
        const double energy=(jc.energy+oc.energy)/2;
        const auto& shared=pattern==0?j:o;
        const double fraction=std::min(hits[shared[0]].energy,hits[shared[1]].energy)/(pattern==0?jc.energy:oc.energy);
        correlation[pattern][s]->Fill(oc.energy,jc.energy);
        residual_fraction[pattern][s]->Fill(fraction,difference);
        const int pair=(s*16+hits[j[0]].channel)*4+hits[o[0]].channel%4;
        auto& folds=spectra[pattern][pair].folds;
        if(!folds[0]) for(int fold=0;fold<2;++fold){
            folds[fold]=std::make_unique<TH3I>(Form("h_p%d_pair%d_fold%d",pattern,pair,fold),
                "Pure sharing topology;Average face energy [MeV];Shared fraction;Junction - Ohmic [MeV]",25,0,25,5,0,.500001,800,-2,2);
            folds[fold]->SetDirectory(nullptr);
        }
        folds[source_entry%2]->Fill(energy,fraction,difference);
    }
    if(cache){
        cache->cd();cached->Write();cached->SetDirectory(nullptr);
        const TNamed source("source_file",input_path);
        source.Write();cache->Close();
    }
    TFile output("rootfile/event0307_sharing_gate_study.root","RECREATE");
    std::ofstream model_table("rootfile/event0307_sharing_gate_models.tsv");
    model_table<<std::setprecision(12)<<"pattern\tsegment\tjunction_first_ch\tohmic_first_ch\tenergy_bin\tfraction_bin\ttrain_count\tvalid\tmean_MeV\tsigma_MeV\tchi2\tndf\n";
    std::ofstream report("rootfile/event0307_sharing_gate_summary.tsv");
    report<<std::setprecision(12)<<"# pattern 0: adjacent J2 O1; 1: J1 adjacent O2. CFD J-O +/-8 ns, same-side neighbor <=32 ns.\n"
        <<"# Current ADC calibration; no alpha/kinema/dead cuts; train even, validate odd entries.\n"
        <<"pattern\tsegment\tmodel\ttopology\ttime_pass\tcfd_pass\tvalidation_supported\tcovered\tlegacy_pass\tthree_sigma\tfour_sigma\tmean_fit_MeV\tsigma_fit_MeV\n";
    for(int pattern=0;pattern<2;++pattern) for(int s=0;s<4;++s){
        TH1D raw(Form("h_residual_p%d_seg%d",pattern,s+1),"Time-selected sharing events;Junction - Ohmic sum [MeV];Counts / 5 keV",800,-2,2);
        std::array<std::unique_ptr<TH1D>,2> corrected;
        std::array<double,2> supported{},covered{},legacy{},three{},four{};
        std::array<std::unique_ptr<TH2D>,2> centers,widths,weights;
        for(int method=0;method<2;++method){
            corrected[method]=std::make_unique<TH1D>(Form("h_centered_p%d_seg%d_m%d",pattern,s+1,method),"Centered residual;Residual - peak center [MeV];Counts / 5 keV",800,-2,2);
            centers[method]=std::make_unique<TH2D>(Form("h_mean_p%d_seg%d_m%d",pattern,s+1,method),"Peak center;Average face energy [MeV];Shared fraction;Mean [MeV]",25,0,25,5,0,.500001);
            widths[method]=std::make_unique<TH2D>(Form("h_sigma_p%d_seg%d_m%d",pattern,s+1,method),"Peak width;Average face energy [MeV];Shared fraction;Sigma [MeV]",25,0,25,5,0,.500001);
            weights[method]=std::make_unique<TH2D>(Form("h_weight_p%d_seg%d_m%d",pattern,s+1,method),"",25,0,25,5,0,.500001);
        }
        for(int local=0;local<64;++local){
            const int pair=s*64+local;
            auto& folds=spectra[pattern][pair].folds;
            if(!folds[0]) continue;
            for(int e=1;e<=25;++e){
                auto integrated=std::unique_ptr<TH1D>(folds[0]->ProjectionZ("h_sharing_integrated",e,e,1,5));
                integrated->SetDirectory(nullptr);
                const auto base=fit(*integrated);
                auto write_model=[&](int f,const Model& model,double count){
                    model_table<<pattern<<'\t'<<s+1<<'\t'<<local/4<<'\t'<<s*4+local%4<<'\t'<<e-1<<'\t'<<f<<'\t'<<count<<'\t'<<model.valid<<'\t'<<model.mean<<'\t'<<model.sigma<<'\t'<<model.chi2<<'\t'<<model.ndf<<'\n';
                };
                write_model(-1,base,integrated->Integral());
                for(int f=1;f<=5;++f){
                    auto cell=std::unique_ptr<TH1D>(folds[0]->ProjectionZ("h_sharing_cell",e,e,f,f));cell->SetDirectory(nullptr);
                    const auto fractional=fit(*cell);
                    write_model(f-1,fractional,cell->Integral());
                    for(int bin=1;bin<=800;++bin){
                        const double count=folds[1]->GetBinContent(e,f,bin);
                        if(!count) continue;
                        const double de=folds[1]->GetZaxis()->GetBinCenter(bin);
                        if(base.valid) raw.Fill(de,count);
                        for(int method=0;method<2;++method){
                            supported[method]+=count;
                            const auto& model=method==1 && fractional.valid?fractional:base;
                            if(!base.valid || !model.valid) continue;
                            covered[method]+=count;
                            legacy[method]+=count*(std::abs(de)<=.12);
                            three[method]+=count*(std::abs(de-model.mean)<=3*model.sigma);
                            four[method]+=count*(std::abs(de-model.mean)<=4*model.sigma);
                            corrected[method]->Fill(de-model.mean,count);
                        }
                    }
                    for(int method=0;method<2;++method){
                        const auto& model=method==1 && fractional.valid?fractional:base;
                        if(!base.valid || !model.valid) continue;
                        const double weight=cell->Integral();
                        centers[method]->Fill(e-.5,(f-.5)*.1,weight*model.mean);
                        widths[method]->Fill(e-.5,(f-.5)*.1,weight*model.sigma);
                        weights[method]->Fill(e-.5,(f-.5)*.1,weight);
                    }
                }
            }
        }
        for(int bin=0;bin<=801;++bin) raw.SetBinError(bin,std::sqrt(raw.GetBinContent(bin)));
        const auto raw_model=fit(raw);
        for(int method=0;method<2;++method){
            for(int bin=0;bin<=801;++bin) corrected[method]->SetBinError(bin,std::sqrt(corrected[method]->GetBinContent(bin)));
            const auto corrected_model=fit(*corrected[method]);
            report<<pattern<<'\t'<<s+1<<'\t'<<method<<'\t'<<topology[pattern][s]<<'\t'<<time_pass[pattern][s]<<'\t'<<cfd_pass[pattern][s]<<'\t'<<supported[method]<<'\t'<<covered[method]<<'\t'<<legacy[method]<<'\t'<<three[method]<<'\t'<<four[method]<<'\t'<<corrected_model.mean<<'\t'<<corrected_model.sigma<<'\n';
            centers[method]->Divide(weights[method].get());widths[method]->Divide(weights[method].get());
            centers[method]->Write();widths[method]->Write();corrected[method]->Write();
        }
        TCanvas canvas(Form("c_share_p%d_seg%d",pattern,s+1),labels[pattern],1300,950);
        canvas.Divide(2,2);
        canvas.cd(1)->SetLogz();canvas.cd(1)->SetRightMargin(.15);canvas.cd(1)->SetLeftMargin(.15);
        correlation[pattern][s]->SetStats(false);correlation[pattern][s]->Draw("COLZ");
        canvas.cd(2)->SetLeftMargin(.13);
        raw.SetStats(false);raw.SetLineColor(kBlue+1);raw.GetXaxis()->SetRangeUser(-1,1);
        raw.SetMaximum(1.2*std::max({raw.GetMaximum(),corrected[0]->GetMaximum(),corrected[1]->GetMaximum()}));raw.Draw("HIST");
        corrected[0]->SetLineColor(kRed);corrected[0]->Draw("HIST SAME");
        corrected[1]->SetLineColor(kGreen+2);corrected[1]->Draw("HIST SAME");
        TLegend legend(.51,.68,.9,.9);
        legend.AddEntry(&raw,"Original","l");legend.AddEntry(corrected[0].get(),"Energy model","l");legend.AddEntry(corrected[1].get(),"Energy + fraction model","l");legend.Draw();
        canvas.cd(3)->SetLogz();canvas.cd(3)->SetRightMargin(.15);canvas.cd(3)->SetLeftMargin(.15);
        residual_fraction[pattern][s]->SetStats(false);residual_fraction[pattern][s]->GetYaxis()->SetRangeUser(-1,1);residual_fraction[pattern][s]->Draw("COLZ");
        canvas.cd(4)->SetRightMargin(.17);centers[1]->SetStats(false);centers[1]->Draw("COLZ");
        std::vector<std::unique_ptr<TBox>> empty_bins;
        for(int e=1;e<=25;++e) for(int f=1;f<=5;++f){
            if(weights[1]->GetBinContent(e,f)>0) continue;
            auto box=std::make_unique<TBox>(e-1,(f-1)*.500001/5,e,f*.500001/5);
            box->SetFillColor(kWhite);box->SetLineColor(kWhite);box->Draw();
            empty_bins.push_back(std::move(box));
        }
        canvas.SaveAs(Form("output/figures/event0307_sharing_p%d_seg%d.png",pattern,s+1));
        correlation[pattern][s]->Write();residual_fraction[pattern][s]->Write();raw.Write();canvas.Write();
        std::cout<<"Pattern "<<pattern<<" seg "<<s+1<<" raw mean "<<raw_model.mean<<" sigma "<<raw_model.sigma<<std::endl;
    }
    for(auto& pattern:spectra) for(auto& pair:pattern) for(auto& hist:pair.folds) if(hist) hist->Write();
    std::cout<<"Saved sharing models, summary, plots and odd-entry candidate cache"<<std::endl;
}
