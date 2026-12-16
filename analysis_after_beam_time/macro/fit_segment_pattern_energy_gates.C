// ROOT ACLiC macro: fit sum(E_J)-sum(E_O) by segment and observed hit counts.
// Time selection requires a surjective assignment with every matched pair within +/-8 ns.
// No adjacency, alpha, kinematics or energy-difference cut is used before the fit.
#include "../silicon_reconstruction.cpp"
#include "../analysis_config.hpp"
#include <TFile.h>
#include <TTree.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TCanvas.h>
#include <TPaveText.h>
#include <TLine.h>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <map>

namespace segment_pattern_fit {
using SiliconStrip=ana::si_reco::Strip;
// Every signal on the smaller side must receive at least one matched signal.
bool compatible_times(const std::vector<SiliconStrip>& j,const std::vector<SiliconStrip>& o)
{
    const bool invert=j.size()<o.size();
    const auto& larger=invert?o:j;
    const auto& smaller=invert?j:o;
    std::function<bool(size_t,unsigned)> assign=[&](size_t row,unsigned used){
        if(row==larger.size()) return used==((1u<<smaller.size())-1);
        for(size_t col=0;col<smaller.size();++col){
            const auto& a=invert?smaller[col]:larger[row];
            const auto& b=invert?larger[row]:smaller[col];
            const bool cfd=std::isfinite(a.timing_ns) && a.timing_ns>=0 && std::isfinite(b.timing_ns) && b.timing_ns>=0;
            const double dt=a.timestamp_ns-b.timestamp_ns+(cfd?a.timing_ns-b.timing_ns:0);
            if(std::abs(dt)<=8 && assign(row+1,used|(1u<<col))) return true;
        }
        return false;
    };
    return assign(0,0);
}
}

void fit_segment_pattern_energy_gates(const char* input_path="../analysis/rootfile/event0307.root", bool use_cached_histograms=false)
{
    using namespace segment_pattern_fit;
    using namespace ana::si_reco;
    std::map<std::pair<int,int>,std::pair<double,double>> coefficients;
    std::ifstream calibration(ana::analysis_config::silicon_calibration);
    if(!calibration) throw std::runtime_error("Missing current silicon calibration");
    for(std::string line;std::getline(calibration,line);){
        if(line.empty() || line[0]=='#' || line.rfind("module",0)==0)continue;
        int m,c,status;std::string a,b;std::istringstream row(line);
        if(!(row>>m>>c>>status>>a>>b))throw std::runtime_error("Invalid calibration row");
        if(status==0)coefficients[{m,c}]={std::stod(a),std::stod(b)};
    }
    TFile input(input_path);
    auto* tree=input.Get<TTree>("tree");
    if(!tree)throw std::runtime_error("Missing tree");
    std::vector<int> *seg=nullptr,*ch=nullptr,*module=nullptr,*channel=nullptr;
    std::vector<double> *ts=nullptr,*timing=nullptr;
    std::vector<UShort_t>* adc=nullptr;
    tree->SetBranchStatus("*",false);
    auto bind=[&](const char* name,auto* address){
        if(!tree->GetBranch(name))throw std::runtime_error(name);
        tree->SetBranchStatus(name,true);tree->SetBranchAddress(name,address);
    };
    bind("seg_si",&seg);bind("ch_si",&ch);bind("module_si",&module);bind("channel_si",&channel);
    bind("ts_corr_ns_si",&ts);bind("timing_ns_si",&timing);bind("adc_hard",&adc);
    std::array<std::array<std::unique_ptr<TH1D>,2>,36> histograms;
    for(int key=0;key<36;++key)for(int fold=0;fold<2;++fold){
        histograms[key][fold]=std::make_unique<TH1D>(Form("h_segment_pattern_%d_fold%d",key,fold),
            Form("Seg%d J%d O%d;Junction sum - Ohmic sum [MeV];Counts / 5 keV",key/9+1,key%9/3+1,key%3+1),1600,-4,4);
        histograms[key][fold]->SetDirectory(nullptr);
    }
    // Never reuse energy differences computed with another ADC calibration.
    const auto fingerprint = calibration_fingerprint(ana::analysis_config::silicon_calibration);
    const auto cache_path = "rootfile/event0307_segment_pattern_gate_fit_" + fingerprint + ".root";
    if(use_cached_histograms){
        TFile previous(cache_path.c_str());
        if(previous.IsZombie())throw std::runtime_error("Missing pattern fit cache");
        for(int key=0;key<36;++key)for(int fold=0;fold<2;++fold){
            auto* stored=previous.Get<TH1D>(Form("h_segment_pattern_%d_fold%d",key,fold));
            if(!stored)throw std::runtime_error("Missing cached pattern histogram");
            histograms[key][fold].reset(static_cast<TH1D*>(stored->Clone()));
            histograms[key][fold]->SetDirectory(nullptr);
        }
    }
    std::array<std::vector<SiliconStrip>,4> junction,ohmic;
    for(Long64_t entry=0;entry<(use_cached_histograms?0:tree->GetEntries());++entry){
        if(entry%10000000==0)std::cout<<"Reading "<<entry<<'/'<<tree->GetEntries()<<std::endl;
        if(tree->GetEntry(entry)<=0)throw std::runtime_error("Read failure");
        const auto size=seg->size();
        if(size>max_strips)continue;
        if(ch->size()!=size || module->size()!=size || channel->size()!=size || adc->size()!=size || ts->size()!=size || timing->size()!=size)
            throw std::runtime_error("Hit vector size mismatch");
        for(auto& hits:junction)hits.clear();for(auto& hits:ohmic)hits.clear();
        bool valid=true;
        for(size_t h=0;h<size;++h){
            auto found=coefficients.find({module->at(h),channel->at(h)});
            const double e=found==coefficients.end()?NAN:found->second.first+found->second.second*adc->at(h);
            if(seg->at(h)<1 || seg->at(h)>5 || ch->at(h)<0 || ch->at(h)>15 || !std::isfinite(e) || e<=0 || !std::isfinite(ts->at(h))){valid=false;break;}
            SiliconStrip hit{seg->at(h),ch->at(h),e,ts->at(h),timing->at(h)};
            if(hit.segment==5)ohmic[hit.channel/4].push_back(hit);
            else junction[hit.segment-1].push_back(hit);
        }
        if(!valid)continue;
        for(int s=0;s<4;++s){
            auto& j=junction[s];auto& o=ohmic[s];
            if(j.empty() || o.empty() || j.size()>3 || o.size()>3 || !compatible_times(j,o))continue;
            double de=0;for(auto& h:j)de+=h.energy;for(auto& h:o)de-=h.energy;
            histograms[s*9+(j.size()-1)*3+o.size()-1][entry%2]->Fill(de);
        }
    }
    const char* destination = segment_pattern_energy_model_file;
    std::ofstream table(destination);
    if(!table)throw std::runtime_error("Cannot create pattern gate table");
    table<<std::setprecision(12)<<"# calibration_fnv1a64 "<<fingerprint
         <<"\n# source "<<input_path<<"\n# Train even source entries; validate odd entries; J-O +/-8 ns; all channels pooled.\n"
         <<"# Difference is sum(E_J)-sum(E_O), MeV. No adjacency requirement.\n# Gaussian + nonnegative linear background; binned Poisson likelihood; fit range seed+/-0.65 MeV.\n# Seed 0.04+(nJ-nO)*0.18 MeV follows measured strip offsets; no event energy cut.\n# Validity requires converged fit, covariance>=2, amplitude/error>5, and parameters away from bounds.\n# valid=0: mean and sigma are zero placeholders and must not be used.\n"
         <<"segment\tjunction_count\tohmic_count\tvalid\tmean_MeV\tsigma_MeV\ttraining_entries\tchi2\tndf\n";
    std::ofstream report("rootfile/event0307_segment_pattern_gate_validation.tsv");
    report<<"segment\tjunction_count\tohmic_count\tvalid\tmean_MeV\tsigma_MeV\tvalidation_all\tvalidation_in_histogram\tvalidation_4sigma\tvalidation_fraction\n";
    TFile output(cache_path.c_str(), "RECREATE");
    for(int s=0;s<4;++s){
        TCanvas canvas(Form("c_segment_patterns_%d",s+1),Form("Seg%d energy gates",s+1),1500,1200);canvas.Divide(3,3);
        std::array<std::unique_ptr<TF1>,9> functions;
        std::array<std::unique_ptr<TPaveText>,9> boxes;
        for(int p=0;p<9;++p){
            auto& train=*histograms[s*9+p][0];auto& test=*histograms[s*9+p][1];
            // Seeds follow the measured offset per additional readout strip; they are not event cuts.
            const double seed=.04+(p/3-p%3)*.18;
            const double low=seed-.65,high=seed+.65;
            train.GetXaxis()->SetRangeUser(seed-.2,seed+.2);
            const double height=train.GetMaximum();
            train.GetXaxis()->SetRange(0,0);
            const auto formula=Form("gaus(0)+[3]*(%.12g-x)/%.12g+[4]*(x-(%.12g))/%.12g",high,high-low,low,high-low);
            auto& fit=functions[p];fit=std::make_unique<TF1>(Form("f_seg%d_j%d_o%d",s+1,p/3+1,p%3+1),formula,low,high);
            fit->SetParameters(height,seed,.15,height*.1,height*.1);
            fit->SetParLimits(0,0,std::max(1.,height*5));
            fit->SetParLimits(1,seed-.25,seed+.25);fit->SetParLimits(2,.02,.6);
            fit->SetParLimits(3,0,std::max(1.,height*3));fit->SetParLimits(4,0,std::max(1.,height*3));
            bool valid=false;
            if(train.Integral()>=500 && height>=10){
                auto result=train.Fit(fit.get(),"SQLNR");
                valid=int(result)==0 && result->CovMatrixStatus()>=2
                    && fit->GetParameter(0)>0 && fit->GetParameter(0)>5*fit->GetParError(0)
                    && std::abs(fit->GetParameter(1)-seed)<.249 && fit->GetParameter(2)>.0201 && fit->GetParameter(2)<.599;
            }
            const double mean=fit->GetParameter(1),sigma=fit->GetParameter(2);
            table<<s+1<<'\t'<<p/3+1<<'\t'<<p%3+1<<'\t'<<valid<<'\t'<<(valid?mean:0)<<'\t'<<(valid?sigma:0)<<'\t'<<train.GetEntries()<<'\t'<<fit->GetChisquare()<<'\t'<<fit->GetNDF()<<'\n';
            double passed=0;for(int bin=1;bin<=test.GetNbinsX();++bin)if(valid && std::abs(test.GetBinCenter(bin)-mean)<=4*sigma)passed+=test.GetBinContent(bin);
            report<<s+1<<'\t'<<p/3+1<<'\t'<<p%3+1<<'\t'<<valid<<'\t'<<(valid?mean:0)<<'\t'<<(valid?sigma:0)<<'\t'<<test.GetEntries()<<'\t'<<test.Integral()<<'\t'<<passed<<'\t'<<(test.GetEntries()?passed/test.GetEntries():0)<<'\n';
            canvas.cd(p+1);train.SetStats(false);train.GetXaxis()->SetRangeUser(-1.5,1.5);train.Draw("HIST");if(valid)fit->Draw("SAME");
            boxes[p]=std::make_unique<TPaveText>(.51,.67,.9,.89,"NDC");boxes[p]->SetFillColor(kWhite);
            boxes[p]->AddText(valid?Form("#mu %.3f MeV",mean):"No valid model");
            boxes[p]->AddText(valid?Form("#sigma %.3f MeV",sigma):"Not applied");boxes[p]->Draw();
            train.Write();test.Write();fit->Write();
        }
        canvas.SaveAs(Form("output/figures/event0307_segment_pattern_gates_seg%d.png",s+1));canvas.Write();
    }
    std::cout<<"Saved "<<destination<<std::endl;
}
