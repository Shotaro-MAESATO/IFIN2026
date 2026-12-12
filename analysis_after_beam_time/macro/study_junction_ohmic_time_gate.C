// Run from analysis_after_beam_time:
// root -l -b -q 'macro/study_junction_ohmic_time_gate.C+("../analysis/rootfile/event0307.root")'
// Study J1-O1 timing before any timing gate, using stored CFD times in ns.
// Compare no energy gate with the independently validated energy-model 3-sigma gate.
#include "../silicon_reconstruction.hpp"
#include <TCanvas.h>
#include <TBox.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TTree.h>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace jo_time_study {
constexpr int pair_count = 256;
constexpr int energy_bins = 25;
constexpr int time_bins = 4000;
constexpr double time_min_ns = -200;
constexpr double time_max_ns = 200;
constexpr double minimum_fit_entries = 200;
struct Model {
    bool valid = false;
    double mean = 0;
    double sigma = 0;
    double amplitude = 0;
};
struct Samples {
    // Selection: 0 = no energy gate; 1 = energy-model 3 sigma. Fold: 0 = train, 1 = validate.
    std::array<std::array<std::unique_ptr<TH2D>,2>,2> hist;
};
Model fit_peak(TH1& hist, bool background, double& chi2, int& ndf)
{
    hist.GetXaxis()->SetRangeUser(-100,100);
    const double peak = hist.GetBinCenter(hist.GetMaximumBin());
    hist.GetXaxis()->SetRange(0,0);
    if (hist.Integral() < minimum_fit_entries || hist.GetMaximum() < 10) return {};
    TF1 fit("f_time_peak", background ? "gaus(0)+[3]" : "gaus", peak-30, peak+30);
    fit.SetParameters(hist.GetMaximum(),peak,3);
    fit.SetParLimits(0,0,hist.GetMaximum()*5);
    fit.SetParLimits(1,peak-10,peak+10);
    fit.SetParLimits(2,.1,20);
    if (background) {
        fit.SetParameter(3,0);
        fit.SetParLimits(3,0,hist.GetMaximum());
    }
    auto result = hist.Fit(&fit,"SQNR");
    chi2 = fit.GetChisquare();
    ndf = fit.GetNDF();
    if (int(result)!=0 || result->CovMatrixStatus()<2 || fit.GetParameter(2)<=.101
        || fit.GetParameter(2)>=19.99 || (background && fit.GetParameter(0)<=fit.GetParameter(3))) return {};
    return {true,fit.GetParameter(1),fit.GetParameter(2),fit.GetParameter(0)};
}
}

void study_junction_ohmic_time_gate(const char* input_path="../analysis/rootfile/event0307.root", bool use_cached_histograms=false)
{
    using namespace jo_time_study;
    std::array<std::array<Model,energy_bins>,pair_count> energy_models;
    std::ifstream model_file("rootfile/event0307_energy_gate_models.tsv");
    if (!model_file) throw std::runtime_error("Run study_junction_ohmic_energy_gate.C first");
    std::string line;
    std::getline(model_file,line);
    while (std::getline(model_file,line)) {
        std::istringstream row(line);
        int segment,jch,och,low,high,valid;
        double count,mean,sigma;
        if (!(row>>segment>>jch>>och>>low>>high>>count>>valid>>mean>>sigma)) continue;
        const int pair=((segment-1)*16+jch)*4+och%4;
        if (pair<0 || pair>=pair_count || low<0 || low>=energy_bins) throw std::runtime_error("Invalid energy model");
        energy_models[pair][low]={bool(valid),mean,sigma};
    }
    std::array<Samples,pair_count> samples;
    for (int pair=0;pair<pair_count;++pair) {
        for (int selection=0;selection<2;++selection) {
            for (int fold=0;fold<2;++fold) {
                auto& hist=samples[pair].hist[selection][fold];
                hist=std::make_unique<TH2D>(Form("h_time_pair%d_sel%d_fold%d",pair,selection,fold),
                    "J1 O1;(E_{J}+E_{O})/2 [MeV];t_{J}-t_{O} [ns]",25,0,25,time_bins,time_min_ns,time_max_ns);
                hist->SetDirectory(nullptr);
            }
        }
    }
    TFile input(input_path);
    auto* tree=input.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Missing input tree");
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
    if (use_cached_histograms) {
        TFile cached("rootfile/event0307_time_gate_study.root");
        if (cached.IsZombie()) throw std::runtime_error("Missing cached timing study");
        for (auto& pair:samples) for (auto& selection:pair.hist) for (auto& hist:selection) {
            auto* stored=cached.Get<TH2D>(hist->GetName());
            if (!stored) throw std::runtime_error("Missing cached histogram");
            hist->Add(stored);
        }
    }
    const auto entries=use_cached_histograms ? 0 : tree->GetEntries();
    for (Long64_t entry=0;entry<entries;++entry) {
        if (entry%10000000==0) std::cout<<"Reading "<<entry<<'/'<<entries<<std::endl;
        if (tree->GetEntry(entry)<=0) throw std::runtime_error("Read failure");
        if (segments->size()!=2) continue;
        if (channels->size()!=2 || energies->size()!=2 || timestamps->size()!=2 || timings->size()!=2)
            throw std::runtime_error("Inconsistent hit vector sizes");
        int j=-1,o=-1;
        bool valid=true;
        for (int hit=0;hit<2;++hit) {
            if (segments->at(hit)<1 || segments->at(hit)>5 || channels->at(hit)<0 || channels->at(hit)>15
                || !std::isfinite(energies->at(hit)) || energies->at(hit)<=0
                || !std::isfinite(timestamps->at(hit)) || !std::isfinite(timings->at(hit)) || timings->at(hit)<0) valid=false;
            if (segments->at(hit)==5) o=hit;
            else j=hit;
        }
        if (!valid || j<0 || o<0) continue;
        const int segment=segments->at(j)-1;
        if (channels->at(o)/4!=segment) continue;
        const int pair=(segment*16+channels->at(j))*4+channels->at(o)%4;
        const double energy=(energies->at(j)+energies->at(o))/2;
        const double de=energies->at(j)-energies->at(o);
        const double dt=(timestamps->at(j)-timestamps->at(o))+(timings->at(j)-timings->at(o));
        const int fold=entry%2;
        samples[pair].hist[0][fold]->Fill(energy,dt);
        if (energy<0 || energy>=25) continue;
        const auto& model=energy_models[pair][int(energy)];
        if (model.valid && std::abs(de)<1 && std::abs(de-model.mean)<=3*model.sigma)
            samples[pair].hist[1][fold]->Fill(energy,dt);
    }
    TFile output("rootfile/event0307_time_gate_study.root","RECREATE");
    std::ofstream model_report("rootfile/event0307_time_gate_models.tsv");
    model_report<<std::setprecision(12)
        <<"selection\tsegment\tjunction_ch\tohmic_ch\tenergy_low_MeV\ttrain_entries\tvalid\tmean_ns\tsigma_ns\tchi2\tndf\n";
    std::ofstream summary("rootfile/event0307_time_gate_summary.tsv");
    summary<<std::setprecision(12)
        <<"# J1 O1 globally; valid stored CFD on both faces; dt=(ts_corr_J-ts_corr_O)+(timing_J-timing_O), ns.\n"
        <<"# No timing gate before fitting. Train even entries, validate odd entries; 0<=average energy<25 MeV.\n"
        <<"# Combined Gaussian fits: strongest peak within +/-100 ns, fit range peak +/-30 ns. Non-Gaussian tails remain.\n"
        <<"selection\tsegment\tvalidation_total\tmodel_covered_in_time_range\traw_mean_ns\traw_sigma_ns\tcentered_mean_ns\tcentered_sigma_ns\told_time_gate\tthree_sigma\tfour_sigma\traw_chi2\traw_ndf\tcentered_chi2\tcentered_ndf\n";
    const char* labels[]{"No energy gate","Energy model: 3 sigma"};
    for (int selection=0;selection<2;++selection) {
        for (int segment=0;segment<4;++segment) {
            TH1D raw(Form("h_dt_raw_sel%d_seg%d",selection,segment+1),"Timing validation;t_{J}-t_{O} [ns];Counts / 0.1 ns",time_bins,time_min_ns,time_max_ns);
            TH1D centered(Form("h_dt_centered_sel%d_seg%d",selection,segment+1),"Timing validation;(t_{J}-t_{O})-#mu_{t} [ns];Counts / 0.1 ns",time_bins,time_min_ns,time_max_ns);
            TH2D channel_time(Form("h_dt_channel_sel%d_seg%d",selection,segment+1),"Before timing selection;Junction channel;t_{J}-t_{O} [ns]",16,-.5,15.5,time_bins,time_min_ns,time_max_ns);
            TH2D center_map(Form("h_dt_mean_sel%d_seg%d",selection,segment+1),"Time peak center (Ohmic-weighted);Junction channel;(E_{J}+E_{O})/2 [MeV];Mean [ns]",16,-.5,15.5,25,0,25);
            TH2D width_map(Form("h_dt_sigma_sel%d_seg%d",selection,segment+1),"Time peak width (Ohmic-weighted);Junction channel;(E_{J}+E_{O})/2 [MeV];Sigma [ns]",16,-.5,15.5,25,0,25);
            TH2D weights("h_temporary_weights","",16,-.5,15.5,25,0,25);
            double total=0,covered=0,old=0,three=0,four=0;
            for (int local_pair=0;local_pair<64;++local_pair) {
                const int pair=segment*64+local_pair;
                const int jch=local_pair/4;
                auto& validation=*samples[pair].hist[selection][1];
                total+=validation.Integral(1,25,0,time_bins+1);
                for (int energy_bin=1;energy_bin<=25;++energy_bin) {
                    auto projection=std::unique_ptr<TH1D>(samples[pair].hist[selection][0]->ProjectionY("h_time_projection",energy_bin,energy_bin));
                    projection->SetDirectory(nullptr);
                    double chi2=0;
                    int ndf=0;
                    const double train_count=projection->Integral();
                    const auto model=fit_peak(*projection,true,chi2,ndf);
                    model_report<<selection<<'\t'<<segment+1<<'\t'<<jch<<'\t'<<segment*4+local_pair%4<<'\t'<<energy_bin-1<<'\t'<<train_count<<'\t'<<model.valid<<'\t'<<model.mean<<'\t'<<model.sigma<<'\t'<<chi2<<'\t'<<ndf<<'\n';
                    for (int bin=1;bin<=time_bins;++bin) {
                        const double count=validation.GetBinContent(energy_bin,bin);
                        if (count) channel_time.Fill(jch,validation.GetYaxis()->GetBinCenter(bin),count);
                    }
                    if (!model.valid) continue;
                    covered+=validation.Integral(energy_bin,energy_bin,1,time_bins);
                    center_map.Fill(jch,energy_bin-.5,train_count*model.mean);
                    width_map.Fill(jch,energy_bin-.5,train_count*model.sigma);
                    weights.Fill(jch,energy_bin-.5,train_count);
                    for (int bin=1;bin<=time_bins;++bin) {
                        const double count=validation.GetBinContent(energy_bin,bin);
                        if (!count) continue;
                        const double dt=validation.GetYaxis()->GetBinCenter(bin);
                        raw.Fill(dt,count);
                        centered.Fill(dt-model.mean,count);
                        if (ana::si_reco::cfd_time_ns.contains(dt)) old+=count;
                        if (std::abs(dt-model.mean)<=3*model.sigma) three+=count;
                        if (std::abs(dt-model.mean)<=4*model.sigma) four+=count;
                    }
                }
            }
            center_map.Divide(&weights);
            width_map.Divide(&weights);
            for (auto* hist:{&raw,&centered}) {
                for (int bin=0;bin<=time_bins+1;++bin) hist->SetBinError(bin,std::sqrt(hist->GetBinContent(bin)));
                hist->SetStats(false);
            }
            double raw_chi2=0,centered_chi2=0;
            int raw_ndf=0,centered_ndf=0;
            const auto raw_fit=fit_peak(raw,false,raw_chi2,raw_ndf);
            const auto centered_fit=fit_peak(centered,false,centered_chi2,centered_ndf);
            summary<<selection<<'\t'<<segment+1<<'\t'<<total<<'\t'<<covered<<'\t'
                <<(raw_fit.valid?raw_fit.mean:NAN)<<'\t'<<(raw_fit.valid?raw_fit.sigma:NAN)<<'\t'
                <<(centered_fit.valid?centered_fit.mean:NAN)<<'\t'<<(centered_fit.valid?centered_fit.sigma:NAN)<<'\t'
                <<old<<'\t'<<three<<'\t'<<four<<'\t'<<raw_chi2<<'\t'<<raw_ndf<<'\t'<<centered_chi2<<'\t'<<centered_ndf<<'\n';
            TCanvas canvas(Form("c_time_sel%d_seg%d",selection,segment+1),Form("Seg%d: %s",segment+1,labels[selection]),1300,950);
            canvas.Divide(2,2);
            canvas.cd(1)->SetLogz();
            canvas.cd(1)->SetRightMargin(.15);
            channel_time.SetStats(false);
            channel_time.SetTitle(Form("Seg%d: %s;Junction channel;t_{J}-t_{O} [ns]",segment+1,labels[selection]));
            channel_time.GetYaxis()->SetRangeUser(-100,100);
            channel_time.Draw("COLZ");
            canvas.cd(2)->SetLeftMargin(.13);
            raw.SetLineColor(kBlue+1);
            centered.SetLineColor(kRed);
            raw.GetXaxis()->SetRangeUser(-12,12);
            raw.SetMaximum(1.15*std::max(raw.GetMaximum(),centered.GetMaximum()));
            raw.Draw("HIST");
            centered.Draw("HIST SAME");
            TF1 raw_curve("f_raw_display","gaus",raw_fit.mean-30,raw_fit.mean+30);
            TF1 centered_curve("f_centered_display","gaus",centered_fit.mean-30,centered_fit.mean+30);
            raw_curve.SetParameters(raw_fit.amplitude,raw_fit.mean,raw_fit.sigma);
            centered_curve.SetParameters(centered_fit.amplitude,centered_fit.mean,centered_fit.sigma);
            raw_curve.SetLineColor(kBlue+1);
            centered_curve.SetLineColor(kRed);
            raw_curve.SetLineStyle(2);
            centered_curve.SetLineStyle(2);
            if (raw_fit.valid) raw_curve.Draw("SAME");
            if (centered_fit.valid) centered_curve.Draw("SAME");
            TLegend legend(.51,.68,.9,.9);
            legend.AddEntry(&raw,Form("Original: #sigma %.2f ns",raw_fit.sigma),"l");
            legend.AddEntry(&centered,Form("Centered: #sigma %.2f ns",centered_fit.sigma),"l");
            legend.Draw();
            std::vector<std::unique_ptr<TBox>> empty_bins;
            for (int panel=0;panel<2;++panel) {
                canvas.cd(3+panel)->SetRightMargin(.17);
                auto* map=panel==0?&center_map:&width_map;
                map->SetStats(false);
                map->Draw("COLZ");
                // White cells denote regions without a valid local fit.
                for (int x=1;x<=16;++x) for (int y=1;y<=25;++y) {
                    if (weights.GetBinContent(x,y)>0) continue;
                    auto box=std::make_unique<TBox>(map->GetXaxis()->GetBinLowEdge(x),map->GetYaxis()->GetBinLowEdge(y),
                        map->GetXaxis()->GetBinUpEdge(x),map->GetYaxis()->GetBinUpEdge(y));
                    box->SetFillColor(kWhite);
                    box->SetLineColor(kWhite);
                    box->Draw();
                    empty_bins.push_back(std::move(box));
                }
            }
            canvas.SaveAs(Form("output/figures/event0307_time_gate_%s_seg%d.png",selection==0?"all":"energy3sigma",segment+1));
            output.cd();
            raw.Write();
            centered.Write();
            channel_time.Write();
            center_map.Write();
            width_map.Write();
            canvas.Write();
            weights.SetDirectory(nullptr);
        }
    }
    for (auto& pair:samples) for (auto& selection:pair.hist) for (auto& hist:selection) hist->Write();
    std::cout<<"Saved timing study ROOT file, models, summary and eight images"<<std::endl;
}
