// .x macro/diagnose_seg3_calibration_change.C+("../analysis/rootfile/event0307.root",5000000)
// Isolate calibration effects on stored, previously accepted Seg3 J1-O1 particles.
#include "../silicon_reconstruction.hpp"
#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLine.h>
#include <fstream>
#include <iostream>
#include <sstream>
#include <map>
#include <array>
#include <cmath>
#include <stdexcept>

void diagnose_seg3_calibration_change(const char* input_file="../analysis/rootfile/event0307.root",Long64_t max_entries=5000000)
{
    std::map<std::pair<int,int>,std::pair<double,double>> coefficients;
    std::ifstream input("calib/silicon/param/current/calib_param.txt");
    for(std::string line;std::getline(input,line);){
        std::istringstream row(line);int m,c,s;double a,b;
        if(row>>m>>c>>s>>a>>b && s==0)coefficients[{m,c}]={a,b};
    }
    TFile file(input_file);auto* tree=file.Get<TTree>("tree");
    std::vector<int> *module=nullptr,*channel=nullptr,*seg=nullptr,*ch=nullptr,*j=nullptr,*neighbor=nullptr,*o=nullptr;
    std::vector<unsigned short>* adc=nullptr;std::vector<double>* energy=nullptr;
    std::vector<bool> *gs=nullptr,*excited=nullptr;
    tree->SetBranchStatus("*",false);
    auto bind=[&](const char* n,auto* p){
        if(!tree->GetBranch(n))throw std::runtime_error(n);
        tree->SetBranchStatus(n,true);tree->SetBranchAddress(n,p);
    };
    bind("module_si",&module);bind("channel_si",&channel);bind("seg_si",&seg);bind("ch_si",&ch);
    bind("adc_hard",&adc);bind("energy_hard",&energy);bind("junction_index_si",&j);
    bind("junction_neighbor_index_si",&neighbor);bind("ohmic_index_si",&o);
    bind("kinema_gate_gs_si",&gs);bind("kinema_gate_4p44_si",&excited);
    TH1D* residuals[2][2];
    const char* labels[]{"Ground state","4.44 MeV state"};
    for(int state=0;state<2;++state)for(int mode=0;mode<2;++mode){
        residuals[state][mode]=new TH1D(Form("h_residual_s%d_mode%d",state,mode),
            Form("Seg3 stored J1-O1: %s;E_{J}-E_{O} [MeV];Previously accepted particles",labels[state]),160,-.4,.4);
        residuals[state][mode]->SetDirectory(nullptr);residuals[state][mode]->SetStats(false);
        residuals[state][mode]->SetLineColor(mode==0?kBlue:kRed);
    }
    Long64_t total[2][16]{},old_pass[2][16]{},new_pass[2][16]{};
    double shifts[2][16]{};
    const auto entries=std::min(max_entries,tree->GetEntries());
    for(Long64_t row=0;row<entries;++row){
        if(tree->GetEntry(row)<=0)throw std::runtime_error("Read failure");
        int nj=0,no=0;
        for(size_t h=0;h<seg->size();++h){if(seg->at(h)==3)++nj;if(seg->at(h)==5 && ch->at(h)/4==2)++no;}
        if(nj!=1 || no!=1)continue;
        for(size_t p=0;p<j->size();++p){
            const int a=j->at(p),b=o->at(p);
            if(seg->at(a)!=3 || neighbor->at(p)>=0)continue;
            const auto ca=coefficients.find({module->at(a),channel->at(a)});
            const auto cb=coefficients.find({module->at(b),channel->at(b)});
            if(ca==coefficients.end() || cb==coefficients.end())continue;
            const double old_residual=energy->at(a)-energy->at(b);
            const double new_residual=ca->second.first+ca->second.second*adc->at(a)
                                     -cb->second.first-cb->second.second*adc->at(b);
            for(int state=0;state<2;++state){
                if(!(state==0?gs->at(p):excited->at(p)))continue;
                const int strip=ch->at(a);++total[state][strip];
                old_pass[state][strip]+=ana::si_reco::single_energy_mev.contains(old_residual);
                new_pass[state][strip]+=ana::si_reco::single_energy_mev.contains(new_residual);
                shifts[state][strip]+=new_residual-old_residual;
                residuals[state][0]->Fill(old_residual);residuals[state][1]->Fill(new_residual);
            }
        }
    }
    std::ofstream report("rootfile/event0307_seg3_calibration_diagnosis.txt");
    report<<"Source first "<<entries<<" entries. Stored alpha+kinema particles, Seg3 exactly J1 O1.\n"
          <<"No re-pairing, no timing or XYZ change. Recompute energy only from same ADC values.\n"
          <<"state ch particles old_energy_pass new_energy_pass retained_percent mean_residual_shift_MeV\n";
    for(int state=0;state<2;++state)for(int c=0;c<16;++c)if(total[state][c])
        report<<state<<' '<<c<<' '<<total[state][c]<<' '<<old_pass[state][c]<<' '<<new_pass[state][c]<<' '
              <<100.0*new_pass[state][c]/total[state][c]<<' '<<shifts[state][c]/total[state][c]<<'\n';
    auto* canvas=new TCanvas("c_seg3_calibration_change","Seg3 calibration-only change",1100,550);canvas->Divide(2,1);
    for(int state=0;state<2;++state){
        canvas->cd(state+1)->SetLeftMargin(.15);auto* previous=residuals[state][0];
        previous->SetMaximum(1.35*std::max(previous->GetMaximum(),residuals[state][1]->GetMaximum()));
        previous->Draw("HIST");residuals[state][1]->Draw("HIST SAME");
        auto* legend=new TLegend(.52,.75,.9,.9);legend->AddEntry(previous,"Stored run0325","l");
        legend->AddEntry(residuals[state][1],"Current (run0079)","l");legend->Draw();
        for(double cut:{-.09,.09}){auto* line=new TLine(cut,0,cut,previous->GetMaximum()*.7);line->SetLineStyle(2);line->Draw();}
    }
    canvas->SaveAs("output/figures/event0307_seg3_calibration_change.png");
    TFile output("rootfile/event0307_seg3_calibration_diagnosis.root","RECREATE");
    for(auto& state:residuals)for(auto* h:state)h->Write();canvas->Write();
    report.close();std::ifstream results("rootfile/event0307_seg3_calibration_diagnosis.txt");std::cout<<results.rdbuf();
}
