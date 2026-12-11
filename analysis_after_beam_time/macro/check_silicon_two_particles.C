// .x macro/check_silicon_two_particles.C("rootfile/event0178.root")
// Diagnostic: exactly three positive finite silicon deposits in the whole event.
#include "../silicon_reconstruction.hpp"
#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TLine.h>
#include <TNamed.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <cmath>
#include <stdexcept>

void check_silicon_two_particles(const char* input_file="rootfile/event0178.root")
{
    TFile input(input_file);
    auto* tree=input.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Missing tree");
    std::vector<int> *seg=nullptr, *ch=nullptr;
    std::vector<double> *energy=nullptr, *ts=nullptr, *timing=nullptr;
    tree->SetBranchStatus("*",false);
    auto bind=[&](const char* name, auto* ptr) {
        if (!tree->GetBranch(name)) throw std::runtime_error(name);
        tree->SetBranchStatus(name,true);
        tree->SetBranchAddress(name,ptr);
    };
    bind("seg_si",&seg); bind("ch_si",&ch); bind("energy_hard",&energy);
    bind("ts_corr_ns_si",&ts); bind("timing_ns_si",&timing);
    auto* residual=new TH1D("h_j2_o1_residual","Nonadjacent J2 O1;Junction sum - Ohmic [MeV];Events",800,-10,10);
    auto* inverse=new TH1D("h_j1_o2_residual","J1 nonadjacent O2;Junction - Ohmic sum [MeV];Events",800,-10,10);
    residual->SetDirectory(nullptr); inverse->SetDirectory(nullptr);
    auto* correlation=new TH2D("h_j2_o1_energy","Nonadjacent J2 O1;Ohmic energy [MeV];Junction sum [MeV]",250,0,25,250,0,25);
    auto* reverse=new TH2D("h_j1_o2_energy","J1 nonadjacent O2;Ohmic sum [MeV];Junction energy [MeV]",250,0,25,250,0,25);
    correlation->SetDirectory(nullptr); reverse->SetDirectory(nullptr);
    Long64_t topology[2]{}, energy_pass[2]{}, time_pass[2]{}, both[2]{};
    Long64_t silicon_events=0;
    auto time_matches=[&](int j,int o) {
        const double dt=ts->at(j)-ts->at(o);
        const bool fine=std::isfinite(timing->at(j)) && timing->at(j)>=0
            && std::isfinite(timing->at(o)) && timing->at(o)>=0;
        return fine ? ana::si_reco::cfd_time_ns.contains(dt+timing->at(j)-timing->at(o))
                    : ana::si_reco::timestamp_ns.contains(dt);
    };
    for (Long64_t entry=0;entry<tree->GetEntries();++entry) {
        if (tree->GetEntry(entry)<=0) throw std::runtime_error("Read failure");
        std::vector<int> j,o;
        for (std::size_t hit=0;hit<seg->size();++hit) {
            if (!std::isfinite(energy->at(hit)) || energy->at(hit)<=0) continue;
            if (seg->at(hit)>=1 && seg->at(hit)<=4) j.push_back(hit);
            else if (seg->at(hit)==5) o.push_back(hit);
        }
        if (!j.empty() || !o.empty()) ++silicon_events;
        int type=-1;
        if (j.size()==2 && o.size()==1 && seg->at(j[0])==seg->at(j[1])
            && std::abs(ch->at(j[0])-ch->at(j[1]))>1
            && ch->at(o[0])/4==seg->at(j[0])-1) type=0;
        if (j.size()==1 && o.size()==2) {
            const int gap=std::abs(ch->at(o[0])-ch->at(o[1]));
            if (gap>1 && gap<15 && ch->at(o[0])/4==seg->at(j[0])-1
                && ch->at(o[1])/4==seg->at(j[0])-1) type=1;
        }
        if (type<0) continue;
        ++topology[type];
        double ej=0,eo=0;
        for (int h:j) ej+=energy->at(h);
        for (int h:o) eo+=energy->at(h);
        (type==0 ? correlation : reverse)->Fill(eo,ej);
        (type==0 ? residual : inverse)->Fill(ej-eo);
        const bool matches_energy=std::abs(ej-eo)<=0.12;
        bool matches_time=true;
        for (int a:j) for (int b:o) matches_time=matches_time && time_matches(a,b);
        if (matches_energy) ++energy_pass[type];
        if (matches_time) ++time_pass[type];
        if (matches_energy && matches_time) ++both[type];
    }
    const std::filesystem::path source(input_file);
    const auto prefix=(source.parent_path()/(source.stem().string()+"_two_particles")).string();
    std::ofstream log(prefix+".txt");
    log << "Total entries " << tree->GetEntries() << "; silicon events " << silicon_events << '\n';
    log << "Exactly three positive finite hits; nonadjacent; same sector. Energy tolerance +/-0.12 MeV.\n";
    for (int type=0;type<2;++type)
        log << (type==0 ? "J2 O1" : "J1 O2") << ": topology=" << topology[type]
            << " energy=" << energy_pass[type] << " time=" << time_pass[type] << " both=" << both[type] << '\n';
    log.close();
    std::ifstream report(prefix+".txt"); std::cout << report.rdbuf();
    auto* canvas=new TCanvas("c_two_particles","Two-particle diagnostics",1100,850);
    canvas->Divide(2,2);
    canvas->cd(1); correlation->Draw("COLZ");
    canvas->cd(2); reverse->Draw("COLZ");
    canvas->cd(3); residual->Draw("HIST");
    canvas->cd(4); inverse->Draw("HIST");
    canvas->SaveAs((prefix+".png").c_str());
    TFile output((prefix+".root").c_str(),"RECREATE");
    correlation->Write(); reverse->Write(); residual->Write(); inverse->Write(); canvas->Write();
}
