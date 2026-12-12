// .x macro/check_ground_state_geometry.C("rootfile/event0178.root")
// Recompute excitation with the configured geometry without using the stored g.s. gate.
#include "fit_silicon_center_distance.C"
#include <TLine.h>
void check_ground_state_geometry(const char* input_file="rootfile/event0178.root")
{
    TFile input(input_file);auto* tree=input.Get<TTree>("tree");
    if(!tree)throw std::runtime_error("Missing tree");
    const bool input_right_handed = ana::silicon_coordinates::file_is_right_handed(input);
    std::vector<double> *radius=nullptr,*phi=nullptr,*energy=nullptr;
    std::vector<bool> *alpha=nullptr,*jm=nullptr,*om=nullptr;
    std::vector<int> *j=nullptr,*neighbor=nullptr,*segment=nullptr;
    tree->SetBranchStatus("*",false);
    auto bind=[&](const char* n,auto* value){
        if(!tree->GetBranch(n))throw std::runtime_error(n);
        tree->SetBranchStatus(n,true);tree->SetBranchAddress(n,value);
    };
    bind("reco_radius_mm_si",&radius);bind("reco_phi_rad_si",&phi);bind("reco_energy_mev_si",&energy);
    bind("alpha_gate_si",&alpha);bind("junction_merged_si",&jm);bind("ohmic_merged_si",&om);
    bind("junction_index_si",&j);bind("junction_neighbor_index_si",&neighbor);bind("seg_si",&segment);
    std::array<TH1D*,5> histograms;
    for(int i=0;i<5;++i){
        histograms[i]=new TH1D(Form("h_gs_geometry_%d",i),i==0 ? "Ground state, new geometry;Excitation energy [MeV];Particles / 0.01 MeV" : Form("Seg%d;Excitation energy [MeV];Particles / 0.01 MeV",i),300,-1.5,1.5);
        histograms[i]->SetDirectory(nullptr);histograms[i]->SetStats(false);
    }
    for(Long64_t row=0;row<tree->GetEntries();++row){
        if(tree->GetEntry(row)<=0)throw std::runtime_error("Read failure");
        for(size_t p=0;p<energy->size();++p){
            phi->at(p) = ana::silicon_coordinates::stored_phi_rad(phi->at(p), input_right_handed);
            // Match the clean-particle selection used in the distance scan.
            if(!alpha->at(p) || jm->at(p) || om->at(p) || neighbor->at(p)>=0)continue;
            const double angle=center_distance_check::theta(radius->at(p),phi->at(p),
                ana::carbon12::detector_x_mm,ana::carbon12::detector_y_mm,ana::carbon12::detector_z_mm);
            if(angle<30 || angle>50)continue;
            const double ex=center_distance_check::excitation(energy->at(p),angle);
            if(!std::isfinite(ex) || ex< -1.5 || ex>=1.5)continue;
            histograms[0]->Fill(ex);histograms.at(segment->at(j->at(p)))->Fill(ex);
        }
    }
    const std::filesystem::path source(input_file);
    const auto prefix=(source.parent_path()/(source.stem().string()+"_gs_new_geometry")).string();
    std::ofstream report(prefix+".txt");
    report<<"Coordinate system: right-handed X left, Y up, Z downstream.\n";
    report<<"Source "<<input_file<<"; alpha gate, unmerged particles, no radial sharing, theta_lab 30-50 deg; no stored kinematic gate.\n"
          <<"Geometry x="<<ana::carbon12::detector_x_mm<<" y="<<ana::carbon12::detector_y_mm<<" z="<<ana::carbon12::detector_z_mm<<" mm\n"
          <<"segment particles peak_MeV statistical_error_MeV sigma_MeV\n";
    for(int i=0;i<5;++i){
        auto* h=histograms[i];h->GetXaxis()->SetRangeUser(-.5,.5);
        const double center=h->GetBinCenter(h->GetMaximumBin());h->GetXaxis()->SetRange(0,0);
        auto* fit=new TF1(Form("f_gs_%d",i),"gaus(0)+pol1(3)",center-.25,center+.25);
        fit->SetParameters(h->GetMaximum(),center,.08,0,0);
        fit->SetParLimits(0,0,1e9);fit->SetParLimits(1,center-.15,center+.15);fit->SetParLimits(2,.015,.25);
        if(int(h->Fit(fit,"QRS"))!=0)throw std::runtime_error("Ground state fit failed");
        report<<i<<' '<<h->GetEntries()<<' '<<fit->GetParameter(1)<<' '<<fit->GetParError(1)<<' '<<fit->GetParameter(2)<<'\n';
        h->GetXaxis()->SetRangeUser(-.6,.6);
    }
    auto* canvas=new TCanvas("c_gs_new_geometry","Ground-state geometry check",1200,800);canvas->Divide(3,2);
    for(int i=0;i<5;++i){
        canvas->cd(i+1)->SetLeftMargin(.15);histograms[i]->Draw("HIST");
        histograms[i]->GetFunction(Form("f_gs_%d",i))->Draw("SAME");
        auto* zero=new TLine(0,0,0,histograms[i]->GetMaximum());zero->SetLineStyle(2);zero->SetLineColor(kBlue);zero->Draw();
    }
    canvas->SaveAs((prefix+".png").c_str());
    TFile output((prefix+".root").c_str(),"RECREATE");for(auto* h:histograms)h->Write();canvas->Write();
    report.close();std::ifstream results(prefix+".txt");std::cout<<results.rdbuf();
}
