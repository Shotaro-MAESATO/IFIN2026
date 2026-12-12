// Plot state-selected theta versus adopted particle energy using stored particle flags.
// Use the same dead-strip mask as carbon12_strip_angular_distribution.C.
#include "carbon12_angular_distribution.C"
#include <TCanvas.h>
#include <TH2D.h>
#include <TTree.h>

void plot_state_angle_energy(const char* input_path="rootfile/event0178_segment_pattern.root")
{
    TFile input(input_path);
    auto* tree=input.Get<TTree>("tree");
    auto* original=input.Get<TH2D>("analysis/kinematics/kinema_alpha");
    if(!tree || !original)throw std::runtime_error("Missing tree or kinematics histogram");
    std::array<std::unique_ptr<TH2D>,2> hist;
    for(int state=0;state<2;++state){
        hist[state].reset(static_cast<TH2D*>(original->Clone(Form("h_state_kinema_%d",state))));
        hist[state]->SetDirectory(nullptr);hist[state]->Reset();hist[state]->GetListOfFunctions()->Delete();
        hist[state]->SetTitle(Form("%s: alpha + kinema gate;#theta_{lab} [deg];Adopted particle energy [MeV]",state==0?"^{12}C g.s.":"^{12}C 4.44 MeV"));
    }
    std::vector<double> *theta=nullptr,*energy=nullptr;
    std::vector<bool> *gs=nullptr,*excited=nullptr;
    std::vector<int> *seg=nullptr,*ch=nullptr,*j=nullptr,*n=nullptr,*o=nullptr,*on=nullptr;
    tree->SetBranchStatus("*",false);
    auto bind=[&](const char* name,auto* address){
        if(!tree->GetBranch(name))throw std::runtime_error(name);
        tree->SetBranchStatus(name,true);tree->SetBranchAddress(name,address);
    };
    bind("theta_deg_si",&theta);bind("reco_energy_mev_si",&energy);
    bind("kinema_gate_gs_si",&gs);bind("kinema_gate_4p44_si",&excited);
    bind("seg_si",&seg);bind("ch_si",&ch);bind("junction_index_si",&j);
    bind("junction_neighbor_index_si",&n);bind("ohmic_index_si",&o);bind("ohmic_neighbor_index_si",&on);
    Long64_t counts[2]{};
    for(Long64_t entry=0;entry<tree->GetEntries();++entry){
        if(tree->GetEntry(entry)<=0)throw std::runtime_error("Read failure");
        for(size_t p=0;p<theta->size();++p){
            if(!std::isfinite(theta->at(p)) || theta->at(p)<30 || theta->at(p)>50)continue;
            auto dead=[&](int hit){return hit>=0 && carbon12_angles::is_dead(seg->at(hit),ch->at(hit));};
            if(dead(j->at(p)) || dead(n->at(p)) || dead(o->at(p)) || dead(on->at(p)))continue;
            const bool pass[]{gs->at(p),excited->at(p)};
            for(int state=0;state<2;++state)if(pass[state]){hist[state]->Fill(theta->at(p),energy->at(p));++counts[state];}
        }
    }
    TFile output("rootfile/event0178_state_angle_energy.root","RECREATE");
    TCanvas canvas("c_state_angle_energy","State-selected angular correlations",1300,600);canvas.Divide(2,1);
    for(int state=0;state<2;++state){
        canvas.cd(state+1)->SetLeftMargin(.13);canvas.cd(state+1)->SetRightMargin(.15);canvas.cd(state+1)->SetLogz();
        hist[state]->SetStats(false);hist[state]->GetXaxis()->SetRangeUser(30,50);hist[state]->GetYaxis()->SetRangeUser(8,25);
        hist[state]->Draw("COLZ");hist[state]->Write();
    }
    canvas.SaveAs("output/figures/event0178_state_angle_energy.png");canvas.Write();
    std::cout<<"State-selected particles after dead mask: gs="<<counts[0]<<" 4.44="<<counts[1]<<std::endl;
}
