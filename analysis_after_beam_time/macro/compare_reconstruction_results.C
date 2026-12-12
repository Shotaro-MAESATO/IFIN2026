// Compare detector reconstruction rates without alpha, kinematics or dead-strip cuts.
// Denominator: every built tree entry. Numerator: entries with >=1 reconstructed particle.
#include <TFile.h>
#include <TTree.h>
#include <TParameter.h>
#include <TNamed.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <stdexcept>

namespace reconstruction_rate_comparison {
struct Summary {
    Long64_t events=0,accepted=0,particles=0,ambiguous=0,ambiguous_only=0,silicon_events=0;
};
Summary summarize(const char* path,TH1D& multiplicity,std::ostream& report)
{
    TFile file(path);
    auto* tree=file.Get<TTree>("tree");
    if(!tree)throw std::runtime_error(std::string("Missing tree: ")+path);
    std::vector<double>* energies=nullptr;
    std::vector<int>* statuses=nullptr;
    int size=0;
    tree->SetBranchStatus("*",false);
    for(auto name:{"reco_energy_mev_si","reco_status_by_segment_si","event_size_si"}){
        if(!tree->GetBranch(name))throw std::runtime_error(name);
        tree->SetBranchStatus(name,true);
    }
    tree->SetBranchAddress("reco_energy_mev_si",&energies);
    tree->SetBranchAddress("reco_status_by_segment_si",&statuses);
    tree->SetBranchAddress("event_size_si",&size);
    Summary summary;summary.events=tree->GetEntries();
    for(Long64_t entry=0;entry<summary.events;++entry){
        if(tree->GetEntry(entry)<=0)throw std::runtime_error("Read failure");
        const bool reconstructed=!energies->empty();
        bool ambiguous=false;for(int status:*statuses)ambiguous|=status==2;
        summary.accepted+=reconstructed;summary.particles+=energies->size();
        summary.ambiguous+=ambiguous;summary.ambiguous_only+=ambiguous&&!reconstructed;
        summary.silicon_events+=size>0;multiplicity.Fill(energies->size());
    }
    report<<"Source "<<path<<'\n';
    for(const char* name:{"silicon_calibration_file","silicon_energy_gate_scheme","silicon_energy_gate_model"}){
        if(auto* value=file.Get<TNamed>(name))report<<name<<' '<<value->GetTitle()<<'\n';
    }
    for(const char* name:{"trigger_before_ns","trigger_after_ns","silicon_detector_x_mm","silicon_detector_y_mm","silicon_detector_z_mm"}){
        if(auto* value=file.Get<TParameter<double>>(name))report<<name<<' '<<value->GetVal()<<'\n';
    }
    if(auto* alignment=file.Get<TParameter<int>>("apply_module_time_offsets"))report<<"apply_module_time_offsets "<<alignment->GetVal()<<'\n';
    report<<"Events "<<summary.events<<"\nEvents with >=1 reconstructed particle "<<summary.accepted
          <<"\nReconstruction percent "<<100.*summary.accepted/summary.events
          <<"\nParticles "<<summary.particles<<"\nEvents with silicon hits "<<summary.silicon_events
          <<"\nEvents with ambiguous segment "<<summary.ambiguous<<"\nAmbiguous without reconstructed particles "<<summary.ambiguous_only<<"\n\n";
    return summary;
}
}

void compare_reconstruction_results(
    const char* old_path="rootfile/event0178.root",
    const char* new_path="rootfile/event0178_segment_pattern.root",
    const char* output_prefix="rootfile/event0178_reconstruction_comparison")
{
    using namespace reconstruction_rate_comparison;
    std::ofstream report(std::string(output_prefix)+".txt");
    report<<std::setprecision(12)<<"Fraction = built events with >=1 reconstructed silicon particle / all built events. No physics selection.\n\n";
    TH1D old_multi("h_old_particle_count","Previous reconstruction;Reconstructed particles per event;Built events",13,-.5,12.5);
    TH1D new_multi("h_new_particle_count","Segment-pattern reconstruction;Reconstructed particles per event;Built events",13,-.5,12.5);
    old_multi.SetDirectory(nullptr);new_multi.SetDirectory(nullptr);
    const auto old=summarize(old_path,old_multi,report);
    const auto current=summarize(new_path,new_multi,report);
    report<<"Change in reconstructed events "<<current.accepted-old.accepted
          <<"\nRate change percentage points "<<100.*current.accepted/current.events-100.*old.accepted/old.events
          <<"\nRelative rate change percent "<<100.*((double(current.accepted)/current.events)/(double(old.accepted)/old.events)-1)<<'\n';
    if(old.events!=current.events)report<<"Built event counts differ: comparison includes event-build changes; not an event-by-event transition count.\n";
    TFile output((std::string(output_prefix)+".root").c_str(),"RECREATE");
    TH1D rates("h_reconstructed_event_fraction","Events with reconstructed silicon particles;Reconstruction;Built events [%]",2,.5,2.5);
    rates.SetStats(false);rates.SetMinimum(0);rates.SetMaximum(100);
    const Summary values[]{old,current};
    for(int i=0;i<2;++i){double p=double(values[i].accepted)/values[i].events;
        rates.SetBinContent(i+1,100*p);rates.SetBinError(i+1,100*std::sqrt(p*(1-p)/values[i].events));
        rates.GetXaxis()->SetBinLabel(i+1,i==0?"Previous":"Segment x pattern");}
    TCanvas canvas("c_reconstruction_rates","Reconstructed event fraction",900,650);
    canvas.SetLeftMargin(.14);rates.SetFillColor(kAzure-9);rates.Draw("HIST TEXT0");
    canvas.SaveAs("output/figures/event0178_reconstruction_comparison.png");
    rates.Write();old_multi.Write();new_multi.Write();canvas.Write();
    report.close();std::ifstream text(std::string(output_prefix)+".txt");std::cout<<text.rdbuf();
}
