// .x macro/reanalyze_silicon_angular_candidates.C+("../analysis/rootfile/event0307.root","rootfile/event0307_angular_candidates.root")
// Reuse existing built-event boundaries and waveform-derived Amax/timing.
// Fourth argument true reuses energy_hard directly; false applies the configured ADC calibration.
// Output tree contains only events with alpha + gs/4.44 candidates; source_entry identifies the original event.
#include "../silicon_reconstruction.cpp"
#include "../carbon12_analysis.hpp"
#include "../analysis_config.hpp"
#include "../inc/detector_lookup.hpp"
#include "../inc/detector_type.hpp"
#include <TFile.h>
#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>
#include <fstream>
#include <sstream>
#include <map>
#include <iostream>
#include <limits>
#include <stdexcept>

void reanalyze_silicon_angular_candidates(
    const char* input_file="../analysis/rootfile/event0307.root",
    const char* output_file="rootfile/event0307_angular_candidates.root", Long64_t max_entries=0,
    bool use_saved_energy=false)
{
    const auto lut=ana::load_all_module_luts("lut/modules.txt");
    std::map<ana::ModuleChannel,std::pair<double,double>> calibrations;
    if (!use_saved_energy) {
    std::ifstream calibration(ana::analysis_config::silicon_calibration);
    if(!calibration)throw std::runtime_error("Missing current silicon calibration");
    for(std::string line;std::getline(calibration,line);){
        if(line.empty() || line[0]=='#' || line.rfind("module",0)==0)continue;
        std::istringstream row(line);int module,channel,status;std::string offset,slope;
        if(!(row>>module>>channel>>status>>offset>>slope))throw std::runtime_error("Invalid calibration row");
        if(status!=0)continue;
        const double a=std::stod(offset),b=std::stod(slope);
        if(!std::isfinite(a) || !std::isfinite(b) || b<=0)throw std::runtime_error("Invalid calibration coefficient");
        calibrations[{module,channel}]={a,b};
    }
    }
    TFile input(input_file);
    auto* source=input.Get<TTree>("tree");
    if(!source || input.IsZombie())throw std::runtime_error("Missing source tree");
    auto* current=input.Get<TH1>("beam/h_current");
    if(!current)throw std::runtime_error("Missing source beam monitor");
    std::unique_ptr<TH1> beam(static_cast<TH1*>(current->Clone("h_current")));beam->SetDirectory(nullptr);
    std::vector<int> *module=nullptr,*channel=nullptr;
    std::vector<UShort_t>* adc=nullptr;
    std::vector<double> *amax=nullptr,*ts=nullptr,*timing=nullptr,*saved_energy=nullptr;
    source->SetBranchStatus("*",false);
    auto bind=[&](const char* name,auto* value){
        if(!source->GetBranch(name))throw std::runtime_error(std::string("Missing source branch: ")+name);
        source->SetBranchStatus(name,true);
        if(source->SetBranchAddress(name,value)<0)throw std::runtime_error(name);
    };
    bind("module_si",&module);bind("channel_si",&channel);bind("adc_hard",&adc);
    bind("amax",&amax);bind("ts_corr_ns_si",&ts);bind("timing_ns_si",&timing);
    if(use_saved_energy)bind("energy_hard",&saved_energy);
    ana::si_reco::Reconstruction reconstruction;
    ana::Carbon12Analysis physics;
    TFile output(output_file,"RECREATE");
    if(output.IsZombie())throw std::runtime_error("Cannot create candidate output");
    TTree tree("tree","Selected angular-distribution candidates from reanalyzed silicon hits");
    tree.SetAutoFlush(10000);tree.SetMaxVirtualSize(32*1024*1024);
    Long64_t source_entry=0;
    std::vector<int> segment,strip,junction,neighbor,ohmic,ohmic_neighbor;
    std::vector<double> theta,phi,excitation,particle_energy;
    std::vector<bool> gs,excited;
    tree.Branch("source_entry",&source_entry,"source_entry/L");
    tree.Branch("seg_si",&segment);tree.Branch("ch_si",&strip);
    tree.Branch("junction_index_si",&junction);tree.Branch("junction_neighbor_index_si",&neighbor);
    tree.Branch("ohmic_index_si",&ohmic);tree.Branch("ohmic_neighbor_index_si",&ohmic_neighbor);
    tree.Branch("theta_deg_si",&theta);tree.Branch("phi_deg_si",&phi);
    tree.Branch("excitation_mev_si",&excitation);tree.Branch("reco_energy_mev_si",&particle_energy);
    tree.Branch("kinema_gate_gs_si",&gs);tree.Branch("kinema_gate_4p44_si",&excited);
    std::vector<ana::si_reco::Strip> hits;
    std::vector<size_t> input_indices;
    Long64_t successful_events=0,all_particles=0,selected_events=0,selected_counts[2]{};
    Long64_t missing_calibration_hits=0,status_counts[6]{},multiplicity[4]{};
    const Long64_t entries=max_entries>0 ? std::min(max_entries,source->GetEntries()) : source->GetEntries();
    for(source_entry=0;source_entry<entries;++source_entry){
        if(source_entry%5000000==0)std::cout<<"Reanalyzing "<<source_entry<<"/"<<entries<<std::endl;
        if(source->GetEntry(source_entry)<=0)throw std::runtime_error("Input read failure");
        const auto count=module->size();
        if(channel->size()!=count || adc->size()!=count || amax->size()!=count || ts->size()!=count || timing->size()!=count)
            throw std::runtime_error("Source silicon hit dimensions differ");
        if(use_saved_energy && saved_energy->size()!=count)
            throw std::runtime_error("Saved energy dimensions differ from input hits");
        hits.clear();input_indices.clear();segment.clear();strip.clear();
        for(size_t h=0;h<count;++h){
            const ana::ModuleChannel key{module->at(h),channel->at(h)};
            const auto mapped=lut.find(key);
            if(mapped==lut.end() || mapped->second.detector_type!=static_cast<int>(ana::DetectorType::Silicon))continue;
            const auto& address=mapped->second;
            const auto coefficients=calibrations.find(key);
            double energy=ana::missing_value;
            if(use_saved_energy)energy=saved_energy->at(h);
            else if(coefficients!=calibrations.end())energy=coefficients->second.first+coefficients->second.second*adc->at(h);
            else ++missing_calibration_hits;
            hits.push_back({address.detector_seg,address.detector_ch,energy,ts->at(h),timing->at(h)});
            input_indices.push_back(h);segment.push_back(address.detector_seg);strip.push_back(address.detector_ch);
        }
        const auto result=reconstruction.analyze(hits);
        ++status_counts[static_cast<int>(result.status)];
        if(result.particles.empty())continue;
        ++successful_events;all_particles+=result.particles.size();
        int per_segment[4]{};
        junction.clear();neighbor.clear();ohmic.clear();ohmic_neighbor.clear();
        theta.clear();phi.clear();excitation.clear();particle_energy.clear();gs.clear();excited.clear();
        for(const auto& part:result.particles){
            ++per_segment[hits[part.junction].segment-1];
            const int leading=part.neighbor>=0 && hits[part.neighbor].energy>hits[part.junction].energy ? part.neighbor:part.junction;
            ana::ReconstructedParticle particle;
            particle.junction_index=part.junction;particle.junction_neighbor_index=part.neighbor;
            particle.ohmic_index=part.ohmic;particle.ohmic_neighbor_index=part.ohmic_neighbor;
            particle.leading_junction_index=leading;
            const auto original=input_indices.at(leading);
            particle.module=module->at(original);particle.input_channel=channel->at(original);
            particle.segment=hits[leading].segment;particle.channel=hits[leading].channel;
            particle.energy_mev=part.energy_mev;
            particle.leading_energy_mev=hits[leading].energy;
            particle.junction_energy_mev=part.junction_merged ? ana::missing_value:part.energy_mev;
            particle.ohmic_energy_mev=part.ohmic_merged ? ana::missing_value:hits[part.ohmic].energy;
            particle.junction_merged=part.junction_merged;particle.ohmic_merged=part.ohmic_merged;
            particle.energy_from_ohmic=part.energy_from_ohmic;
            particle.radius_mm=part.radius_mm;particle.phi_rad=part.phi_rad;
            particle.amax_soft=amax->at(original);
            particle.has_waveform=std::isfinite(particle.amax_soft);
            physics.analyze_particle(particle);
            const bool pass_gs=particle.kinema_gates.at(0),pass_excited=particle.kinema_gates.at(1);
            if(!pass_gs && !pass_excited)continue;
            junction.push_back(part.junction);neighbor.push_back(part.neighbor);ohmic.push_back(part.ohmic);
            ohmic_neighbor.push_back(part.ohmic_neighbor);
            theta.push_back(particle.theta_deg);phi.push_back(particle.phi_deg);
            excitation.push_back(particle.excitation_mev);particle_energy.push_back(part.energy_mev);
            gs.push_back(pass_gs);excited.push_back(pass_excited);
            selected_counts[0]+=pass_gs;selected_counts[1]+=pass_excited;
        }
        for(int n:per_segment)if(n>0)++multiplicity[n];
        if(!theta.empty()){
            if(tree.Fill()<0)throw std::runtime_error("Candidate output write failure");
            ++selected_events;
        }
    }
    output.cd();tree.Write();
    auto* directory=output.mkdir("beam");directory->WriteTObject(beam.get());
    const TNamed frame(ana::silicon_coordinates::frame_key,ana::silicon_coordinates::frame_name);
    const auto* original_calibration=input.Get<TNamed>("silicon_calibration_file");
    const std::string calibration_source=use_saved_energy
        ? std::string("Saved energy_hard; original ")+(original_calibration ? original_calibration->GetTitle():"unrecorded")
        : ana::analysis_config::silicon_calibration;
    const TNamed calibration_file("silicon_calibration_file",calibration_source.c_str());
    const TNamed source_file("source_built_events",input_file);
    const TNamed selection("selection","Only events with alpha + gs/4.44 candidates. Original event build and stored waveform-derived Amax/timing retained.");
    const TParameter<Long64_t> total("source_event_count",entries),success("reconstructed_event_count",successful_events);
    output.WriteTObject(&frame);output.WriteTObject(&calibration_file);output.WriteTObject(&source_file);output.WriteTObject(&selection);
    output.WriteTObject(&total);output.WriteTObject(&success);
    std::ofstream report(std::string(output_file)+".txt");
    report<<"Source "<<input_file<<"\nCalibration "<<calibration_source
          <<"\nXYZ_mm "<<ana::carbon12::detector_x_mm<<' '<<ana::carbon12::detector_y_mm<<' '<<ana::carbon12::detector_z_mm
          <<"\nSource events "<<entries<<"\nReconstructed events "<<successful_events
          <<"\nReconstruction success percent "<<100.0*successful_events/entries
          <<"\nReconstructed particles "<<all_particles<<"\nCandidate events "<<selected_events
          <<"\nAlpha+gs before dead mask "<<selected_counts[0]<<"\nAlpha+4.44 before dead mask "<<selected_counts[1]
          <<"\nMissing calibration hits "<<missing_calibration_hits
          <<"\nSource beam pulses "<<beam->GetEntries()<<'\n';
    for(int n=1;n<=3;++n)report<<"Segment occurrences with "<<n<<" particles "<<multiplicity[n]<<'\n';
    for(int status=0;status<6;++status)report<<"Event aggregate status "<<status<<' '<<status_counts[status]<<'\n';
    report.close();std::ifstream results(std::string(output_file)+".txt");std::cout<<results.rdbuf();
}
