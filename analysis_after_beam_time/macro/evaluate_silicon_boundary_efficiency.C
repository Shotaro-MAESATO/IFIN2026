// .x macro/evaluate_silicon_boundary_efficiency.C+("rootfile/event0079.root")
// Diagnostic conditional efficiency, not an absolute efficiency correction.
// Denominator: already recorded, calibrated live strips with full-energy Ohmic alpha sum.
// Hits missing because of dead strips or trigger thresholds are not observable here.
#include "../silicon_reconstruction.cpp"
#include "../inc/detector_lookup.hpp"
#include "../inc/detector_type.hpp"
#include "../analysis_config.hpp"

#include <TCanvas.h>
#include <TFile.h>
#include <TTree.h>
#include <TNamed.h>
#include <TLine.h>
#include <filesystem>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <TH1D.h>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>

namespace boundary_check {
constexpr double alpha_half_width_mev = 0.10;
const std::array<double, 3> alpha_energy{5.15659, 5.48556, 5.80477};
const std::array<std::pair<int,int>,6> dead{{{1,0},{1,5},{1,13},{4,15},{5,1},{5,14}}};
bool is_dead(int segment, int channel) {
    return std::find(dead.begin(),dead.end(),std::pair<int,int>{segment,channel})!=dead.end();
}
bool adjacent(const ana::si_reco::Strip& a,const ana::si_reco::Strip& b) {
    const int gap=std::abs(a.channel-b.channel);
    return a.segment==b.segment && (gap==1 || (a.segment==5 && gap==15));
}
}

void evaluate_silicon_boundary_efficiency(const char* input_file="rootfile/event0079.root",
                                         const char* output_prefix="")
{
    namespace fs=std::filesystem;
    const auto analysis=fs::absolute(__FILE__).parent_path().parent_path();
    const auto lut=ana::load_all_module_luts(analysis/"lut/modules.txt");
    std::ifstream calibration(analysis/ana::analysis_config::silicon_calibration);
    if(!calibration)throw std::runtime_error("Cannot open silicon calibration table");
    std::map<ana::ModuleChannel,std::pair<double,double>> coefficients;
    for(std::string line;std::getline(calibration,line);) {
        if(line.empty() || line[0]=='#' || line.rfind("module",0)==0)continue;
        std::istringstream row(line);
        int module,channel,status;
        std::string offset,slope;
        if(!(row>>module>>channel>>status>>offset>>slope))throw std::runtime_error("Invalid calibration row");
        if(status==0)coefficients[{module,channel}]={std::stod(offset),std::stod(slope)};
    }
    const fs::path source(input_file);
    const std::string prefix=*output_prefix ? output_prefix
        : (source.parent_path()/(source.stem().string()+"_boundary_efficiency")).string();
    TFile input(input_file);
    auto* tree=input.Get<TTree>("tree");
    if(input.IsZombie() || !tree)throw std::runtime_error("Missing input tree");
    std::vector<int> *module=nullptr,*channel=nullptr;
    std::vector<unsigned short>* adc=nullptr;
    std::vector<double> *timestamp=nullptr,*timing=nullptr;
    tree->SetBranchStatus("*",false);
    for(auto name:{"module_si","channel_si","adc_hard","ts_corr_ns_si","timing_ns_si"}) {
        if(!tree->GetBranch(name))throw std::runtime_error(std::string("Missing branch: ")+name);
        tree->SetBranchStatus(name,true);
    }
    tree->SetBranchAddress("module_si",&module);
    tree->SetBranchAddress("channel_si",&channel);
    tree->SetBranchAddress("adc_hard",&adc);
    tree->SetBranchAddress("ts_corr_ns_si",&timestamp);
    tree->SetBranchAddress("timing_ns_si",&timing);

    const char* labels[4]={"J1O1","J2O1","J1O2","J2O2"};
    long long total[4]{},passed[4]{},outcomes[4][6]{};
    auto* all=new TH1D("h_shared_fraction_all","Recorded J2O1, full-energy Ohmic alpha;min(E_{J1},E_{J2}) / sum(E_{J});Events",10,0,.5);
    auto* good=new TH1D("h_shared_fraction_pass","Accepted J2O1;min(E_{J1},E_{J2}) / sum(E_{J});Events",10,0,.5);
    all->SetDirectory(nullptr);
    good->SetDirectory(nullptr);
    auto* residual=new TH1D("h_j2_energy_residual","Recorded J2O1 alpha;E_{J1}+E_{J2}-E_{O} [MeV];Events",400,-2,2);
    residual->SetDirectory(nullptr);
    long long j2_energy_pass=0,j2_time_pass=0,j2_neighbor_pass=0,j2_all_pass=0;
    ana::si_reco::Reconstruction reconstruction;
    long long dead_events=0,uncalibrated=0,other=0,near_total=0,near_passed=0;
    for(Long64_t event=0;event<tree->GetEntries();++event) {
        if(tree->GetEntry(event)<=0)throw std::runtime_error("Cannot read event");
        std::vector<ana::si_reco::Strip> strips;
        std::vector<int> junction,ohmic;
        bool invalid=false,dead=false,near=false;
        for(size_t hit=0;hit<module->size();++hit) {
            const ana::ModuleChannel address{module->at(hit),channel->at(hit)};
            const auto mapped=lut.find(address);
            if(mapped==lut.end() || mapped->second.detector_type!=static_cast<int>(ana::DetectorType::Silicon))continue;
            const int seg=mapped->second.detector_seg,ch=mapped->second.detector_ch;
            dead=dead || boundary_check::is_dead(seg,ch);
            const auto fit=coefficients.find(address);
            if(fit==coefficients.end()) {
                invalid=true;
                continue;
            }
            const double energy=fit->second.first+fit->second.second*adc->at(hit);
            if(!std::isfinite(energy) || energy<=0) {
                invalid=true;
                continue;
            }
            (seg==5 ? ohmic : junction).push_back(strips.size());
            strips.push_back({seg,ch,energy,timestamp->at(hit),timing->at(hit)});
            for(int step:{-1,1}) {
                int next=ch+step;
                if(seg==5)next=(next+16)%16;
                if(next>=0 && next<16 && boundary_check::is_dead(seg,next))near=true;
            }
        }
        if(dead) {
            ++dead_events;
            continue;
        }
        if(invalid) {
            ++uncalibrated;
            continue;
        }
        if(junction.empty() || junction.size()>2 || ohmic.empty() || ohmic.size()>2) {
            ++other;
            continue;
        }
        if(junction.size()==2 && !boundary_check::adjacent(strips[junction[0]],strips[junction[1]]))continue;
        if(ohmic.size()==2 && !boundary_check::adjacent(strips[ohmic[0]],strips[ohmic[1]]))continue;
        double ohmic_energy=0;
        for(int hit:ohmic)ohmic_energy+=strips[hit].energy;
        bool alpha=false;
        for(double reference:boundary_check::alpha_energy)
            if(std::abs(ohmic_energy-reference)<=boundary_check::alpha_half_width_mev)alpha=true;
        if(!alpha)continue;
        const int group=(ohmic.size()-1)*2+junction.size()-1;
        const auto result=reconstruction.analyze(strips);
        const bool accepted=result.status==ana::si_reco::Status::Unique && !result.particles.empty();
        ++total[group];
        passed[group]+=accepted;
        ++outcomes[group][static_cast<int>(result.status)];
        if(near) {
            ++near_total;
            near_passed+=accepted;
        }
        if(group==1) {
            const double a=strips[junction[0]].energy,b=strips[junction[1]].energy;
            const double fraction=std::min(a,b)/(a+b);
            const auto& first=strips[junction[0]];
            const auto& second=strips[junction[1]];
            const auto& leading=a>=b ? first : second;
            const auto& o=strips[ohmic[0]];
            const double de=a+b-o.energy;
            residual->Fill(de);
            const bool energy_ok=ana::si_reco::shared_junction_energy_mev.contains(de);
            const double dt=leading.timestamp_ns-o.timestamp_ns;
            const bool has_cfd=std::isfinite(leading.timing_ns) && leading.timing_ns>=0
                && std::isfinite(o.timing_ns) && o.timing_ns>=0;
            const bool time_ok=has_cfd ? ana::si_reco::cfd_time_ns.contains(dt+leading.timing_ns-o.timing_ns)
                : ana::si_reco::timestamp_ns.contains(dt);
            const bool neighbor_ok=std::abs(first.timestamp_ns-second.timestamp_ns)<=ana::si_reco::junction_neighbor_time_ns;
            j2_energy_pass+=energy_ok;
            j2_time_pass+=time_ok;
            j2_neighbor_pass+=neighbor_ok;
            j2_all_pass+=energy_ok && time_ok && neighbor_ok;
            all->Fill(std::min(fraction,std::nextafter(.5,0.)));
            if(accepted)good->Fill(std::min(fraction,std::nextafter(.5,0.)));
        }
    }
    input.Close();
    if(!fs::path(prefix).parent_path().empty())fs::create_directories(fs::path(prefix).parent_path());
    std::ofstream table(prefix+".txt");
    table<<"# Input: "<<input_file<<'\n'
         <<"# Calibration: "<<ana::analysis_config::silicon_calibration<<'\n'
         <<"# CONDITIONAL efficiency for recorded live hits; missing/dead-side charge cannot be counted.\n"
         <<"# Alpha selection: full-energy Ohmic sum within +/- "<<boundary_check::alpha_half_width_mev<<" MeV.\n"
         <<"# Status order: Unmatched Unique Ambiguous UnsupportedSharing Busy Invalid\n"
         <<"topology\trecorded_candidates\treconstructed\tefficiency\n";
    for(int group=0;group<4;++group) {
        const double efficiency=total[group] ? double(passed[group])/total[group] : 0;
        table<<labels[group]<<'\t'<<total[group]<<'\t'<<passed[group]<<'\t'<<efficiency<<'\n';
        std::cout<<labels[group]<<": "<<passed[group]<<" / "<<total[group]<<" = "<<efficiency<<'\n';
        table<<"# "<<labels[group]<<" statuses";
        for(long long number:outcomes[group])table<<'\t'<<number;
        table<<'\n';
    }
    double probability=.5,median=0;
    residual->GetQuantiles(1,&median,&probability);
    table<<"# J2O1 gate passes: energy="<<j2_energy_pass<<" timing="<<j2_time_pass
         <<" neighbor_time="<<j2_neighbor_pass<<" all="<<j2_all_pass<<" median_energy_residual_MeV="<<median<<'\n';
    std::cout<<"J2O1 gates: energy="<<j2_energy_pass<<" timing="<<j2_time_pass
             <<" neighbor_time="<<j2_neighbor_pass<<" all="<<j2_all_pass<<" median residual="<<median<<" MeV\n";
    table<<"# Neighboring dead channels: "<<near_passed<<" / "<<near_total<<'\n'
         <<"# Skipped dead-hit events: "<<dead_events<<"; uncalibrated: "<<uncalibrated<<"; other topology: "<<other<<'\n';
    auto* efficiency=static_cast<TH1D*>(good->Clone("h_shared_fraction_efficiency"));
    efficiency->SetTitle("Conditional reconstruction efficiency, recorded J2O1;min(E_{J1},E_{J2}) / sum(E_{J});Efficiency");
    efficiency->Divide(good,all,1,1,"B");
    efficiency->SetMinimum(0);
    efficiency->SetMaximum(1.05);
    efficiency->SetStats(false);
    auto* canvas=new TCanvas("c_boundary_efficiency","Run0079 boundary diagnostics",1500,450);
    canvas->Divide(3,1);
    canvas->cd(1);
    all->Draw("HIST");
    canvas->cd(2);
    efficiency->Draw("E1");
    canvas->cd(3);
    residual->GetXaxis()->SetRangeUser(-0.4,0.6);
    residual->Draw("HIST");
    for(double edge:{ana::si_reco::shared_junction_energy_mev.low,ana::si_reco::shared_junction_energy_mev.high}) {
        auto* line=new TLine(edge,0,edge,residual->GetMaximum());
        line->SetLineColor(kRed+1);
        line->SetLineStyle(2);
        line->SetBit(kCanDelete);
        line->Draw();
    }
    canvas->Update();
    canvas->SaveAs((prefix+".png").c_str());
    TFile output((prefix+".root").c_str(),"RECREATE");
    all->Write();
    good->Write();
    efficiency->Write();
    residual->Write();
    canvas->Write();
    reconstruction.visit_histograms([&](const char*,TH1& histogram){histogram.Write();});
    TNamed("interpretation","Conditional on recorded full-energy Ohmic alpha and live calibrated hits. Not an absolute boundary efficiency.").Write();
    output.Close();
}
