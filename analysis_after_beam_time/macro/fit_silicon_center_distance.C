// .x macro/fit_silicon_center_distance.C("rootfile/event0178.root")
// Compare fixed detector distances using the same fitted 4.44-MeV peak positions.
#include "../carbon12_analysis.hpp"
#include <TFile.h>
#include <TTree.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TFitResultPtr.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <Math/Factory.h>
#include <Math/Functor.h>
#include <fstream>
#include <filesystem>
#include <map>
#include <memory>
#include <tuple>
#include <stdexcept>

namespace center_distance_check {
constexpr double pi=3.14159265358979323846;
struct Peak { double radius,phi,energy,error; int count; };
struct Deposit { double radius,phi,energy; };
double theta(double radius,double phi,double x,double y,double z)
{
    return std::atan2(std::hypot(x+radius*std::cos(phi),y+radius*std::sin(phi)),z)*180/pi;
}
double excitation(double energy,double angle_deg)
{
    const double m=ana::carbon12::alpha_mass_mev,M=ana::carbon12::carbon_mass_mev;
    const double t=ana::carbon12::beam_energy_mev;
    const double p=std::sqrt(t*(t+2*m)), q=std::sqrt(energy*(energy+2*m));
    const double transfer=t-energy;
    const double delta=2*M*transfer+transfer*transfer-(p*p+q*q-2*p*q*std::cos(angle_deg*pi/180));
    return delta/(std::sqrt(M*M+delta)+M);
}
}
void fit_silicon_center_distance(const char* input_file="rootfile/event0178.root")
{
    using namespace center_distance_check;
    std::ifstream theory_file("kinema/alpha_12C_4.44.txt");
    TGraph theory;
    for(std::string line;std::getline(theory_file,line);){
        std::istringstream row(line);double a,e;
        if(row>>a>>e)theory.SetPoint(theory.GetN(),a,e);
    }
    if(theory.GetN()<2)throw std::runtime_error("Missing theory curve");
    theory.Sort();
    TFile input(input_file);auto* tree=input.Get<TTree>("tree");
    if(!tree)throw std::runtime_error("Missing tree");
    const bool input_right_handed = ana::silicon_coordinates::file_is_right_handed(input);
    std::vector<double> *radius=nullptr,*phi=nullptr,*energy=nullptr;
    std::vector<int> *j=nullptr,*neighbor=nullptr,*o=nullptr,*ch=nullptr;
    std::vector<bool> *alpha=nullptr,*jm=nullptr,*om=nullptr;
    tree->SetBranchStatus("*",false);
    auto bind=[&](const char* n,auto* value){
        if(!tree->GetBranch(n))throw std::runtime_error(n);
        tree->SetBranchStatus(n,true);tree->SetBranchAddress(n,value);
    };
    bind("reco_radius_mm_si",&radius);bind("reco_phi_rad_si",&phi);bind("reco_energy_mev_si",&energy);
    bind("junction_index_si",&j);bind("junction_neighbor_index_si",&neighbor);bind("ohmic_index_si",&o);
    bind("ch_si",&ch);bind("alpha_gate_si",&alpha);bind("junction_merged_si",&jm);bind("ohmic_merged_si",&om);
    std::map<std::pair<int,int>,std::unique_ptr<TH1D>> spectra;
    std::map<std::pair<int,int>,std::pair<double,double>> positions;
    std::vector<Deposit> deposits;
    for(Long64_t row=0;row<tree->GetEntries();++row){
        tree->GetEntry(row);
        for(size_t p=0;p<radius->size();++p){
            phi->at(p) = ana::silicon_coordinates::stored_phi_rad(phi->at(p), input_right_handed);
            // Avoid merged amplitudes and radial charge sharing in this geometry fit.
            if(!alpha->at(p) || jm->at(p) || om->at(p) || neighbor->at(p)>=0)continue;
            const double a=theta(radius->at(p),phi->at(p),-1.33,-1.63,40);
            if(a<30 || a>50)continue;
            const double expected=theory.Eval(a), e=energy->at(p);
            if(!std::isfinite(e) || std::abs(e-expected)>.8)continue;
            const auto key=std::make_pair(ch->at(j->at(p)),ch->at(o->at(p)));
            auto& histogram=spectra[key];
            if(!histogram){
                histogram=std::make_unique<TH1D>(Form("peak_j%d_o%d",key.first,key.second),"4.44 MeV candidate;Energy [MeV];Particles",120,expected-.9,expected+.9);
                histogram->SetDirectory(nullptr);
                positions[key]={radius->at(p),phi->at(p)};
            }
            histogram->Fill(e);deposits.push_back({radius->at(p),phi->at(p),e});
        }
    }
    std::vector<Peak> peaks;
    for(auto& [key,h]:spectra){
        if(h->GetEntries()<50)continue;
        const double center=h->GetBinCenter(h->GetMaximumBin());
        TF1 fit("peak_fit","gaus(0)+pol1(3)",center-.45,center+.45);
        fit.SetParameters(h->GetMaximum(),center,.12,0,0);
        fit.SetParLimits(0,0,1e9);fit.SetParLimits(1,center-.25,center+.25);fit.SetParLimits(2,.02,.4);
        auto result=h->Fit(&fit,"QRSN");
        if(int(result)!=0 || fit.GetParameter(2)>.35)continue;
        const auto [r,p]=positions[key];
        // A 30-keV floor prevents statistical errors from dominating strip-position systematics.
        peaks.push_back({r,p,fit.GetParameter(1),std::hypot(fit.GetParError(1),.03),int(h->GetEntries())});
    }
    if(peaks.size()<10)throw std::runtime_error("Too few fitted peaks");
    const std::filesystem::path source(input_file);
    const auto prefix=(source.parent_path()/(source.stem().string()+"_center_distance")).string();
    std::ofstream report(prefix+".txt");
    report<<"Coordinate system: right-handed X left, Y up, Z downstream.\n";
    report<<"Source "<<input_file<<"; alpha gate, unmerged particles, no radial sharing; peak cells "<<peaks.size()<<"\n"
          <<"Common selection +/-0.8 MeV about old 40-mm geometry; Gaussian+linear peak fits.\n"
          <<"Mean-energy uncertainty includes a 0.03 MeV systematic floor. X,Y fitted, beam energy/calibration fixed.\n";
    auto* canvas=new TCanvas("c_center_distance","Detector distance comparison",1100,550);canvas->Divide(2,1);
    auto* legend=new TLegend(.52,.72,.89,.89);
    std::vector<TGraphErrors*> graphs;
    std::vector<TH1D*> ex_histograms;
    for(int mode=0;mode<2;++mode){
        const double z=mode==0?40:41.6;
        auto objective=[&](const double* xy){
            double chi2=0;
            for(const auto& peak:peaks){
                const double residual=peak.energy-theory.Eval(theta(peak.radius,peak.phi,xy[0],xy[1],z));
                chi2+=residual*residual/(peak.error*peak.error);
            }
            return chi2;
        };
        std::unique_ptr<ROOT::Math::Minimizer> minimizer(ROOT::Math::Factory::CreateMinimizer("Minuit2","Migrad"));
        ROOT::Math::Functor function(objective,2);minimizer->SetFunction(function);
        minimizer->SetLimitedVariable(0,"x_mm",-1.33,.01,-10,10);
        minimizer->SetLimitedVariable(1,"y_mm",-1.63,.01,-10,10);
        if(!minimizer->Minimize())throw std::runtime_error("Center fit failed");
        const double x=minimizer->X()[0],y=minimizer->X()[1];
        auto* graph=new TGraphErrors;graph->SetName(Form("residual_z%d",mode));
        graph->SetTitle("Fitted 4.44 MeV peak residuals;Detector-centered #phi [deg];Measured - theory energy [MeV]");
        graph->SetMarkerStyle(20+mode);graph->SetMarkerColor(mode==0?kBlue:kRed);
        graph->SetLineColor(mode==0?kBlue:kRed);
        double mean=0,rms=0;
        for(const auto& peak:peaks){
            const double residual=peak.energy-theory.Eval(theta(peak.radius,peak.phi,x,y,z));
            double p=peak.phi*180/pi;if(p<0)p+=360;
            graph->SetPoint(graph->GetN(),p,residual);graph->SetPointError(graph->GetN()-1,0,peak.error);
            mean+=residual;rms+=residual*residual;
        }
        mean/=peaks.size();rms=std::sqrt(rms/peaks.size());
        auto* histogram=new TH1D(Form("h_ex_z%d",mode),"Same selected particles;Excitation energy [MeV];Particles / 0.02 MeV",150,3,6);
        histogram->SetDirectory(nullptr);histogram->SetStats(false);histogram->SetLineColor(mode==0?kBlue:kRed);
        for(const auto& deposit:deposits)histogram->Fill(excitation(deposit.energy,theta(deposit.radius,deposit.phi,x,y,z)));
        report<<"z_mm="<<z<<" x_mm="<<x<<" y_mm="<<y<<" chi2="<<minimizer->MinValue()<<" ndf="<<peaks.size()-2
              <<" mean_energy_residual_MeV="<<mean<<" RMS_energy_residual_MeV="<<rms
              <<" Ex_mean_MeV="<<histogram->GetMean()<<" Ex_RMS_MeV="<<histogram->GetRMS()<<'\n';
        canvas->cd(1);graph->Draw(mode==0?"AP":"P SAME");
        if(mode==0){graph->GetYaxis()->SetRangeUser(-.6,.6);graph->GetXaxis()->SetLimits(0,360);}
        canvas->cd(2)->SetLeftMargin(.15);histogram->Draw(mode==0?"HIST":"HIST SAME");
        legend->AddEntry(histogram,Form("z=%.1f, x=%.2f, y=%.2f mm",z,x,y),"l");
        graphs.push_back(graph);ex_histograms.push_back(histogram);
    }
    canvas->cd(2);legend->Draw();canvas->SaveAs((prefix+".png").c_str());
    TFile output((prefix+".root").c_str(),"RECREATE");
    for(auto* graph:graphs)graph->Write();for(auto* histogram:ex_histograms)histogram->Write();canvas->Write();
    report.close();std::ifstream results(prefix+".txt");std::cout<<results.rdbuf();
}
