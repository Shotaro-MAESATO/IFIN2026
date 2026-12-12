// .x macro/fit_silicon_center_distance.C("rootfile/event0178.root")
// Compare fixed detector distances using the same fitted 4.44-MeV peak positions.
#include "../carbon12_analysis.hpp"
#include <TFile.h>
#include <TTree.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TLine.h>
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
void scan_silicon_center_distance(const char* input_file="rootfile/event0178.root")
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
    const auto prefix=(source.parent_path()/(source.stem().string()+"_center_z_scan")).string();
    struct Fit { double z,x,y,chi2,mu,sigma,mean; std::unique_ptr<TH1D> spectrum; };
    int fit_number=0;
    auto fit_distance=[&](double z) {
        auto objective=[&](const double* xy) {
            double chi2=0;
            for(const auto& peak:peaks) {
                const double residual=peak.energy-theory.Eval(theta(peak.radius,peak.phi,xy[0],xy[1],z));
                chi2+=residual*residual/(peak.error*peak.error);
            }
            return chi2;
        };
        std::unique_ptr<ROOT::Math::Minimizer> minimizer(ROOT::Math::Factory::CreateMinimizer("Minuit2","Migrad"));
        ROOT::Math::Functor function(objective,2);
        minimizer->SetFunction(function);
        minimizer->SetLimitedVariable(0,"x_mm",-1.33,.01,-10,10);
        minimizer->SetLimitedVariable(1,"y_mm",-1.63,.01,-10,10);
        if(!minimizer->Minimize())throw std::runtime_error("Center fit failed");
        const double x=minimizer->X()[0],y=minimizer->X()[1];
        auto spectrum=std::make_unique<TH1D>(Form("h_ex_scan_%d",fit_number++),"Same selected particles;Excitation energy [MeV];Particles / 0.01 MeV",300,3,6);
        spectrum->SetDirectory(nullptr);spectrum->SetStats(false);
        for(const auto& deposit:deposits)
            spectrum->Fill(excitation(deposit.energy,theta(deposit.radius,deposit.phi,x,y,z)));
        spectrum->GetXaxis()->SetRangeUser(4.05,4.95);
        const double center=spectrum->GetBinCenter(spectrum->GetMaximumBin());
        spectrum->GetXaxis()->SetRange(0,0);
        TF1 peak_fit("ex_peak_fit","gaus(0)+pol1(3)",center-.22,center+.22);
        peak_fit.SetParameters(spectrum->GetMaximum(),center,.07,0,0);
        peak_fit.SetParLimits(0,0,1e9);peak_fit.SetParLimits(1,center-.15,center+.15);peak_fit.SetParLimits(2,.015,.25);
        if(int(spectrum->Fit(&peak_fit,"QRSN"))!=0)throw std::runtime_error("Excitation peak fit failed");
        return Fit{z,x,y,minimizer->MinValue(),peak_fit.GetParameter(1),peak_fit.GetParameter(2),spectrum->GetMean(),std::move(spectrum)};
    };
    std::vector<Fit> fits;
    auto& peak_graph=*new TGraph;
    auto& chi_graph=*new TGraph;
    auto& x_graph=*new TGraph;
    auto& y_graph=*new TGraph;
    peak_graph.SetName("g_peak_vs_z");chi_graph.SetName("g_chi2_vs_z");
    x_graph.SetName("g_x_vs_z");y_graph.SetName("g_y_vs_z");
    peak_graph.SetTitle("4.44 MeV peak, X/Y refitted;Distance z [mm];Fitted excitation peak [MeV]");
    chi_graph.SetTitle("All strip peak residuals;Distance z [mm];#chi^{2} / ndf");
    x_graph.SetTitle("Fitted transverse offsets;Distance z [mm];Offset [mm]");
    std::ofstream report(prefix+".txt");
    report<<"Coordinate system: right-handed X left, Y up, Z downstream.\n";
    report<<"Source "<<input_file<<"; current calibration. Same unmerged alpha candidates at every distance.\n"
          <<"Strip peak cells "<<peaks.size()<<"; mean-energy error floor 0.03 MeV; beam 25 MeV.\n"
          <<"z_mm x_mm y_mm chi2 ndf Ex_peak_MeV Ex_sigma_MeV Ex_mean_MeV\n";
    for(int step=0;step<=16;++step) {
        auto fit=fit_distance(40+.1*step);
        peak_graph.SetPoint(step,fit.z,fit.mu);
        chi_graph.SetPoint(step,fit.z,fit.chi2/(peaks.size()-2));
        x_graph.SetPoint(step,fit.z,fit.x);y_graph.SetPoint(step,fit.z,fit.y);
        report<<fit.z<<' '<<fit.x<<' '<<fit.y<<' '<<fit.chi2<<' '<<peaks.size()-2<<' '<<fit.mu<<' '<<fit.sigma<<' '<<fit.mean<<'\n';
        fits.push_back(std::move(fit));
    }
    double matching_z=-1;
    for(size_t i=1;i<fits.size();++i) {
        if((fits[i-1].mu-4.44)*(fits[i].mu-4.44)<=0) {
            matching_z=fits[i-1].z+(4.44-fits[i-1].mu)*(fits[i].z-fits[i-1].z)/(fits[i].mu-fits[i-1].mu);
            break;
        }
    }
    if(matching_z<0)throw std::runtime_error("No 4.44-MeV crossing in scan interval");
    auto matched=fit_distance(matching_z);
    auto minimum=std::min_element(fits.begin(),fits.end(),[](const Fit& a,const Fit& b){return a.chi2<b.chi2;});
    report<<"MATCH_PEAK z="<<matched.z<<" x="<<matched.x<<" y="<<matched.y<<" peak="<<matched.mu<<" sigma="<<matched.sigma<<" chi2="<<matched.chi2<<'\n';
    report<<"MINIMUM_CHI2_SCAN z="<<minimum->z<<" x="<<minimum->x<<" y="<<minimum->y<<" peak="<<minimum->mu<<" chi2="<<minimum->chi2<<'\n';
    auto* canvas=new TCanvas("c_z_scan","Distance and transverse offset scan",1100,850);canvas->Divide(2,2);
    canvas->cd(1)->SetLeftMargin(.15);peak_graph.SetMarkerStyle(20);peak_graph.Draw("ALP");
    auto* line=new TLine(40,4.44,41.6,4.44);line->SetLineStyle(2);line->SetLineColor(kRed);line->Draw();
    canvas->cd(2)->SetLeftMargin(.15);chi_graph.SetMarkerStyle(20);chi_graph.Draw("ALP");
    canvas->cd(3)->SetLeftMargin(.15);x_graph.SetLineColor(kBlue);y_graph.SetLineColor(kRed);
    x_graph.SetMinimum(-2);x_graph.SetMaximum(2);x_graph.Draw("AL");y_graph.Draw("L SAME");
    auto* offsets=new TLegend(.7,.74,.9,.9);offsets->AddEntry(&x_graph,"X","l");offsets->AddEntry(&y_graph,"Y","l");offsets->Draw();
    canvas->cd(4)->SetLeftMargin(.15);fits.front().spectrum->SetLineColor(kBlue);matched.spectrum->SetLineColor(kRed);
    fits.front().spectrum->GetXaxis()->SetRangeUser(4,4.9);fits.front().spectrum->Draw("HIST");matched.spectrum->Draw("HIST SAME");
    auto* legend=new TLegend(.5,.75,.9,.9);legend->AddEntry(fits.front().spectrum.get(),"z=40 mm","l");
    legend->AddEntry(matched.spectrum.get(),Form("z=%.3f mm",matched.z),"l");legend->Draw();
    canvas->SaveAs((prefix+".png").c_str());
    TFile output((prefix+".root").c_str(),"RECREATE");
    peak_graph.Write();chi_graph.Write();x_graph.Write();y_graph.Write();matched.spectrum->Write("h_ex_matched");
    for(auto& fit:fits)fit.spectrum->Write();canvas->Write();
    report.close();std::ifstream results(prefix+".txt");std::cout<<results.rdbuf();
    // Keep objects referenced by the canvas alive in interactive ROOT sessions.
    for(auto& fit:fits)fit.spectrum.release();matched.spectrum.release();
}
