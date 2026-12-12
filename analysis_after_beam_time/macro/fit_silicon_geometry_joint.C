// .x macro/fit_silicon_geometry_joint.C("rootfile/event0178.root")
// Fit X/Y/Z simultaneously to ground-state and 4.44-MeV strip peak energies.
#include "fit_silicon_center_distance.C"
#include <TLine.h>
#include <array>

void fit_silicon_geometry_joint(const char* input_file="rootfile/event0178.root")
{
    using namespace center_distance_check;
    std::array<TGraph,2> theory;
    const std::array<const char*,2> theory_files{"kinema/alpha_12C_g.s.txt","kinema/alpha_12C_4.44.txt"};
    const std::array<double,2> expected_excitation{0,4.44};
    for(int state=0;state<2;++state){
        std::ifstream input(theory_files[state]);
        for(std::string line;std::getline(input,line);){
            std::istringstream row(line);double a,e;
            if(row>>a>>e)theory[state].SetPoint(theory[state].GetN(),a,e);
        }
        if(theory[state].GetN()<2)throw std::runtime_error("Missing theory curve");
        theory[state].Sort();
    }
    TFile input(input_file);auto* tree=input.Get<TTree>("tree");
    if(!tree)throw std::runtime_error("Missing tree");
    const bool input_right_handed = ana::silicon_coordinates::file_is_right_handed(input);
    std::vector<double> *radius=nullptr,*phi=nullptr,*energy=nullptr;
    std::vector<int> *j=nullptr,*neighbor=nullptr,*o=nullptr,*ch=nullptr,*on=nullptr;
    std::vector<bool> *alpha=nullptr,*jm=nullptr,*om=nullptr;
    tree->SetBranchStatus("*",false);
    auto bind=[&](const char* n,auto* value){
        if(!tree->GetBranch(n))throw std::runtime_error(n);
        tree->SetBranchStatus(n,true);tree->SetBranchAddress(n,value);
    };
    bind("reco_radius_mm_si",&radius);bind("reco_phi_rad_si",&phi);bind("reco_energy_mev_si",&energy);
    bind("junction_index_si",&j);bind("junction_neighbor_index_si",&neighbor);bind("ohmic_index_si",&o);
    bind("ohmic_neighbor_index_si",&on);bind("ch_si",&ch);bind("alpha_gate_si",&alpha);
    bind("junction_merged_si",&jm);bind("ohmic_merged_si",&om);
    std::array<std::map<std::pair<int,int>,std::unique_ptr<TH1D>>,2> spectra;
    std::map<std::pair<int,int>,std::pair<double,double>> positions;
    std::array<std::vector<Deposit>,2> deposits;
    for(Long64_t row=0;row<tree->GetEntries();++row){
        if(tree->GetEntry(row)<=0)throw std::runtime_error("Read failure");
        for(size_t p=0;p<radius->size();++p){
            phi->at(p) = ana::silicon_coordinates::stored_phi_rad(phi->at(p), input_right_handed);
            if(!alpha->at(p) || jm->at(p) || om->at(p) || neighbor->at(p)>=0 || on->at(p)>=0)continue;
            const double a=theta(radius->at(p),phi->at(p),ana::carbon12::detector_x_mm,
                                 ana::carbon12::detector_y_mm,ana::carbon12::detector_z_mm);
            if(a<30 || a>50)continue;
            const double e=energy->at(p);if(!std::isfinite(e))continue;
            const auto key=std::make_pair(ch->at(j->at(p)),ch->at(o->at(p)));
            for(int state=0;state<2;++state){
                const double expected=theory[state].Eval(a);
                if(std::abs(e-expected)>.8)continue;
                auto& histogram=spectra[state][key];
                if(!histogram){
                    histogram=std::make_unique<TH1D>(Form("peak_s%d_j%d_o%d",state,key.first,key.second),
                        "Strip energy peak;Scattered alpha energy [MeV];Particles",120,expected-.9,expected+.9);
                    histogram->SetDirectory(nullptr);positions[key]={radius->at(p),phi->at(p)};
                }
                histogram->Fill(e);deposits[state].push_back({radius->at(p),phi->at(p),e});
            }
        }
    }
    std::array<std::vector<Peak>,2> peaks;
    for(int state=0;state<2;++state)for(auto& [key,h]:spectra[state]){
        if(h->GetEntries()<50)continue;
        const double center=h->GetBinCenter(h->GetMaximumBin());
        TF1 fit("joint_strip_peak","gaus(0)+pol1(3)",center-.45,center+.45);
        fit.SetParameters(h->GetMaximum(),center,.12,0,0);
        fit.SetParLimits(0,0,1e9);fit.SetParLimits(1,center-.25,center+.25);fit.SetParLimits(2,.02,.4);
        if(int(h->Fit(&fit,"QRSN"))!=0 || fit.GetParameter(2)>.35)continue;
        const auto [r,p]=positions[key];
        peaks[state].push_back({r,p,fit.GetParameter(1),std::hypot(fit.GetParError(1),.03),int(h->GetEntries())});
    }
    auto chi2_state=[&](int state,const double* xyz){
        double chi2=0;
        for(const auto& peak:peaks[state]){
            const double delta=peak.energy-theory[state].Eval(theta(peak.radius,peak.phi,xyz[0],xyz[1],xyz[2]));
            chi2+=delta*delta/(peak.error*peak.error);
        }
        return chi2;
    };
    auto objective=[&](const double* xyz){return chi2_state(0,xyz)+chi2_state(1,xyz);};
    std::unique_ptr<ROOT::Math::Minimizer> minimizer(ROOT::Math::Factory::CreateMinimizer("Minuit2","Migrad"));
    ROOT::Math::Functor function(objective,3);minimizer->SetFunction(function);
    minimizer->SetLimitedVariable(0,"x_mm",ana::carbon12::detector_x_mm,.01,-3,3);
    minimizer->SetLimitedVariable(1,"y_mm",ana::carbon12::detector_y_mm,.01,-3,3);
    minimizer->SetLimitedVariable(2,"z_mm",ana::carbon12::detector_z_mm,.01,38,43);
    if(!minimizer->Minimize())throw std::runtime_error("Joint geometry fit failed");
    const std::array<double,3> fitted{minimizer->X()[0],minimizer->X()[1],minimizer->X()[2]};
    const std::array<double,3> current{ana::carbon12::detector_x_mm,ana::carbon12::detector_y_mm,ana::carbon12::detector_z_mm};
    const std::filesystem::path source(input_file);
    const auto prefix=(source.parent_path()/(source.stem().string()+"_geometry_joint_fit")).string();
    std::ofstream report(prefix+".txt");
    report<<"Coordinate system: right-handed X left, Y up, Z downstream.\n";
    report<<"Source "<<input_file<<"; current calibration; alpha gate, unmerged, no charge sharing; no stored kinematic gate.\n"
          <<"Bounds: x,y [-3,3] mm; z [38,43] mm. Beam 25 MeV fixed. Strip mean uncertainty floor 0.03 MeV.\n"
          <<"Strip peak cells: gs="<<peaks[0].size()<<" 4.44="<<peaks[1].size()<<'\n'
          <<"FITTED x="<<fitted[0]<<" y="<<fitted[1]<<" z="<<fitted[2]<<" chi2="<<objective(fitted.data())
          <<" ndf="<<peaks[0].size()+peaks[1].size()-3<<'\n'
          <<"CURRENT chi2="<<objective(current.data())<<'\n';
    auto* canvas=new TCanvas("c_geometry_joint","Joint ground/excited-state geometry fit",1100,550);canvas->Divide(2,1);
    std::vector<TH1D*> saved;
    for(int state=0;state<2;++state){
        canvas->cd(state+1)->SetLeftMargin(.15);
        auto* legend=new TLegend(.52,.75,.9,.9);
        for(int mode=0;mode<2;++mode){
            const auto& xyz=mode==0?current:fitted;
            const double expected=expected_excitation[state];
            auto* h=new TH1D(Form("h_ex_s%d_mode%d",state,mode),
                state==0?"Ground state;Excitation energy [MeV];Particles / 0.01 MeV":"4.44 MeV state;Excitation energy [MeV];Particles / 0.01 MeV",200,expected-1,expected+1);
            h->SetDirectory(nullptr);h->SetStats(false);h->SetLineColor(mode==0?kBlue:kRed);
            for(const auto& d:deposits[state])h->Fill(excitation(d.energy,theta(d.radius,d.phi,xyz[0],xyz[1],xyz[2])));
            h->GetXaxis()->SetRangeUser(expected-.5,expected+.5);
            const double center=h->GetBinCenter(h->GetMaximumBin());h->GetXaxis()->SetRange(0,0);
            TF1 peak_fit("joint_ex_peak","gaus(0)+pol1(3)",center-.22,center+.22);
            peak_fit.SetParameters(h->GetMaximum(),center,.08,0,0);
            peak_fit.SetParLimits(0,0,1e9);peak_fit.SetParLimits(1,center-.15,center+.15);peak_fit.SetParLimits(2,.015,.25);
            if(int(h->Fit(&peak_fit,"QRSN"))!=0)throw std::runtime_error("Excitation peak fit failed");
            report<<"state="<<state<<" mode="<<(mode==0?"CURRENT":"JOINT")<<" peak="<<peak_fit.GetParameter(1)
                  <<" sigma="<<peak_fit.GetParameter(2)<<" chi2_state="<<chi2_state(state,xyz.data())<<'\n';
            h->GetXaxis()->SetRangeUser(expected-.5,expected+.5);h->Draw(mode==0?"HIST":"HIST SAME");
            legend->AddEntry(h,mode==0?"Current geometry":"Joint X/Y/Z fit","l");saved.push_back(h);
        }
        legend->Draw();auto* line=new TLine(expected_excitation[state],0,expected_excitation[state],saved[2*state]->GetMaximum());line->SetLineStyle(2);line->Draw();
    }
    canvas->SaveAs((prefix+".png").c_str());TFile output((prefix+".root").c_str(),"RECREATE");
    for(auto* h:saved)h->Write();canvas->Write();
    report.close();std::ifstream results(prefix+".txt");std::cout<<results.rdbuf();
}
