// .x macro/check_ground_state_geometry.C("rootfile/event0178.root")
// Recompute excitation with the configured geometry without using the stored g.s. gate.
#include "fit_silicon_center_distance.C"
#include <TLine.h>
void scan_ground_state_geometry(const char* input_file="rootfile/event0178.root")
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
    struct Geometry {double z,x,y,peak4;};
    std::vector<Geometry> geometries;
    std::ifstream scan("rootfile/event0178_center_z_scan.txt");
    bool scan_right_handed = false;
    for(std::string line;std::getline(scan,line);){
        if (line.find("Coordinate system: right-handed") != std::string::npos) scan_right_handed = true;
        std::istringstream row(line);double z,x,y,chi,ndf,peak,sigma,mean;
        if(row>>z>>x>>y>>chi>>ndf>>peak>>sigma>>mean)geometries.push_back({z,scan_right_handed ? x : -x,y,peak});
    }
    if(geometries.size()!=17)throw std::runtime_error("Missing distance scan");
    std::vector<TH1D*> histograms;
    for(size_t i=0;i<geometries.size();++i){
        auto* h=new TH1D(Form("h_gs_z_%zu",i),"Ground state;Excitation energy [MeV];Particles / 0.01 MeV",300,-1.5,1.5);
        h->SetDirectory(nullptr);h->SetStats(false);histograms.push_back(h);
    }
    for(Long64_t row=0;row<tree->GetEntries();++row){
        if(tree->GetEntry(row)<=0)throw std::runtime_error("Read failure");
        for(size_t p=0;p<energy->size();++p){
            phi->at(p) = ana::silicon_coordinates::stored_phi_rad(phi->at(p), input_right_handed);
            // Match the clean-particle selection used in the distance scan.
            if(!alpha->at(p) || jm->at(p) || om->at(p) || neighbor->at(p)>=0)continue;
            for(size_t i=0;i<geometries.size();++i){
                const auto& g=geometries[i];
                const double angle=center_distance_check::theta(radius->at(p),phi->at(p),g.x,g.y,g.z);
                if(angle<30 || angle>50)continue;
                const double ex=center_distance_check::excitation(energy->at(p),angle);
                if(std::isfinite(ex) && ex>=-1.5 && ex<1.5)histograms[i]->Fill(ex);
            }
        }
    }
    const std::filesystem::path source(input_file);
    const auto prefix=(source.parent_path()/(source.stem().string()+"_gs_z_scan")).string();
    std::ofstream report(prefix+".txt");
    report<<"X/Y at each z taken from the 4.44-MeV fit; alpha unmerged, no radial sharing, theta_lab 30-50.\n"
          <<"z_mm x_mm y_mm gs_peak_MeV gs_sigma_MeV peak4_minus_4p44_MeV\n";
    auto* ground=new TGraph;auto* excited=new TGraph;
    ground->SetName("g_ground_peak_vs_z");excited->SetName("g_excited_peak_residual_vs_z");
    ground->SetTitle("Peak displacement with detector distance;Distance z [mm];Peak - expected excitation [MeV]");
    ground->SetMarkerStyle(20);ground->SetLineColor(kBlue);ground->SetMarkerColor(kBlue);
    excited->SetMarkerStyle(21);excited->SetLineColor(kRed);excited->SetMarkerColor(kRed);
    std::vector<double> means;
    for(size_t i=0;i<geometries.size();++i){
        auto* h=histograms[i];h->GetXaxis()->SetRangeUser(-.5,.5);
        const double center=h->GetBinCenter(h->GetMaximumBin());h->GetXaxis()->SetRange(0,0);
        TF1 fit("gs_scan_fit","gaus(0)+pol1(3)",center-.25,center+.25);
        fit.SetParameters(h->GetMaximum(),center,.08,0,0);
        fit.SetParLimits(0,0,1e9);fit.SetParLimits(1,center-.15,center+.15);fit.SetParLimits(2,.015,.25);
        if(int(h->Fit(&fit,"QRSN"))!=0)throw std::runtime_error("Ground peak fit failed");
        const auto& g=geometries[i];const double mean=fit.GetParameter(1);
        means.push_back(mean);ground->SetPoint(i,g.z,mean);excited->SetPoint(i,g.z,g.peak4-4.44);
        report<<g.z<<' '<<g.x<<' '<<g.y<<' '<<mean<<' '<<fit.GetParameter(2)<<' '<<g.peak4-4.44<<'\n';
    }
    bool crossed=false;
    for(size_t i=1;i<means.size();++i)if(means[i-1]*means[i]<=0){
        const double z=geometries[i-1].z-means[i-1]*(geometries[i].z-geometries[i-1].z)/(means[i]-means[i-1]);
        report<<"Ground-state zero crossing: z="<<z<<" mm\n";crossed=true;
    }
    if(!crossed)report<<"No ground-state zero crossing in 40-41.6 mm.\n";
    auto* canvas=new TCanvas("c_gs_z_scan","Ground and excited-state distance dependence",850,650);
    canvas->SetLeftMargin(.15);ground->Draw("ALP");ground->GetYaxis()->SetRangeUser(-.07,.23);
    excited->Draw("LP SAME");auto* zero=new TLine(40,0,41.6,0);zero->SetLineStyle(2);zero->Draw();
    auto* legend=new TLegend(.18,.72,.54,.88);legend->AddEntry(ground,"Ground state (expected 0)","lp");
    legend->AddEntry(excited,"4.44 MeV state (minus 4.44)","lp");legend->Draw();
    canvas->SaveAs((prefix+".png").c_str());
    TFile output((prefix+".root").c_str(),"RECREATE");ground->Write();excited->Write();for(auto* h:histograms)h->Write();canvas->Write();
    report.close();std::ifstream results(prefix+".txt");std::cout<<results.rdbuf();
}
