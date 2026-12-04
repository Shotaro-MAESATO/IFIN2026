// First draw three center lines on a representative channel (click each end).
// .x macro/project_amax_bands.C(true,1,0)
// Reuse those lines for all segments and channels:
// .x macro/project_amax_bands.C()
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLine.h>
#include <TROOT.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace am_band {
// Half-widths in soft Amax units. Tune using the saved overlays.
constexpr double search_width = 0.035;
constexpr double cut_width = 0.012;
constexpr int min_slice_counts = 12;
constexpr int nx = 250, ny = 250;
using Map = std::unique_ptr<TH2D>;
using Maps = std::array<std::array<Map,16>,5>;

Maps read_maps(const char* path, const char* label)
{
    TFile file(path);
    auto* tree=file.Get<TTree>("tree");
    if (!tree) throw std::runtime_error(std::string("Missing tree: ")+path);
    Maps maps;
    for(int s=0;s<5;++s) for(int c=0;c<16;++c){
        maps[s][c]=std::make_unique<TH2D>(Form("%s_s%d_ch%d",label,s+1,c),
            Form("%s Seg%d Ch%d;Energy [MeV];Soft Amax",label,s+1,c),nx,0,25,ny,0,1);
        maps[s][c]->SetDirectory(nullptr);
    }
    TTreeReader reader(tree);
    TTreeReaderValue<std::vector<int>> seg(reader,"seg_si"), ch(reader,"ch_si");
    TTreeReaderValue<std::vector<double>> energy(reader,"energy_hard"), amax(reader,"amax");
    while(reader.Next()){
        for(size_t i=0;i<seg->size();++i){
            int s=seg->at(i), c=ch->at(i);
            if(s>=1 && s<=5 && c>=0 && c<16 && std::isfinite(energy->at(i)) && std::isfinite(amax->at(i)))
                maps[s-1][c]->Fill(energy->at(i),amax->at(i));
        }
    }
    if(reader.GetEntryStatus()!=TTreeReader::kEntryBeyondEnd) throw std::runtime_error("Input branch read failed");
    return maps;
}

void project(TH2D& signal, TH2D& background, const std::array<TLine,3>& seeds,TDirectory& dir)
{
    dir.cd();
    signal.Write(); background.Write();
    std::array<TGraph,3> lower,upper;
    TH1D* spectra[2][3];
    for(int sample=0;sample<2;++sample) for(int b=0;b<3;++b){
        auto name=Form("h_%s_band%d",sample?"bg":"natC",b+1);
        spectra[sample][b]=new TH1D(name,"Band projection;Energy [MeV];Hits",nx,0,25);
    }
    TH1D support("h_supported_slices","Accepted energy slices;Band;Slices",3,0.5,3.5);
    TH2I mask("h_band_selection","Band assignment (0 = unselected);Energy [MeV];Soft Amax",nx,0,25,ny,0,1);
    auto* yaxis=signal.GetYaxis();
    for(int x=1;x<=nx;++x){
        double e=signal.GetXaxis()->GetBinCenter(x);
        std::array<double,3> center;
        center.fill(NAN);
        for(int b=0;b<3;++b){
            const auto& line=seeds[b];
            if(e<std::min(line.GetX1(),line.GetX2()) || e>std::max(line.GetX1(),line.GetX2())) continue;
            double prior=line.GetY1()+(e-line.GetX1())*(line.GetY2()-line.GetY1())/(line.GetX2()-line.GetX1());
            int best=0; double score=0;
            for(int y=2;y<ny;++y){
                if(std::abs(yaxis->GetBinCenter(y)-prior)>search_width) continue;
                double n=signal.Integral(std::max(1,x-2),std::min(nx,x+2),y-1,y+1);
                if(n>score){score=n;best=y;}
            }
            if(score<min_slice_counts) continue;
            center[b]=yaxis->GetBinCenter(best);
            support.Fill(b+1);
            lower[b].SetPoint(lower[b].GetN(),e,center[b]-cut_width);
            upper[b].SetPoint(upper[b].GetN(),e,center[b]+cut_width);
        }
        for(int y=1;y<=ny;++y){
            int selected=-1;
            for(int b=0;b<3;++b){
                if(!std::isfinite(center[b]) || std::abs(yaxis->GetBinCenter(y)-center[b])>cut_width) continue;
                if(selected>=0){selected=-1;break;} // Exclude overlapping cuts.
                selected=b;
            }
            if(selected<0) continue;
            mask.SetBinContent(x,y,selected+1);
            spectra[0][selected]->AddBinContent(x,signal.GetBinContent(x,y));
            spectra[1][selected]->AddBinContent(x,background.GetBinContent(x,y));
        }
    }
    mask.Write();support.Write();
    TCanvas canvas("c_bands","Band selection",1000,700);
    signal.Draw("COLZ");
    for(int b=0;b<3;++b){
        for(auto* graph:{&lower[b],&upper[b]}){
            graph->SetMarkerColor(b==0?kRed:b==1?kMagenta+1:kOrange+7);
            graph->SetMarkerStyle(7);
            if(graph->GetN()) graph->Draw("P SAME");
        }
        for(auto& row:spectra){row[b]->ResetStats();row[b]->Write();}
    }
    canvas.Write();
}
}

void project_amax_bands(bool define_seeds=false,int segment=1,int channel=0,
                        const char* natC="rootfile/event0184.root",const char* bg="rootfile/event0183.root",
                        const char* seed_file="rootfile/amax_band_seeds.root",
                        const char* output="rootfile/amax_band_projections.root")
{
    using namespace am_band;
    auto signal=read_maps(natC,"natC");
    auto& reference=*signal.at(segment-1).at(channel);
    std::array<TLine,3> seeds;
    if(define_seeds){
        TCanvas c("c_seed_input","Click start and end of each of the three bands",1000,700);
        reference.Draw("COLZ");
        for(int b=0;b<3;++b){
            std::cout<<"Band "<<b+1<<": click start and end along the center line"<<std::endl;
            auto* line=dynamic_cast<TLine*>(c.WaitPrimitive("TLine","Line"));
            if(!line || line->GetX1()==line->GetX2())throw std::runtime_error("Missing or vertical seed line");
            seeds[b]=*line;
        }
        TFile file(seed_file,"RECREATE");
        if(file.IsZombie())throw std::runtime_error("Cannot save seed lines");
        for(int b=0;b<3;++b)seeds[b].Write(Form("band%d",b+1));
    }else{
        TFile file(seed_file);
        for(int b=0;b<3;++b){
            auto* line=file.Get<TLine>(Form("band%d",b+1));
            if(!line)throw std::runtime_error("Define the three seed lines first");
            seeds[b]=*line;
        }
    }
    auto background=read_maps(bg,"bg");
    TFile file(output,"RECREATE");
    if(file.IsZombie())throw std::runtime_error("Cannot open output");
    for(int s=0;s<5;++s){
        auto* seg=file.mkdir(Form("seg%d",s+1));
        for(int c=0;c<16;++c)project(*signal[s][c],*background[s][c],seeds,*seg->mkdir(Form("ch%d",c)));
    }
}
