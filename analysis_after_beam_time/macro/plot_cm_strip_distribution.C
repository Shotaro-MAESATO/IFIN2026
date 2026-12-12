// Display CM angular distributions; retain full segment graphs in the input ROOT file.
#include <TFile.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TH1.h>
#include <memory>
#include <vector>
#include <stdexcept>

void plot_cm_strip_distribution(
    const char* input_path="rootfile/event0178_segment_pattern_strip_angular_distribution.root",
    const char* output_png="output/figures/event0178_segment_pattern_cm_per_sr.png",int first_segment=2)
{
    TFile input(input_path);
    TCanvas canvas("c_cm_strip_distribution","CM angular distribution",1000,700);
    canvas.SetLeftMargin(.14);canvas.SetRightMargin(.25);canvas.SetLogy();
    std::vector<std::unique_ptr<TGraphErrors>> graphs;
    TLegend legend(.77,.60,.995,.89);legend.SetTextSize(.026);
    double minimum=1e300,maximum=0;
    for(int state=0;state<2;++state)for(int seg=first_segment;seg<=4;++seg){
        auto* source=input.Get<TGraphErrors>(Form("g_%s_cm_seg%d_per_sr",state==0?"gs":"4p44",seg));
        if(!source)throw std::runtime_error("Missing per-strip CM graph");
        auto graph=std::make_unique<TGraphErrors>();
        graph->SetName(Form("g_cm_state%d_seg%d",state,seg));
        graph->SetLineColor(state==0?kBlue:kRed);graph->SetMarkerColor(state==0?kBlue:kRed);graph->SetMarkerStyle(19+seg);
        for(int p=0;p<source->GetN();++p){
            double x,y;source->GetPoint(p,x,y);if(y<=0)continue;
            const int next=graph->GetN();graph->SetPoint(next,x,y);graph->SetPointError(next,0,source->GetErrorY(p));
            minimum=std::min(minimum,y);maximum=std::max(maximum,y+source->GetErrorY(p));
        }
        if(!graph->GetN())continue;
        legend.AddEntry(graph.get(),Form("%s Seg%d",state==0?"g.s.":"4.44 MeV",seg),"p");graphs.push_back(std::move(graph));
    }
    if(graphs.empty())throw std::runtime_error("No positive angular points");
    auto* frame=canvas.DrawFrame(35,minimum*.5,70,maximum*2);
    frame->SetTitle("run0178: g.s. and 4.44 MeV;#theta_{cm} [deg];Particles / sr");
    for(auto&graph:graphs)graph->Draw("P SAME");legend.Draw();
    canvas.SaveAs(output_png);
    TFile output("rootfile/event0178_segment_pattern_cm_per_sr.root","RECREATE");
    for(auto&graph:graphs)graph->Write();canvas.Write();
}
