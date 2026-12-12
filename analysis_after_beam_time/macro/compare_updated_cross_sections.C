// Compare old and recalibrated/reconstructed event0307 CM distributions.
#include <TFile.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <stdexcept>
#include <limits>

void compare_updated_cross_sections(
    const char* old_file="../analysis/rootfile/event0307_strip_cross_section_without_seg1.root",
    const char* new_file="rootfile/event0307_angular_candidates_strip_cross_section_without_seg1.root",
    const char* prefix="rootfile/event0307_cross_section_comparison")
{
    TFile old_input(old_file),new_input(new_file);
    if(old_input.IsZombie() || new_input.IsZombie())throw std::runtime_error("Missing cross-section file");
    const char* states[]{"gs","4p44"};
    const int colors[]{kBlue+1,kOrange+7,kGreen+2};
    auto* canvas=new TCanvas("c_updated_cross_sections","CM cross sections before and after reanalysis",1200,650);
    canvas->Divide(2,1);
    std::vector<TGraphErrors*> graphs;
    for(int state=0;state<2;++state){
        auto* pad=canvas->cd(state+1);pad->SetLogy();pad->SetLeftMargin(.15);pad->SetRightMargin(.04);pad->SetTopMargin(.23);
        auto* legend=new TLegend(.13,.79,.97,.925);legend->SetNColumns(2);legend->SetTextSize(.027);
        TGraphErrors* first=nullptr;
        double ymin=std::numeric_limits<double>::infinity(),ymax=0;
        std::vector<TGraphErrors*> views;
        for(int seg=2;seg<=4;++seg)for(int mode=0;mode<2;++mode){
            auto& input=mode==0?old_input:new_input;
            const auto name=Form("g_%s_cm_seg%d_mb_sr",states[state],seg);
            auto* source=input.Get<TGraphErrors>(name);if(!source)throw std::runtime_error(name);
            auto* view=new TGraphErrors;
            view->SetName(Form("comparison_s%d_seg%d_mode%d",state,seg,mode));
            view->SetMarkerColor(colors[seg-2]);view->SetLineColor(colors[seg-2]);
            view->SetMarkerStyle((mode==0?24:20)+seg-2);view->SetMarkerSize(.85);
            for(int point=0;point<source->GetN();++point){
                const double x=source->GetPointX(point),y=source->GetPointY(point);
                if(y<=0)continue;const int n=view->GetN();
                view->SetPoint(n,x,y);view->SetPointError(n,0,source->GetErrorY(point));
                if(x>=35 && x<=70){ymin=std::min(ymin,y);ymax=std::max(ymax,y+source->GetErrorY(point));}
            }
            if(!first && view->GetN())first=view;
            legend->AddEntry(view,Form("Seg%d %s",seg,mode==0?"previous":"updated"),"p");
            views.push_back(view);graphs.push_back(view);
        }
        if(!first)throw std::runtime_error("Empty comparison");
        first->SetTitle(state==0?"Ground state;#theta_{cm} [deg];d#sigma/d#Omega [mb/sr]":"4.44 MeV state;#theta_{cm} [deg];d#sigma/d#Omega [mb/sr]");
        first->SetMinimum(ymin*.6);first->SetMaximum(ymax*1.5);first->Draw("AP");first->GetXaxis()->SetLimits(35,70);
        for(auto* view:views)if(view!=first)view->Draw("P SAME");legend->Draw();
    }
    canvas->SaveAs((std::string(prefix)+".png").c_str());canvas->SaveAs((std::string(prefix)+".pdf").c_str());
    TFile output((std::string(prefix)+".root").c_str(),"RECREATE");for(auto* g:graphs)g->Write();canvas->Write();
}
