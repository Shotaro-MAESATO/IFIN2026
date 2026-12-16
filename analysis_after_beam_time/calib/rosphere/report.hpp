#pragma once
#include "fit.hpp"
#include <TCanvas.h>
#include <TLatex.h>
#include <TDirectory.h>
#include <fstream>
#include <iomanip>

namespace rosphere_cal {
inline void drawSpectrum(TH1& input, const char* title, double left, double right,
                         const Peaks& peaks, int first, int last)
{
    auto* h = input.DrawCopy("HIST");
    h->SetTitle(title);
    h->SetStats(false);
    h->SetLineColor(kBlue+2);
    h->GetXaxis()->SetRangeUser(left,right);
    h->SetMinimum(0);
    h->SetMaximum(1.38*std::max(1.,h->GetMaximum()));
    TLatex text;
    text.SetNDC();
    text.SetTextSize(.036);
    for (int i=first; i<=last; ++i) {
        const auto& p = peaks[i];
        if (!p.curve) continue;
        p.curve->SetLineColor(i==5 ? kGreen+2 : kRed+1);
        p.curve->DrawCopy("same");
        p.curve->Write();
        text.SetTextColor(p.curve->GetLineColor());
        text.DrawLatex(.19,.84-.055*(i-first),Form("%s   %.2f #pm %.2f ADC%s",
                       lines[i],p.x,p.error,p.valid ? "" : "   rejected"));
    }
}

inline void drawScale(const Peaks& peaks, Calibration q)
{
    if (!q.points) return;
    TGraphErrors graph;
    TGraph residual;
    for (int i=0; i<q.points; ++i) {
        graph.SetPoint(i,peaks[i].x,energies[i]);
        graph.SetPointError(i,peaks[i].error,0);
        residual.SetPoint(i,energies[i],1000*(q.energy(peaks[i].x)-energies[i]));
    }
    graph.SetTitle(Form("%d-point calibration;ADC;Energy [MeV]",q.points));
    graph.SetMarkerStyle(20);
    graph.DrawClone("AP");
    TF1 curve("energy_scale","pol2",0,peaks[q.points-1].x*1.05,TF1::EAddToList::kNo);
    curve.SetParameters(q.a,q.b,q.c);
    curve.DrawCopy("same");
    curve.Write();
    graph.Write("calibration");
    residual.SetTitle("Calibration residuals;Reference energy [MeV];Fit - reference [keV]");
    residual.SetMarkerStyle(20);
    residual.Write("residuals");
}

inline void report(TCanvas& page, TDirectory& dir, std::ostream& log, int id,
                   TH1& cs, TH1& co, TH1* high, const Peaks& peaks, Calibration q)
{
    dir.cd();
    cs.Write();
    co.Write();
    if (high) high->Write();
    const auto name = detectorName(id);
    for (int i=0; i<6; ++i) {
        const auto& p = peaks[i];
        if (!p.curve) continue;
        const double residual = i<q.points ? 1000*(q.energy(p.x)-energies[i]) : NAN;
        log << name << '\t' << lines[i] << '\t' << p.status << '\t' << p.covariance
            << '\t' << p.valid << '\t' << (i<q.points) << '\t' << p.x << '\t' << p.error
            << '\t' << p.sigma << '\t' << p.significance << '\t' << residual << '\n';
    }
    page.Clear();
    page.Divide(high ? 3 : 2,2);
    for (int pad=1; pad<=(high ? 6 : 4); ++pad) {
        auto* panel = page.cd(pad);
        panel->SetLeftMargin(.16);
        panel->SetBottomMargin(.13);
    }
    page.cd(1);
    drawSpectrum(cs,(name+"   Cs-137").c_str(),510,830,peaks,0,0);
    page.cd(2);
    drawSpectrum(co,(name+"   Co-60").c_str(),950,1460,peaks,1,2);
    if (high) {
        page.cd(3);
        drawSpectrum(*high,(name+"   C-12").c_str(),3200,5400,peaks,3,3);
        page.cd(4);
        const auto title = name + (q.points==5 ? "   Ni + escape check" : "   Ni not used");
        const double left = q.points==5 ? peaks[5].x-380 : 6000;
        const double right = q.points==5 ? peaks[4].x+380 : 10800;
        drawSpectrum(*high,title.c_str(),left,right,peaks,4,5);
    }
    page.cd(high ? 5 : 3);
    drawScale(peaks,q);
    page.cd(high ? 6 : 4);
    if (q.points) {
        auto* graph = dir.Get<TGraph>("residuals");
        graph->DrawClone("AP");
        delete graph;
    } else {
        TLatex text;
        text.DrawLatex(.2,.5,"Calibration failed");
    }
    page.Update();
    page.Write("fits");
}
} // namespace rosphere_cal
