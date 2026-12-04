// From the analysis directory: .x macro/chk_bg_ration.C(1, 0)
#include <TCanvas.h>
#include <TLegend.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH2D.h>
#include <TROOT.h>
#include <TString.h>
#include <TTree.h>

#include <iostream>
#include <stdexcept>
#include <string>

namespace {
TH2D* fill_amax_energy(const char* path, const char* sample, int segment, int channel)
{
    TDirectory::TContext restore_directory;
    TFile input(path, "READ");
    auto* tree = input.Get<TTree>("tree");
    if (input.IsZombie() || !tree)
        throw std::runtime_error(std::string("Cannot open tree in ") + path);

    // Keep the result available in ROOT after the input file closes.
    gROOT->cd();
    const TString name = Form("amaxVsEnergy_%d_%d_%s", segment, channel, sample);
    auto* hist = gDirectory->Get<TH2D>(name);
    if (!hist) {
        const TString title = Form("%s Amax vs Energy - Seg%d Ch%d;Energy [MeV];Soft Amax",
                                   sample, segment, channel);
        hist = new TH2D(name, title, 500, 0, 25, 200, 0, 1);
        hist->SetDirectory(gDirectory);
    }
    const TString expression = "amax:energy_hard>>" + name;
    const TString selection = Form("seg_si==%d && ch_si==%d", segment, channel);
    if (tree->Draw(expression, selection, "goff") < 0)
        throw std::runtime_error(std::string("Cannot read silicon branches in ") + path);
    std::cout << path << " -> " << name << ": " << hist->GetEntries() << " hits\n";
    return hist;
}
}

void chk_bg_ratio(int segment = 0, int channel = 0,
                   const char* natC = "rootfile/event0184.root",
                   const char* blank = "rootfile/event0183.root")
{
    auto* carbon = fill_amax_energy(natC, "natC", segment, channel);
    auto* background = fill_amax_energy(blank, "bg", segment, channel);
    const TString name = Form("c_amax_bg_seg%d_ch%d", segment, channel);
    auto* canvas = dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject(name));
    if (canvas) canvas->Clear();
    else canvas = new TCanvas(name, name, 1500, 500);
    canvas->Divide(3, 1);
    canvas->cd(1);
    carbon->Draw("COLZ");
    canvas->cd(2);
    background->Draw("COLZ");
    canvas->cd(3);
    auto* carbon_outline = carbon->DrawCopy("CONT3");
    carbon_outline->SetTitle(Form("natC and background - Seg%d Ch%d", segment, channel));
    carbon_outline->SetStats(false);
    carbon_outline->SetLineColor(kBlue + 1);
    carbon_outline->SetContour(8);
    auto* background_outline = background->DrawCopy("CONT3 SAME");
    background_outline->SetLineColor(kRed + 1);
    background_outline->SetLineStyle(2);
    background_outline->SetContour(8);
    auto* legend = new TLegend(0.65, 0.76, 0.89, 0.89);
    legend->AddEntry(carbon_outline, "natC", "l");
    legend->AddEntry(background_outline, "Background", "l");
    legend->SetBit(TObject::kCanDelete);
    legend->Draw();
    canvas->Modified();
    canvas->Update();
}

// ROOT calls the entry point matching the macro filename for .x.
void chk_bg_ration(int segment = 0, int channel = 0,
                   const char* natC = "rootfile/event0184.root",
                   const char* blank = "rootfile/event0183.root")
{
    chk_bg_ratio(segment, channel, natC, blank);
}
