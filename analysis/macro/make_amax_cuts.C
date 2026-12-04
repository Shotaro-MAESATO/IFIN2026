// From analysis: .x macro/make_amax_cuts.C(1, 0)
// Click around each band, then double-click to close the polygon.
#include <TCanvas.h>
#include <TCutG.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH2D.h>
#include <TROOT.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>

void make_amax_cuts(int segment = 1, int channel = 0,
                    const char* input_path = "rootfile/event0184.root",
                    const char* output_path = "rootfile/amax_energy_cuts.root")
{
    if (gROOT->IsBatch())
        throw std::runtime_error("Run this macro in interactive ROOT to draw cuts.");
    if (segment < 1 || segment > 5 || channel < 0 || channel > 15)
        throw std::invalid_argument("Expected silicon segment 1-5 and channel 0-15.");

    TDirectory::TContext restore;
    TFile input(input_path);
    auto* tree = input.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Cannot read input tree.");
    gROOT->cd();

    TH2D histogram("h_amax_cut_input",
                   Form("Seg%d Ch%d;Energy (energy_hard) [MeV];Soft Amax", segment, channel),
                   500, 0, 25, 200, 0, 1);
    const TString selection = Form("seg_si==%d && ch_si==%d && TMath::Finite(amax) && TMath::Finite(energy_hard)",
                                   segment, channel);
    if (tree->Draw("amax:energy_hard>>h_amax_cut_input", selection, "goff") <= 0 ||
        histogram.Integral() == 0)
        throw std::runtime_error("No visible hits for this segment and channel.");

    auto* canvas = new TCanvas("", "Draw three Amax vs Energy bands", 1000, 700);
    canvas->cd();
    histogram.SetStats(false);
    histogram.DrawCopy("COLZ");
    canvas->Update();

    std::unique_ptr<TCutG> cuts[3];
    for (int i = 0; i < 3; ++i) {
        std::cout << "Band " << i + 1 << ": click around the band; double-click to finish." << std::endl;
        auto* drawn = dynamic_cast<TCutG*>(canvas->WaitPrimitive("CUTG", "CutG"));
        if (!drawn || drawn->GetN() < 4 || !(std::abs(drawn->Area()) > 0))
            throw std::runtime_error("Incomplete polygon; no cuts saved.");
        drawn->SetName(Form("drawn_band%d", i + 1));
        drawn->SetVarX("energy_hard");
        drawn->SetVarY("amax");
        drawn->SetLineColor(i == 0 ? kRed + 1 : i == 1 ? kMagenta + 1 : kOrange + 7);
        drawn->SetLineWidth(2);
        cuts[i] = std::make_unique<TCutG>(*drawn);
        cuts[i]->SetName(Form("band%d", i + 1));
        canvas->Modified();
        canvas->Update();
    }

    TFile output(output_path, "CREATE");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create output; choose a new output filename.");
    for (const auto& cut : cuts)
        if (cut->Write() <= 0) throw std::runtime_error("Cannot write cut.");
    TParameter<int>("segment", segment).Write();
    TParameter<int>("channel", channel).Write();
    std::cout << "Saved band1, band2 and band3 to " << output_path << std::endl;
}
