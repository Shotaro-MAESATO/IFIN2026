// From analysis: .x macro/make_amax_cuts.C(184)       // Overview.
//                .x macro/make_amax_cuts.C(184, 1, 0) // Edit Seg1 Ch0.
#include <TCanvas.h>
#include <TCutG.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH2.h>
#include <TROOT.h>
#include <TString.h>

#include <cmath>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>

namespace {
TH1* draw_amax_channel(TFile& input, TFile* cuts, int seg, int ch)
{
    const TString path = Form("silicon/amax_energy/seg%d/ch%d_soft", seg, ch);
    auto* hist = input.Get<TH2>(path);
    if (!hist) throw std::runtime_error(std::string("Missing histogram: ") + path.Data());
    auto* view = hist->DrawCopy("COLZ");
    view->SetStats(false);
    if (cuts) {
        auto* cut = cuts->Get<TCutG>(Form("cut_seg%d_ch%d", seg, ch));
        if (cut) cut->DrawClone("L SAME");
    }
    return view;
}
}

void make_amax_cuts(int run, int segment = -1, int channel = -1)
{
    const bool overview = segment == -1 && channel == -1;
    if (run < 0 || run > 9999 || (!overview && (segment < 1 || segment > 5 || channel < 0 || channel > 15)))
    {
        std::cerr << "Use (run, segment 1-5, channel 0-15), e.g. .x macro/make_amax_cuts.C(184,1,0) for Seg1 Ch0.\n";
        return;
    }
    if (!overview && gROOT->IsBatch())
        throw std::runtime_error("Draw the cut in interactive ROOT.");

    TDirectory::TContext restore;
    const TString input_path = Form("rootfile/event%04d.root", run);
    const std::filesystem::path cut_path = Form("cutg/amax_cuts_run%04d.root", run);
    TFile input(input_path);
    if (input.IsZombie()) throw std::runtime_error(std::string("Cannot open ") + input_path.Data());
    std::unique_ptr<TFile> cuts;
    if (std::filesystem::exists(cut_path)) {
        cuts.reset(TFile::Open(cut_path.c_str()));
        if (!cuts || cuts->IsZombie()) throw std::runtime_error("Cannot read saved cuts.");
    }
    if (overview) {
        for (int seg = 1; seg <= 5; ++seg) {
            const TString name = Form("amax_run%04d_seg%d", run, seg);
            auto* canvas = dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject(name));
            if (canvas) canvas->Clear();
            else canvas = new TCanvas(name, name, 1200, 900);
            canvas->Divide(4, 4);
            for (int ch = 0; ch < 16; ++ch) {
                canvas->cd(ch + 1);
                draw_amax_channel(input, cuts.get(), seg, ch);
            }
            canvas->Update();
        }
        return;
    }

    auto* canvas = new TCanvas("", Form("Run %04d Seg%d Ch%d", run, segment, channel), 1000, 700);
    auto* view = draw_amax_channel(input, cuts.get(), segment, channel);
    cuts.reset();
    canvas->Update();
    if (view->GetEntries() == 0) throw std::runtime_error("Empty histogram; no cut saved.");
    std::cout << "Click around the region, then double-click to close the polygon." << std::endl;
    auto* cut = dynamic_cast<TCutG*>(canvas->WaitPrimitive("CUTG", "CutG"));
    if (!cut || cut->GetN() < 4 || !(std::abs(cut->Area()) > 0))
        throw std::runtime_error("Incomplete polygon; no cut saved.");
    cut->SetName(Form("cut_seg%d_ch%d", segment, channel));
    cut->SetVarX("energy_hard");
    cut->SetVarY("amax");
    cut->SetLineColor(kRed + 1);
    cut->SetLineWidth(2);
    std::filesystem::create_directories(cut_path.parent_path());
    TFile output(cut_path.c_str(), "UPDATE");
    if (output.IsZombie() || cut->Write(nullptr, TObject::kOverwrite) <= 0)
        throw std::runtime_error("Cannot write cut.");
    std::cout << "Saved " << cut->GetName() << " in " << cut_path << std::endl;
}
