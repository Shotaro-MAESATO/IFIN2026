// From the analysis directory: .x macro/chk_bg_ration.C(1, 0)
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
void fill_amax_energy(const char* path, const char* sample, int segment, int channel)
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
}
}

void chk_bg_ration(int segment = 0, int channel = 0,
                   const char* natC = "rootfile/event0184.root",
                   const char* blank = "rootfile/event0183.root")
{
    fill_amax_energy(natC, "natC", segment, channel);
    fill_amax_energy(blank, "bg", segment, channel);
}
