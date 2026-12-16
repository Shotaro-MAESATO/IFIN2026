// .x macro/silicon_reco_by_segment.C+("rootfile/event0178_review.root")
// Save a separate ROOT file and PNG beside the input. No particle-ID or energy cuts.
#include "../silicon_reconstruction.hpp"

#include <TCanvas.h>
#include <TError.h>
#include <TFile.h>
#include <TLatex.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace silicon_segment_check {

void draw_rate(TProfile& rate, int color, const char* heading)
{
    gPad->SetMargin(0.13, 0.04, 0.12, 0.15);
    gPad->SetTicks(1, 1);
    auto* bars = rate.ProjectionX((std::string(rate.GetName()) + "_view").c_str());
    bars->SetDirectory(nullptr);
    bars->SetBit(TObject::kCanDelete);
    bars->SetTitle("");
    bars->SetStats(false);
    bars->SetMinimum(0);
    bars->SetMaximum(100);
    bars->SetFillColor(color);
    bars->SetLineWidth(0);
    bars->SetBarWidth(0.70);
    bars->SetBarOffset(0.15);
    bars->GetXaxis()->SetTitle("");
    bars->GetXaxis()->SetLabelSize(0.06);
    bars->GetYaxis()->SetTitle("Reconstructed events [%]");
    bars->GetYaxis()->SetTitleOffset(1.35);
    bars->Draw("BAR HIST");

    TLatex text;
    text.SetTextFont(62);
    text.SetTextSize(0.043);
    text.DrawLatexNDC(0.13, 0.938, "Silicon reconstruction rate");
    text.SetTextFont(42);
    text.SetTextSize(0.035);
    text.DrawLatexNDC(0.13, 0.88, heading);
    text.SetTextSize(0.042);
    text.SetTextAlign(21);
    for (int bin = 1; bin <= 4; ++bin) {
        const double percent = rate.GetBinContent(bin);
        const char* value = rate.GetBinEntries(bin) ? Form("%.2f%%", percent) : "n/a";
        text.DrawLatex(bin, std::min(95., percent + 1.6), value);
    }
}

} // namespace silicon_segment_check

void silicon_reco_by_segment(const char* input_file = "rootfile/event0178_review.root") try
{
    TFile input(input_file, "READ");
    auto* tree = input.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Missing input tree");
    TTreeReader reader(tree);
    using Indices = TTreeReaderValue<std::vector<int>>;
    Indices segments(reader, "seg_si");
    Indices channels(reader, "ch_si");
    Indices junction(reader, "junction_index_si");
    Indices ohmic(reader, "ohmic_index_si");
    ana::si_reco::SegmentMatchRates rates;
    Long64_t entries = 0;
    while (reader.Next()) {
        ++entries;
        if (segments->size() != channels->size() || junction->size() != ohmic->size())
            throw std::runtime_error("Inconsistent hit or particle vector lengths");
        ana::si_reco::SegmentActivity event;
        for (size_t hit = 0; hit < segments->size(); ++hit)
            event.observe_hit(segments->at(hit), channels->at(hit));

        // Count actual particles, including recovered ones, even for incomplete events.
        for (size_t particle = 0; particle < junction->size(); ++particle) {
            const int segment = segments->at(junction->at(particle));
            const int back = ohmic->at(particle);
            if (segments->at(back) != 5 || channels->at(back) / 4 != segment - 1)
                throw std::runtime_error("Inconsistent reconstructed segment");
            event.observe_particle(segment);
        }
        rates.fill(event);
    }
    if (entries == 0 || entries != tree->GetEntries())
        throw std::runtime_error("No events or incomplete tree read");

    const std::filesystem::path source(input_file);
    const auto prefix = (source.parent_path() / (source.stem().string() + "_reco_by_segment")).string();
    auto* canvas = new TCanvas(("c_" + source.stem().string() + "_reco_by_segment").c_str(),
                               "Silicon reconstruction by segment", 1320, 550);
    canvas->Divide(2, 1);
    canvas->cd(1);
    silicon_segment_check::draw_rate(rates.both_sides, kAzure - 4, "Among events with Junction and Ohmic hits");
    canvas->cd(2);
    silicon_segment_check::draw_rate(rates.ohmic, kTeal + 3, "Among events with an Ohmic hit");
    canvas->SaveAs((prefix + ".png").c_str());

    TFile output((prefix + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot create output ROOT file");
    rates.visit([&](const char* path, TH1& hist) {
        auto* directory = output.GetDirectory(path);
        if (!directory) directory = output.mkdir(path);
        if (!directory || directory->WriteTObject(&hist) <= 0)
            throw std::runtime_error("Cannot write segment histogram");
    });
    canvas->Write();
    std::cout << "Seg   matched   both   Ohmic   matched/both   matched/Ohmic\n";
    for (int bin = 1; bin <= 4; ++bin) {
        std::cout << bin << "   " << Long64_t(rates.matched.GetBinContent(bin))
                  << "   " << Long64_t(rates.both_sides.GetBinEntries(bin))
                  << "   " << Long64_t(rates.ohmic.GetBinEntries(bin));
        for (auto* rate : {&rates.both_sides, &rates.ohmic}) {
            if (rate->GetBinEntries(bin))
                std::cout << Form("   %.3f +/- %.3f %%", rate->GetBinContent(bin), rate->GetBinError(bin));
            else
                std::cout << "   n/a";
        }
        std::cout << '\n';
    }
}
catch (const std::exception& error)
{
    ::Error("silicon_reco_by_segment", "%s", error.what());
}
