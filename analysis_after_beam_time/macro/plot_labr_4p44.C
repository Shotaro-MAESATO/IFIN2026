// From the analysis directory: .x macro/plot_labr_4p44.C(0)
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TString.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include <array>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

void plot_labr_4p44(int labr_id)
{
    constexpr int run_number = 178;
    constexpr int strip_count = 16;
    constexpr int detector_count = 25;
    if (labr_id < 0 || labr_id >= detector_count) {
        throw std::invalid_argument("Expected a ROSPHERE detector ID from 0 to 24.");
    }

    const TString path = TString::Format("rootfile/event%04d.root", run_number);
    TFile file(path, "READ");
    auto* tree = file.Get<TTree>("tree");
    if (!tree) throw std::runtime_error(std::string("Cannot open tree in ") + path.Data());

    TTreeReader reader(tree);
    TTreeReaderValue<std::vector<bool>> gate(reader, "kinema_gate_4p44_si");
    TTreeReaderValue<std::vector<int>> junction(reader, "junction_index_si");
    TTreeReaderValue<std::vector<int>> strip(reader, "ch_si");
    TTreeReaderValue<std::vector<int>> detector(reader, "id_labr");
    TTreeReaderValue<std::vector<double>> energy(reader, "energy_labr");
    TTreeReaderValue<std::vector<double>> dt(reader, "dt_ns_labr");

    const char* rings[] = {"A", "B", "C", "-B", "-A"};
    const TString label = TString::Format("%s%d", rings[labr_id / 5], labr_id % 5 + 1);
    std::array<std::unique_ptr<TH1D>, strip_count> energies, times;
    for (int ch = 0; ch < strip_count; ++ch) {
        const TString title = TString::Format("%s | 4.44 MeV state | Junction Ch%d", label.Data(), ch);
        energies[ch] = std::make_unique<TH1D>(Form("energy_ch%d", ch),
            title + ";Gamma energy [MeV];Hits / 20 keV", 1000, 0., 20.);
        times[ch] = std::make_unique<TH1D>(Form("dt_ch%d", ch),
            title + ";Hit - module ref [ns];Hits / ns", 2000, -1000., 1000.);
        energies[ch]->SetDirectory(nullptr);
        times[ch]->SetDirectory(nullptr);
    }

    while (reader.Next()) {
        // Count a gamma hit once per distinct gated strip number, across Junction segments.
        std::array<bool, strip_count> selected{};
        bool has_selected_strip = false;
        for (size_t p = 0; p < gate->size(); ++p) {
            if (!gate->at(p)) continue;
            const int ch = strip->at(junction->at(p));
            selected.at(ch) = true;
            has_selected_strip = true;
        }
        if (!has_selected_strip) continue;

        for (size_t hit = 0; hit < detector->size(); ++hit) {
            if (detector->at(hit) != labr_id) continue;
            const double e = energy->at(hit);
            const double t = dt->at(hit);
            for (int ch = 0; ch < strip_count; ++ch) {
                if (!selected[ch]) continue;
                if (std::isfinite(e)) energies[ch]->Fill(e);
                if (std::isfinite(t)) times[ch]->Fill(t);
            }
        }
    }
    if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd) {
        throw std::runtime_error("Cannot read the required branches from the built-event tree.");
    }

    auto draw = [&](const char* quantity, const auto& histograms) {
        const TString name = TString::Format("c_%s_run%04d_id%d", quantity, run_number, labr_id);
        auto* canvas = new TCanvas(name, Form("Run %04d | %s | %s", run_number, label.Data(), quantity),
                                   1400, 950);
        canvas->Divide(4, 4);
        for (int ch = 0; ch < strip_count; ++ch) {
            canvas->cd(ch + 1);
            // The pad owns the copy after the input file closes and the macro returns.
            histograms[ch]->DrawCopy("hist");
        }
        canvas->Update();
    };
    draw("dt_ns_labr", times);
    draw("energy_labr", energies);
}
