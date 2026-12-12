// Run from analysis_after_beam_time:
// root -l -b -q 'macro/plot_junction_ohmic_by_segment.C+("../analysis/rootfile/event0307.root")'
// Match the stored J1-O1 diagnostic: exactly one strip on each face in the whole event.
// Fill before energy/time selection, using the original stored calibrated energies.
#include "../silicon_reconstruction.hpp"
#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResultPtr.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLine.h>
#include <TPaveText.h>
#include <TTree.h>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

void plot_junction_ohmic_by_segment(
    const char* input_path = "../analysis/rootfile/event0307.root")
{
    const double fit_min_mev = -0.30;
    const double fit_max_mev = 0.35;
    const TString prefix = "output/figures/event0307_j1_o1_seg";
    TFile input(input_path);
    auto* tree = input.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Missing input tree");
    std::vector<int>* segments = nullptr;
    std::vector<int>* channels = nullptr;
    std::vector<double>* energies = nullptr;
    std::vector<double>* timestamps = nullptr;
    tree->SetBranchStatus("*", false);
    auto bind = [&](const char* name, auto* address) {
        if (!tree->GetBranch(name)) throw std::runtime_error(name);
        tree->SetBranchStatus(name, true);
        tree->SetBranchAddress(name, address);
    };
    bind("seg_si", &segments);
    bind("ch_si", &channels);
    bind("energy_hard", &energies);
    bind("ts_corr_ns_si", &timestamps);
    std::array<std::unique_ptr<TH2D>, 4> correlations;
    std::array<std::unique_ptr<TH1D>, 4> differences;
    for (int index = 0; index < 4; ++index) {
        const int segment = index + 1;
        correlations[index] = std::make_unique<TH2D>(
            Form("h_energy_j1_o1_seg%d", segment),
            Form("Seg%d: J1 O1;Ohmic energy [MeV];Junction energy [MeV]", segment),
            250, 0, 25, 250, 0, 25);
        differences[index] = std::make_unique<TH1D>(
            Form("h_de_j1_o1_seg%d", segment),
            Form("Seg%d: J1 O1;E_{J}-E_{O} [MeV];Counts / 5 keV", segment),
            800, -2, 2);
        correlations[index]->SetDirectory(nullptr);
        differences[index]->SetDirectory(nullptr);
    }
    const auto entries = tree->GetEntries();
    for (Long64_t entry = 0; entry < entries; ++entry) {
        if (entry % 10000000 == 0) std::cout << "Reading " << entry << '/' << entries << std::endl;
        if (tree->GetEntry(entry) <= 0) throw std::runtime_error("Input read failure");
        const auto size = segments->size();
        if (size > ana::si_reco::max_strips) continue;
        if (channels->size() != size || energies->size() != size || timestamps->size() != size)
            throw std::runtime_error("Inconsistent hit vector sizes");
        int junction_index = -1;
        int ohmic_index = -1;
        int junction_count = 0;
        int ohmic_count = 0;
        bool valid = true;
        for (std::size_t hit = 0; hit < size; ++hit) {
            const int segment = segments->at(hit);
            const int channel = channels->at(hit);
            if (segment < 1 || segment > 5 || channel < 0 || channel >= 16
                || !std::isfinite(energies->at(hit)) || energies->at(hit) <= 0
                || !std::isfinite(timestamps->at(hit))) {
                valid = false;
                break;
            }
            if (segment == 5) {
                ++ohmic_count;
                ohmic_index = hit;
            } else {
                ++junction_count;
                junction_index = hit;
            }
        }
        if (!valid || junction_count != 1 || ohmic_count != 1) continue;
        const int segment_index = segments->at(junction_index) - 1;
        if (channels->at(ohmic_index) / 4 != segment_index) continue;
        const double junction_energy = energies->at(junction_index);
        const double ohmic_energy = energies->at(ohmic_index);
        correlations[segment_index]->Fill(ohmic_energy, junction_energy);
        differences[segment_index]->Fill(junction_energy - ohmic_energy);
    }
    TFile output("rootfile/event0307_j1_o1_by_segment.root", "RECREATE");
    std::ofstream report("rootfile/event0307_j1_o1_by_segment.txt");
    report << "Source: " << input_path << "\nStored energy_hard; exactly J1 O1 globally; corresponding quadrant; before energy/time gates\n"
           << "Fit model: single Gaussian; fit range MeV: " << fit_min_mev << ' ' << fit_max_mev << '\n'
           << "seg entries mean_keV mean_error_keV sigma_keV sigma_error_keV chi2 ndf fit_status\n";
    for (int index = 0; index < 4; ++index) {
        auto& correlation = *correlations[index];
        auto& difference = *differences[index];
        TF1 gaussian(Form("f_gaussian_seg%d", index + 1), "gaus", fit_min_mev, fit_max_mev);
        gaussian.SetParameters(difference.GetMaximum(), 0.03, 0.13);
        auto fit = difference.Fit(&gaussian, "SNR", "", fit_min_mev, fit_max_mev);
        report << index + 1 << ' ' << difference.GetEntries() << ' '
               << 1000 * gaussian.GetParameter(1) << ' ' << 1000 * gaussian.GetParError(1) << ' '
               << 1000 * gaussian.GetParameter(2) << ' ' << 1000 * gaussian.GetParError(2) << ' '
               << gaussian.GetChisquare() << ' ' << gaussian.GetNDF() << ' ' << int(fit) << '\n';
        TCanvas canvas(Form("c_j1_o1_seg%d", index + 1), "Junction-Ohmic correlation and Gaussian fit", 1400, 650);
        canvas.Divide(2, 1);
        auto* left = canvas.cd(1);
        left->SetLeftMargin(0.13);
        left->SetRightMargin(0.15);
        left->SetLogz();
        correlation.SetStats(false);
        correlation.Draw("COLZ");
        TLine diagonal(0, 0, 25, 25);
        diagonal.SetLineColor(kRed);
        diagonal.SetLineStyle(2);
        diagonal.Draw();
        canvas.cd(2)->SetLeftMargin(0.13);
        difference.SetStats(false);
        difference.GetXaxis()->SetRangeUser(-0.6, 0.6);
        difference.SetLineColor(kBlue + 1);
        difference.Draw("HIST");
        gaussian.SetLineColor(kRed);
        gaussian.SetLineWidth(2);
        gaussian.Draw("SAME");
        TPaveText label(0.57, 0.68, 0.91, 0.89, "NDC");
        label.SetFillColor(kWhite);
        label.SetTextAlign(12);
        label.AddText(Form("Gaussian: [%.2f, %.2f] MeV", fit_min_mev, fit_max_mev));
        label.AddText(Form("Mean = %.2f keV", 1000 * gaussian.GetParameter(1)));
        label.AddText(Form("#sigma = %.2f keV", 1000 * gaussian.GetParameter(2)));
        label.AddText(Form("#chi^{2}/ndf = %.0f / %d", gaussian.GetChisquare(), gaussian.GetNDF()));
        label.Draw();
        canvas.SaveAs(Form("%s%d.png", prefix.Data(), index + 1));
        output.cd();
        correlation.Write();
        difference.Write();
        gaussian.Write();
        canvas.Write();
    }
    report.close();
    std::cout << "Saved four segment images and rootfile/event0307_j1_o1_by_segment.{root,txt}" << std::endl;
}
