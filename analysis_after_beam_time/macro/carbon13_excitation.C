// .x macro/carbon13_excitation.C+("rootfile/event0178_review.root")
// Apply two target-mass hypotheses to the same reconstructed particles.
// The two spectra are not isotope-selected samples.
#include "../carbon12_analysis.hpp"

#include <TCanvas.h>
#include <TError.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include <filesystem>
#include <iostream>

namespace carbon_ex {

using namespace ana::carbon12;

// Relative to the analyzer's 12C nuclear mass. Electronic masses cancel for equal Z.
// https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=C
// https://physics.nist.gov/cuu/Constants/Table/allascii.txt
constexpr double atomic_mass_unit_mev = 931.49410372;
constexpr double carbon13_mass_mev = carbon_mass_mev + (13.00335483507 - 12.0) * atomic_mass_unit_mev;

double momentum(double kinetic_mev)
{
    return std::sqrt(kinetic_mev * (kinetic_mev + 2.0 * alpha_mass_mev));
}

// Lab frame, target initially at rest. c = 1.
// https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf
double excitation(double target_mass, double transfer, double recoil_p2)
{
    const double recoil_energy = target_mass + transfer;
    const double mass_squared = recoil_energy * recoil_energy - recoil_p2;
    if (recoil_energy <= 0 || mass_squared <= 0)
        return std::numeric_limits<double>::quiet_NaN();
    return std::sqrt(mass_squared) - target_mass;
}

} // namespace carbon_ex

void carbon13_excitation(const char* path = "rootfile/event0178_review.root") try
{
    using namespace carbon_ex;
    TFile input(path, "READ");
    auto* tree = input.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Missing event tree");

    TH1D c12("h_12C_Ex", "^{12}C target hypothesis;E_{x} [MeV];Particles / 20 keV",
             excitation_bins, excitation_min_mev, excitation_max_mev);
    TH1D c13("h_13C_Ex", "^{13}C target hypothesis;E_{x} [MeV];Particles / 20 keV",
             excitation_bins, excitation_min_mev, excitation_max_mev);
    c12.SetDirectory(nullptr);
    c13.SetDirectory(nullptr);

    TTreeReader reader(tree);
    using Values = TTreeReaderValue<std::vector<double>>;
    Values kinetic(reader, "reco_energy_mev_si");
    Values theta(reader, "theta_deg_si");
    Values stored(reader, "excitation_mev_si");
    const double p_in = momentum(beam_energy_mev);
    Long64_t entries = 0;
    double max_difference = 0;
    while (reader.Next()) {
        ++entries;
        if (theta->size() != kinetic->size() || stored->size() != kinetic->size())
            throw std::runtime_error("Particle vector lengths differ");
        for (size_t i = 0; i < kinetic->size(); ++i) {
            const double t = kinetic->at(i);
            if (!std::isfinite(t) || t < 0 || !std::isfinite(theta->at(i))) continue;
            const double p_out = momentum(t);
            const double angle = theta->at(i) * std::acos(-1.0) / 180.0;
            const double q2 = p_in * p_in + p_out * p_out - 2 * p_in * p_out * std::cos(angle);
            const double transfer = beam_energy_mev - t;
            const double ex12 = excitation(carbon_mass_mev, transfer, q2);
            const double ex13 = excitation(carbon13_mass_mev, transfer, q2);
            if (std::isfinite(ex12)) c12.Fill(ex12);
            if (std::isfinite(ex13)) c13.Fill(ex13);
            if (std::isfinite(ex12) != std::isfinite(stored->at(i)))
                throw std::runtime_error("Stored and recalculated 12C excitation disagree");
            if (std::isfinite(ex12))
                max_difference = std::max(max_difference, std::abs(ex12 - stored->at(i)));
        }
    }
    if (entries == 0 || entries != tree->GetEntries())
        throw std::runtime_error("Cannot read the full tree");
    if (max_difference > 1.e-6)
        throw std::runtime_error("12C check failed. Verify the beam energy and masses for this run.");

    const std::filesystem::path source(path);
    const auto prefix = (source.parent_path() / (source.stem().string() + "_carbon_ex")).string();
    auto* canvas = new TCanvas(("c_carbon_ex_" + source.stem().string()).c_str(),
                               "Carbon excitation", 1150, 620);
    canvas->SetLeftMargin(0.11);
    canvas->SetRightMargin(0.04);
    canvas->SetBottomMargin(0.13);
    canvas->SetTicks(1, 1);
    c12.SetLineColor(kAzure + 2);
    c13.SetLineColor(kOrange + 7);
    for (auto* hist : {&c12, &c13}) {
        hist->SetStats(false);
        hist->SetLineWidth(2);
    }
    auto* view12 = c12.DrawCopy("HIST");
    view12->SetTitle("Same reconstructed particles, two target hypotheses");
    view12->GetXaxis()->SetRangeUser(-1.5, 12.0);
    view12->SetMaximum(1.13 * std::max(c12.GetMaximum(), c13.GetMaximum()));
    auto* view13 = c13.DrawCopy("HIST SAME");
    auto* legend = new TLegend(0.65, 0.73, 0.93, 0.88);
    legend->SetBorderSize(0);
    legend->AddEntry(view12, "Assume ^{12}C", "l");
    legend->AddEntry(view13, "Assume ^{13}C", "l");
    legend->Draw();
    canvas->SaveAs((prefix + ".png").c_str());

    TFile output((prefix + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot create output file");
    c12.Write();
    c13.Write();
    canvas->Write();
    TNamed("source_file", path).Write();
    TParameter<double>("beam_energy_mev", beam_energy_mev).Write();
    TParameter<double>("carbon12_mass_mev", carbon_mass_mev).Write();
    TParameter<double>("carbon13_mass_mev", carbon13_mass_mev).Write();
    std::cout << entries << " events, 12C: " << Long64_t(c12.GetEntries())
              << ", 13C: " << Long64_t(c13.GetEntries())
              << ", largest 12C difference: " << max_difference << " MeV\n";
}
catch (const std::exception& error)
{
    ::Error("carbon13_excitation", "%s", error.what());
}
