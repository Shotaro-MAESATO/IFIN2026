// .x macro/excitation_amax_cut.C("rootfile/event0184.root","cutg/amax_cuts_run0184.root")
// Optional third argument: new output ROOT file. Otherwise only draw the spectrum.
#include "../carbon12_analysis.hpp"

#include <TCanvas.h>
#include <TCutG.h>
#include <TFile.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include <iostream>

void excitation_amax_cut(const char* event_file, const char* cut_file, const char* output_file = "")
{
    TDirectory::TContext restore;
    TFile input(event_file);
    const bool input_right_handed = ana::silicon_coordinates::file_is_right_handed(input);
    TFile polygons(cut_file);
    auto* tree = input.Get<TTree>("tree");
    if (!tree || polygons.IsZombie()) {
        std::cerr << "Cannot open the event tree or cut file.\n";
        return;
    }
    TCutG* cuts[4][16]{};
    int loaded = 0;
    for (int seg = 1; seg <= 4; ++seg) {
        for (int ch = 0; ch < 16; ++ch) {
            cuts[seg-1][ch] = polygons.Get<TCutG>(Form("cut_seg%d_ch%d", seg, ch));
            if (cuts[seg-1][ch]) ++loaded;
        }
    }
    if (!loaded) {
        std::cerr << "No Junction channel cuts found in " << cut_file << '\n';
        return;
    }

    TTreeReader reader(tree);
    using Ints = TTreeReaderValue<std::vector<int>>;
    using Values = TTreeReaderValue<std::vector<double>>;
    Ints junction(reader, "junction_index_si"), neighbor(reader, "junction_neighbor_index_si");
    Ints segments(reader, "seg_si"), channels(reader, "ch_si");
    Values energy(reader, "energy_hard"), amax(reader, "amax");
    Values radius(reader, "reco_radius_mm_si"), phi(reader, "reco_phi_rad_si");

    using namespace ana::carbon12;
    TH1D spectrum("h_12C_Ex_amax_cut", "^{12}C excitation with Junction Amax cut;E_{x} [MeV];Reconstructed particles",
                  excitation_bins, excitation_min_mev, excitation_max_mev);
    spectrum.SetDirectory(nullptr);
    Long64_t particles = 0, missing_cut = 0;
    while (reader.Next()) {
        for (size_t p = 0; p < junction->size(); ++p) {
            ++particles;
            int leading = junction->at(p);
            double kinetic = energy->at(leading);
            const int second = neighbor->at(p);
            if (second >= 0) {
                kinetic += energy->at(second);
                if (energy->at(second) > energy->at(leading)) leading = second;
            }
            const int seg = segments->at(leading), ch = channels->at(leading);
            if (seg < 1 || seg > 4 || ch < 0 || ch >= 16 || !cuts[seg-1][ch]) {
                ++missing_cut;
                continue;
            }
            // The polygon was drawn using single-strip energy, including for shared hits.
            if (!std::isfinite(amax->at(leading)) || !std::isfinite(energy->at(leading)) ||
                !cuts[seg-1][ch]->IsInside(energy->at(leading), amax->at(leading))) continue;
            const double transverse = ana::Carbon12Analysis::reaction_radius_mm(radius->at(p), ana::silicon_coordinates::stored_phi_rad(phi->at(p), input_right_handed));
            const double ex = ana::Carbon12Analysis::excitation_energy(transverse, kinetic);
            if (std::isfinite(ex)) spectrum.Fill(ex);
        }
    }
    if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd) {
        std::cerr << "Could not read the required reconstructed-event branches.\n";
        return;
    }
    auto* canvas = new TCanvas("", "Carbon-12 excitation", 1000, 650);
    canvas->cd();
    spectrum.DrawCopy("HIST");
    canvas->Update();
    std::cout << loaded << " channel cuts; " << particles << " reconstructed particles; "
              << missing_cut << " without a channel cut; " << spectrum.GetEntries() << " accepted\n";
    if (*output_file) {
        TFile output(output_file, "CREATE");
        if (output.IsZombie() || spectrum.Write() <= 0)
            std::cerr << "Cannot create spectrum file: " << output_file << '\n';
    }
}
