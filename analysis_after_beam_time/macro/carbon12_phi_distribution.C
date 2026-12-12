// .x macro/carbon12_phi_distribution.C("rootfile/event0178.root")
#include "carbon12_angular_distribution.C"
#include <TGraphErrors.h>
#include <TNamed.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <vector>

void carbon12_phi_distribution(const char* input_file = "rootfile/event0178.root")
{
    TFile input(input_file);
    auto* tree = input.Get<TTree>("tree");
    if (input.IsZombie() || !tree) throw std::runtime_error("Missing input tree");
    std::vector<double> *radius = nullptr, *detector_phi = nullptr, *stored_phi = nullptr;
    std::vector<bool>* gs = nullptr;
    std::vector<int> *ohmic = nullptr, *channel = nullptr, *segment = nullptr, *junction = nullptr, *neighbor = nullptr;
    std::vector<double>* theta = nullptr;
    tree->SetBranchStatus("*", false);
    auto bind = [&](const char* name, auto* address) {
        if (!tree->GetBranch(name)) throw std::runtime_error(std::string("Missing branch: ") + name);
        tree->SetBranchStatus(name, true);
        tree->SetBranchAddress(name, address);
    };
    bind("kinema_gate_gs_si", &gs);
    bind("ohmic_index_si", &ohmic);
    bind("ch_si", &channel);
    bind("seg_si", &segment);
    bind("junction_index_si", &junction);
    bind("junction_neighbor_index_si", &neighbor);
    bind("theta_deg_si", &theta);
    const bool input_right_handed = ana::silicon_coordinates::file_is_right_handed(input);
    const bool has_phi = tree->GetBranch("phi_deg_si");
    if (has_phi) {
        bind("phi_deg_si", &stored_phi);
    } else {
        bind("reco_radius_mm_si", &radius);
        bind("reco_phi_rad_si", &detector_phi);
    }
    auto* phi_hist = new TH1D("h_gs_phi", "^{12}C g.s.;Target-centered #phi [deg];Particles / 2 deg", 180, 0, 360);
    auto* ohmic_hist = new TH1D("h_gs_ohmic", "^{12}C g.s.;Ohmic channel;Particles", 16, -0.5, 15.5);
    phi_hist->SetDirectory(nullptr);
    ohmic_hist->SetDirectory(nullptr);
    double omega[16]{}, cos_sum[16]{}, sin_sum[16]{};
    const double pi = std::acos(-1.0);
    constexpr double cell_mm = 0.08;
    const double z = ana::carbon12::detector_z_mm;
    const int cells = std::lround(96.0 / cell_mm);
    for (int ix = 0; ix < cells; ++ix) {
        const double x = -48.0 + (ix + 0.5) * cell_mm;
        for (int iy = 0; iy < cells; ++iy) {
            const double y = -48.0 + (iy + 0.5) * cell_mm;
            const double r = std::hypot(x, y);
            if (r < 24.0 || r >= 48.0) continue;
            const int ch = static_cast<int>((r - 24.0) / 1.5);
            double angle = std::atan2(y, x) - pi / 2;
            if (angle < 0) angle += 2 * pi;
            const int o = std::min(15, static_cast<int>(angle * 16 / (2 * pi)));
            if (carbon12_angles::is_dead(o / 4 + 1, ch) || carbon12_angles::is_dead(5, o)) continue;
            const double rho = std::hypot(-x + ana::carbon12::detector_x_mm, y + ana::carbon12::detector_y_mm);
            const double theta_deg = std::atan2(rho, z) * 180 / pi;
            if (theta_deg < 30 || theta_deg > 50) continue;
            omega[o] += z * cell_mm * cell_mm / std::pow(rho * rho + z * z, 1.5);
        }
    }
    const double rad_to_deg = 180.0 / std::acos(-1.0);
    for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
        if (tree->GetEntry(entry) <= 0) throw std::runtime_error("Cannot read event");
        for (std::size_t particle = 0; particle < gs->size(); ++particle) {
            if (!gs->at(particle) || theta->at(particle) < 30 || theta->at(particle) > 50) continue;
            auto dead = [&](int hit) {
                return hit >= 0 && carbon12_angles::is_dead(segment->at(hit), channel->at(hit));
            };
            if (dead(junction->at(particle)) || dead(neighbor->at(particle)) || dead(ohmic->at(particle))) continue;
            double phi = 0;
            if (has_phi) {
                const double angle = stored_phi->at(particle) / rad_to_deg;
                phi = ana::silicon_coordinates::stored_phi_rad(angle, input_right_handed) * rad_to_deg;
            } else {
                const double angle = ana::silicon_coordinates::stored_phi_rad(detector_phi->at(particle), input_right_handed);
                const double x = ana::carbon12::detector_x_mm + radius->at(particle) * std::cos(angle);
                const double y = ana::carbon12::detector_y_mm + radius->at(particle) * std::sin(angle);
                phi = std::atan2(y, x) * rad_to_deg;
                if (phi < 0) phi += 360;
            }
            phi_hist->Fill(phi);
            const int o = channel->at(ohmic->at(particle));
            ohmic_hist->Fill(o);
            cos_sum[o] += std::cos(phi / rad_to_deg);
            sin_sum[o] += std::sin(phi / rad_to_deg);
        }
    }
    const std::filesystem::path source(input_file);
    const auto prefix = (source.parent_path() / (source.stem().string() + "_gs_phi_per_sr")).string();
    auto* corrected = new TGraphErrors;
    corrected->SetName("g_gs_phi_per_sr");
    corrected->SetTitle("^{12}C g.s., live solid angle corrected;Target-centered #phi [deg];Particles / sr");
    corrected->SetMarkerStyle(20);
    for (int o = 0; o < 16; ++o) {
        if (omega[o] <= 0) continue;
        const double count = ohmic_hist->GetBinContent(o + 1);
        double phi = std::atan2(sin_sum[o], cos_sum[o]) * rad_to_deg;
        if (phi < 0) phi += 360;
        const int point = corrected->GetN();
        corrected->SetPoint(point, phi, count / omega[o]);
        corrected->SetPointError(point, 0, std::sqrt(count) / omega[o]);
        std::cout << "Channel " << o << " omega=" << omega[o] << " sr, yield=" << count / omega[o] << " /sr\n";
    }
    auto* canvas = new TCanvas("c_gs_phi", "Ground-state azimuth", 1200, 550);
    canvas->Divide(2, 1);
    canvas->cd(1);
    phi_hist->Draw("HIST");
    canvas->cd(2);
    corrected->Draw("AP");
    corrected->GetXaxis()->SetLimits(0, 360);
    corrected->SetMinimum(0);
    canvas->SaveAs((prefix + ".png").c_str());
    TFile output((prefix + ".root").c_str(), "RECREATE");
    phi_hist->Write();
    ohmic_hist->Write();
    canvas->Write();
    corrected->Write();
    TNamed("selection", "g.s. gate; theta_lab 30-50 deg; dead J1 ch0,5,13; J4 ch15; O ch1,14; no reconstruction efficiency correction").Write();
    std::cout << "Selected g.s. particles: " << phi_hist->GetEntries() << '\n';
    for (int bin = 1; bin <= 16; ++bin)
        std::cout << "Ohmic " << bin - 1 << ": " << ohmic_hist->GetBinContent(bin) << '\n';
}
