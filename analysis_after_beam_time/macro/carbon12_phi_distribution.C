// .x macro/carbon12_phi_distribution.C+("rootfile/event0178_review.root")
// The two count histograms use all particles passing the stored elastic gate.
// Only the separate yield per sr uses the dead-channel mask.
#include "carbon12_angles.hpp"

#include <TError.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TPad.h>

namespace carbon12_phi {

constexpr int channels = 16;
constexpr int phi_bins = 8; // 45 degrees per bin, two nominal Ohmic sectors.
constexpr double full_turn = 360.0;
constexpr double cell_mm = 0.08;

using Values = std::array<double, channels>;

// Integrate the live detector area in the upstream view, where x points right.
Values live_solid_angles(const carbon12_angles::Geometry& geometry)
{
    const double inner = ana::detail::inner_radius;
    const double outer = ana::detail::outer_radius;
    const double pitch = (outer - inner) / ana::carbon12::junction_ring_count;
    const int cells = std::lround(2 * outer / cell_mm);
    const double pi = std::acos(-1.0);
    Values omega{};
    for (int ix = 0; ix < cells; ++ix) {
        const double x = -outer + (ix + 0.5) * cell_mm;
        for (int iy = 0; iy < cells; ++iy) {
            const double y = -outer + (iy + 0.5) * cell_mm;
            const double radius = std::hypot(x, y);
            if (radius < inner || radius >= outer) continue;
            const int strip = static_cast<int>((radius - inner) / pitch);
            double angle = std::atan2(y, x) - pi / 2;
            if (angle < 0) angle += 2 * pi;
            const int ch = std::min(channels - 1, static_cast<int>(angle * channels / (2 * pi)));
            if (carbon12_angles::is_dead(ch / 4 + 1, strip) || carbon12_angles::is_dead(5, ch))
                continue;
            const double rho = std::hypot(geometry.x - x, geometry.y + y);
            omega[ch] += geometry.z * cell_mm * cell_mm / std::pow(rho * rho + geometry.z * geometry.z, 1.5);
        }
    }
    return omega;
}

void draw_counts(TH1D& hist, int color, const char* heading)
{
    gPad->SetMargin(0.165, 0.05, 0.15, 0.14);
    gPad->SetTicks(1, 1);
    hist.SetStats(false);
    hist.SetMinimum(0);
    hist.SetMaximum(std::max(1.0, 1.15 * hist.GetMaximum()));
    hist.SetFillColorAlpha(color, 0.35);
    hist.SetLineColor(color);
    hist.SetLineWidth(2);
    hist.GetXaxis()->SetNdivisions(hist.GetNbinsX(), false);
    hist.GetYaxis()->SetMaxDigits(6);
    hist.GetYaxis()->SetTitleOffset(2.15);
    hist.GetXaxis()->SetTitleOffset(1.22);
    hist.Draw("HIST");
    TLatex title;
    title.SetNDC();
    title.SetTextSize(0.044);
    title.DrawLatex(0.165, 0.91, heading);
}

} // namespace carbon12_phi

void carbon12_phi_distribution(const char* input_file = "rootfile/event0178.root") try
{
    using namespace carbon12_phi;
    carbon12_angles::load_angular_mask();
    TFile input(input_file, "READ");
    auto* tree = input.Get<TTree>("tree");
    if (input.IsZombie() || !tree) throw std::runtime_error("Missing input tree");
    const auto geometry = carbon12_angles::read_geometry(input);
    const bool right_handed = ana::silicon_coordinates::file_is_right_handed(input);
    const double rad_to_deg = 180.0 / std::acos(-1.0);

    // Keep a finer histogram to expose missing sectors without interpolating any counts.
    auto* phi_hist = new TH1D("h_gs_phi", Form(";Target-centered #phi [deg];Counts / %g deg", full_turn / phi_bins),
                              phi_bins, 0, full_turn);
    auto* fine_hist = new TH1D("h_gs_phi_22p5", "^{12}C g.s.;Target-centered #phi [deg];Counts / 22.5 deg",
                               channels, 0, full_turn);
    auto* ohmic_hist = new TH1D("h_gs_ohmic", ";Ohmic channel;Counts", channels, -0.5, channels - 0.5);
    for (auto* hist : {phi_hist, fine_hist, ohmic_hist}) hist->SetDirectory(nullptr);

    TTreeReader reader(tree);
    using Indices = TTreeReaderValue<std::vector<int>>;
    using Angles = TTreeReaderValue<std::vector<double>>;
    TTreeReaderValue<std::vector<bool>> gs(reader, "kinema_gate_gs_si");
    Indices ohmic(reader, "ohmic_index_si");
    Indices channel(reader, "ch_si");
    Indices segment(reader, "seg_si");
    Indices junction(reader, "junction_index_si");
    Indices neighbor(reader, "junction_neighbor_index_si");
    std::unique_ptr<Indices> ohmic_neighbor;
    if (tree->GetBranch("ohmic_neighbor_index_si"))
        ohmic_neighbor = std::make_unique<Indices>(reader, "ohmic_neighbor_index_si");

    std::unique_ptr<Angles> stored_phi, radius, detector_phi;
    if (tree->GetBranch("phi_deg_si")) {
        stored_phi = std::make_unique<Angles>(reader, "phi_deg_si");
    } else {
        radius = std::make_unique<Angles>(reader, "reco_radius_mm_si");
        detector_phi = std::make_unique<Angles>(reader, "reco_phi_rad_si");
    }
    auto target_phi = [&](size_t i) {
        if (stored_phi) {
            const double angle = (**stored_phi).at(i) / rad_to_deg;
            return ana::silicon_coordinates::stored_phi_rad(angle, right_handed);
        }
        const double angle = ana::silicon_coordinates::stored_phi_rad((**detector_phi).at(i), right_handed);
        const double x = geometry.x + (**radius).at(i) * std::cos(angle);
        const double y = geometry.y + (**radius).at(i) * std::sin(angle);
        return std::atan2(y, x);
    };

    Values live{}, cos_sum{}, sin_sum{};
    Long64_t entries = 0;
    while (reader.Next()) {
        ++entries;
        for (size_t i = 0; i < gs->size(); ++i) {
            if (!gs->at(i)) continue;
            // Each particle contributes once, using its primary Ohmic hit.
            const int o = ohmic->at(i);
            const int ch = channel->at(o);
            if (segment->at(o) != 5 || ch < 0 || ch >= channels)
                throw std::runtime_error("Invalid Ohmic hit at entry " + std::to_string(entries - 1));
            const double phi = target_phi(i);
            if (!std::isfinite(phi)) throw std::runtime_error("Nonfinite g.s. azimuth");
            const double degrees = std::fmod(phi * rad_to_deg + full_turn, full_turn);
            phi_hist->Fill(degrees);
            fine_hist->Fill(degrees);
            ohmic_hist->Fill(ch);

            auto dead = [&](int hit) {
                return hit >= 0 && carbon12_angles::is_dead(segment->at(hit), channel->at(hit));
            };
            if (dead(junction->at(i)) || dead(neighbor->at(i)) || dead(o)
                || (ohmic_neighbor && dead((**ohmic_neighbor).at(i)))) continue;
            ++live[ch];
            cos_sum[ch] += std::cos(phi);
            sin_sum[ch] += std::sin(phi);
        }
    }
    if (entries != tree->GetEntries()) throw std::runtime_error("Failed to read all events");

    const std::filesystem::path source(input_file);
    const auto prefix = (source.parent_path() / (source.stem().string() + "_gs_phi")).string();
    for (int ch = 0; ch < channels; ++ch)
        ohmic_hist->GetXaxis()->SetBinLabel(ch + 1, std::to_string(ch).c_str());
    ohmic_hist->GetXaxis()->SetLabelSize(0.053);
    ohmic_hist->GetXaxis()->LabelsOption("h");

    auto* counts = new TCanvas("c_gs_counts", "Elastic scattering: raw counts", 1440, 580);
    counts->Divide(2, 1);
    counts->cd(1);
    draw_counts(*phi_hist, kAzure + 2, "^{12}C g.s.   |   Azimuth");
    TLatex value;
    value.SetTextAlign(21);
    value.SetTextSize(0.032);
    value.SetTextColor(kAzure + 3);
    for (int bin = 1; bin <= phi_hist->GetNbinsX(); ++bin) {
        const double count = phi_hist->GetBinContent(bin);
        value.DrawLatex(phi_hist->GetBinCenter(bin), count + 0.018 * phi_hist->GetMaximum(), Form("%.0f", count));
    }
    counts->cd(2);
    draw_counts(*ohmic_hist, kTeal + 3, "^{12}C g.s.   |   Ohmic strips");
    for (int ch = 0; ch < channels; ++ch) {
        const auto count = ohmic_hist->GetBinContent(ch + 1);
        std::cout << "Ohmic " << ch << ": " << count << '\n';
        if (count == 0) {
            TLatex zero;
            zero.SetTextAlign(21);
            zero.SetTextColor(kRed + 1);
            zero.SetTextSize(0.035);
            zero.DrawLatex(ch, 0.02 * ohmic_hist->GetMaximum(), "0");
        }
    }
    counts->SaveAs((prefix + "_counts.png").c_str());

    const auto omega = live_solid_angles(geometry);
    auto* corrected = new TGraphErrors;
    corrected->SetName("g_gs_phi_per_sr");
    corrected->SetTitle("^{12}C g.s., live solid angle corrected;Target-centered #phi [deg];Particles / sr");
    corrected->SetMarkerStyle(20);
    for (int ch = 0; ch < channels; ++ch) {
        if (omega[ch] <= 0 || live[ch] == 0) continue;
        double phi = std::atan2(sin_sum[ch], cos_sum[ch]) * rad_to_deg;
        if (phi < 0) phi += full_turn;
        const int point = corrected->GetN();
        corrected->SetPoint(point, phi, live[ch] / omega[ch]);
        corrected->SetPointError(point, 0, std::sqrt(live[ch]) / omega[ch]);
    }
    auto* canvas = new TCanvas("c_gs_phi", "Ground-state azimuth", 1200, 550);
    canvas->Divide(2, 1);
    canvas->cd(1);
    draw_counts(*phi_hist, kAzure + 2, "^{12}C g.s.   |   Azimuth");
    canvas->cd(2);
    if (corrected->GetN()) {
        corrected->Draw("AP");
        corrected->GetXaxis()->SetLimits(0, full_turn);
        corrected->SetMinimum(0);
    }
    canvas->SaveAs((prefix + "_per_sr.png").c_str());
    TFile output((prefix + "_per_sr.root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot create phi distribution file");
    for (auto* hist : {phi_hist, fine_hist, ohmic_hist}) hist->Write();
    counts->Write();
    canvas->Write();
    corrected->Write();
    carbon12_angles::write_selection(geometry, input.GetUUID().AsString(), true);
    TNamed("selection", "kinema_gate_gs_si, all angles, one primary Ohmic hit per particle; raw counts unmasked").Write();
    TNamed("per_sr_dead_mask", carbon12_angles::dead_mask().c_str()).Write();
    std::cout << "Selected g.s. particles: " << phi_hist->GetEntries() << '\n';
    counts->cd();
}
catch (const std::exception& error)
{
    ::Error("carbon12_phi_distribution", "%s", error.what());
}
