// .x macro/carbon12_strip_angular_distribution.C+("rootfile/event0178.root")
// One point per Junction segment/channel. Uses the same dead mask as the angular macro.
// A shared particle contributes 0.5 to each strip. Errors are sqrt(sum(weight^2)).
// X is the mean reconstructed angle. Angular RMS is retained in the table and saved data graphs.
// Display graphs hide horizontal errors; vertical statistical errors remain.
// Third argument: false excludes only particles flagged by recovered_si.
#include "carbon12_angles.hpp"
#include <TError.h>
#include <TLegend.h>
#include <limits>

namespace strip_angles
{
struct Bin {
    double count = 0;
    double variance = 0;
    double theta_sum[2]{}, theta2_sum[2]{};
    double omega[2]{}, geometric_sum[2]{}, geometric2_sum[2]{};
};
} // namespace strip_angles

void carbon12_strip_angular_distribution(const char* input_file = "rootfile/event0178.root",
                                         const char* output_prefix = "", bool include_recovered = true) try
{
    namespace fs = std::filesystem;
    using namespace carbon12_angles;
    load_angular_mask();
    const fs::path source(input_file);
    const std::string prefix =
        *output_prefix ? output_prefix
                       : (source.parent_path() / (source.stem().string() + "_strip_angular_distribution" +
                                                  selection_suffix(include_recovered)))
                             .string();
    if (fs::exists(prefix + ".root") && fs::equivalent(source, prefix + ".root"))
        throw std::runtime_error("Output ROOT file must differ from the input");

    TFile input(input_file, "READ");
    if (input.IsZombie())
        throw std::runtime_error("Cannot open event file");
    const std::string uuid = input.GetUUID().AsString();
    const auto geometry = read_geometry(input);
    const auto range = geometry.range_deg();
    const double low = range.first, high = range.second;
    strip_angles::Bin bins[state_count][4][16]{};
    const double pi = std::acos(-1.0);

    // Precompute the smooth Lab-to-CM solid-angle Jacobian across the entire detector.
    constexpr int grid = 2000;
    double jacobian[state_count][grid + 1]{}, cm_lookup[state_count][grid + 1]{};
    for (int state = 0; state < state_count; ++state) {
        const double excitation = excitation_mev(state);
        for (int i = 0; i <= grid; ++i) {
            const double theta = low + (high - low) * i / grid;
            const double h = 0.0001;
            const double cm_low = carbon12_angles::cm_angle(theta - h, excitation) * pi / 180;
            const double cm_high = carbon12_angles::cm_angle(theta + h, excitation) * pi / 180;
            jacobian[state][i] = (std::cos(cm_low) - std::cos(cm_high)) /
                                 (std::cos((theta - h) * pi / 180) - std::cos((theta + h) * pi / 180));
            cm_lookup[state][i] = carbon12_angles::cm_angle(theta, excitation);
        }
    }
    auto interpolate = [&](const double* values, double theta) {
        const double position = (theta - low) / (high - low) * grid;
        const int i = std::clamp(static_cast<int>(position), 0, grid - 1);
        return values[i] + (values[i + 1] - values[i]) * (position - i);
    };

    // Integrate each live pixel's geometric solid angle over detector-plane cells.
    constexpr double cell_mm = 0.08;
    const double inner = ana::detail::inner_radius, outer = ana::detail::outer_radius;
    const double z = geometry.z, pitch = (outer - inner) / 16;
    const int cells = std::lround(2 * outer / cell_mm);
    for (int ix = 0; ix < cells; ++ix) {
        const double x = -outer + (ix + .5) * cell_mm;
        for (int iy = 0; iy < cells; ++iy) {
            const double y = -outer + (iy + .5) * cell_mm;
            const double radius = std::hypot(x, y);
            if (radius < inner || radius >= outer)
                continue;
            const int channel = static_cast<int>((radius - inner) / pitch);
            double phi = std::atan2(y, x) - pi / 2;
            if (phi < 0)
                phi += 2 * pi;
            const int ohmic = std::min(15, static_cast<int>(phi * 16 / (2 * pi)));
            const int segment = ohmic / 4 + 1;
            if (carbon12_angles::is_dead(segment, channel) || carbon12_angles::is_dead(5, ohmic))
                continue;
            // Detector-plane x points right in upstream view, opposite to geometry.x.
            const double rho = std::hypot(-x + geometry.x, y + geometry.y);
            const double theta = std::atan2(rho, z) * 180 / pi;
            const double omega = z * cell_mm * cell_mm / std::pow(rho * rho + z * z, 1.5);
            for (int state = 0; state < state_count; ++state) {
                auto& bin = bins[state][segment - 1][channel];
                const double angle[2] = {theta, interpolate(cm_lookup[state], theta)};
                const double area[2] = {omega, omega * interpolate(jacobian[state], theta)};
                for (int frame = 0; frame < 2; ++frame) {
                    bin.omega[frame] += area[frame];
                    bin.geometric_sum[frame] += angle[frame] * area[frame];
                    bin.geometric2_sum[frame] += angle[frame] * angle[frame] * area[frame];
                }
            }
        }
    }

    Long64_t total[state_count]{};
    for_each_particle(input, include_recovered, [&](int state, const Particle& particle) {
        if (particle.dead)
            return;
        ++total[state];
        const double angles[] = {particle.theta_deg, cm_angle(particle.theta_deg, excitation_mev(state))};
        const bool shared = particle.neighbor_channel >= 0;
        const double weight = shared ? 0.5 : 1.0;
        auto fill_strip = [&](int segment, int channel) {
            auto& bin = bins[state][segment - 1][channel];
            bin.count += weight;
            bin.variance += weight * weight;
            for (int frame = 0; frame < 2; ++frame) {
                bin.theta_sum[frame] += weight * angles[frame];
                bin.theta2_sum[frame] += weight * angles[frame] * angles[frame];
            }
        };
        fill_strip(particle.segment, particle.channel);
        if (shared)
            fill_strip(particle.neighbor_segment, particle.neighbor_channel);
    });
    input.Close();
    if (!fs::path(prefix).parent_path().empty())
        fs::create_directories(fs::path(prefix).parent_path());
    std::ofstream table(prefix + ".txt");
    if (!table)
        throw std::runtime_error("Cannot create strip count table");
    table << "# Include recovered: " << include_recovered << "\n"
          << "# Right-handed XYZ [mm]: " << geometry.x << " " << geometry.y << " " << geometry.z << "\n";
    table << "# Same dead mask as carbon12_angular_distribution.C. X errors are angle RMS.\n"
          << "# Shared hits contribute 0.5 to both strips; their point errors are correlated.\n"
          << "state\tsegment\tchannel\tcount\tcount_error\ttheta_lab\trms_lab\tomega_lab"
          << "\ttheta_cm\trms_cm\tomega_cm\n"
          << std::setprecision(12);
    TGraphErrors* graphs[2][state_count][2][4]{}; // Normalization, state, frame, segment.
    for (int mode = 0; mode < 2; ++mode) {
        for (int state = 0; state < state_count; ++state) {
            for (int frame = 0; frame < 2; ++frame) {
                for (int seg = 0; seg < 4; ++seg) {
                    auto* graph = new TGraphErrors;
                    graphs[mode][state][frame][seg] = graph;
                    graph->SetName(Form("g_%s_%s_seg%d%s", gates[state].branch_label,
                                        frame == 0 ? "lab" : "cm", seg + 1, mode == 0 ? "" : "_per_sr"));
                    graph->SetMarkerColor(colors[state]);
                    graph->SetLineColor(colors[state]);
                    graph->SetMarkerStyle(20 + seg);
                    for (int ch = 0; ch < 16; ++ch) {
                        const auto& bin = bins[state][seg][ch];
                        if (bin.omega[frame] <= 0)
                            continue; // Dead or outside the selected angles.
                        const double x = bin.count > 0 ? bin.theta_sum[frame] / bin.count
                                                       : bin.geometric_sum[frame] / bin.omega[frame];
                        const double second = bin.count > 0 ? bin.theta2_sum[frame] / bin.count
                                                            : bin.geometric2_sum[frame] / bin.omega[frame];
                        const double rms = std::sqrt(std::max(0., second - x * x));
                        const double scale = mode == 0 ? 1 : 1 / bin.omega[frame];
                        const int point = graph->GetN();
                        graph->SetPoint(point, x, bin.count * scale);
                        graph->SetPointError(point, rms, std::sqrt(bin.variance) * scale);
                        if (mode == 0 && frame == 0) {
                            const double cm = bin.count > 0 ? bin.theta_sum[1] / bin.count
                                                            : bin.geometric_sum[1] / bin.omega[1];
                            const double cm2 = bin.count > 0 ? bin.theta2_sum[1] / bin.count
                                                             : bin.geometric2_sum[1] / bin.omega[1];
                            table << gates[state].branch_label << '\t' << seg + 1 << '\t' << ch << '\t'
                                  << bin.count << '\t' << std::sqrt(bin.variance) << '\t' << x << '\t' << rms
                                  << '\t' << bin.omega[0] << '\t' << cm << '\t'
                                  << std::sqrt(std::max(0., cm2 - cm * cm)) << '\t' << bin.omega[1] << '\n';
                        }
                    }
                }
            }
        }
    }
    TCanvas* canvases[2]{};
    for (int mode = 0; mode < 2; ++mode) {
        auto* canvas = new TCanvas(Form("c_strip_angles_%s_%d", fs::path(prefix).stem().c_str(), mode),
                                   "Per-strip angular distributions, log Y", 1400, 600);
        canvases[mode] = canvas;
        canvas->Divide(2, 1);
        for (int frame = 0; frame < 2; ++frame) {
            auto* pad = canvas->cd(frame + 1);
            pad->SetLogy();
            pad->SetLeftMargin(0.13);
            pad->SetRightMargin(0.26);
            TGraphErrors* views[state_count][4]{};
            TGraphErrors* first = nullptr;
            double xmax = 0;
            double ymax = 0;
            double ymin = std::numeric_limits<double>::infinity();
            auto* legend = new TLegend(0.76, 0.20, 0.995, 0.89);
            legend->SetTextSize(0.026);
            for (int state = 0; state < state_count; ++state) {
                for (int seg = 0; seg < 4; ++seg) {
                    const auto* graph = graphs[mode][state][frame][seg];
                    auto* view = new TGraphErrors;
                    views[state][seg] = view;
                    view->SetName((std::string(graph->GetName()) + "_log_view").c_str());
                    view->SetMarkerColor(colors[state]);
                    view->SetLineColor(colors[state]);
                    view->SetMarkerStyle(20 + seg);
                    // Preserve zero counts in saved graphs/tables, but omit them on log Y.
                    for (int point = 0; point < graph->GetN(); ++point) {
                        const double y = graph->GetPointY(point);
                        if (y <= 0)
                            continue;
                        const int next = view->GetN();
                        view->SetPoint(next, graph->GetPointX(point), y);
                        view->SetPointError(next, 0.0, graph->GetErrorY(point));
                        xmax = std::max(xmax, graph->GetPointX(point) + graph->GetErrorX(point));
                        ymax = std::max(ymax, y + graph->GetErrorY(point));
                        ymin = std::min(ymin, y);
                    }
                    if (view->GetN() == 0)
                        continue;
                    if (!first)
                        first = view;
                    legend->AddEntry(view, Form("%s Seg%d", state_label(state).c_str(), seg + 1), "p");
                }
            }
            if (!first)
                continue;
            first->SetTitle(Form("^{12}C angular distributions;#theta_{%s} [deg];%s",
                                 frame == 0 ? "lab" : "cm",
                                 mode == 0 ? "Weighted particles per strip" : "Particles / sr"));
            first->SetMinimum(0.5 * ymin);
            first->SetMaximum(2.0 * ymax);
            first->Draw("AP");
            first->GetXaxis()->SetLimits(frame == 0 ? low - 1 : carbon12_angles::cm_angle(low, 0) - 1,
                                         xmax + 1);
            for (const auto& state : views) {
                for (auto* view : state) {
                    if (view != first && view->GetN() > 0)
                        view->Draw("P SAME");
                }
            }
            legend->Draw();
        }
        canvas->Update();
        canvas->SaveAs((prefix + (mode == 0 ? ".png" : "_per_sr.png")).c_str());
    }
    table.close();
    TFile output((prefix + ".root").c_str(), "RECREATE");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create strip distribution file");
    write_selection(geometry, uuid, include_recovered);
    TNamed("dead_channels", dead_mask().c_str()).Write();
    TNamed("source_file", input_file).Write();
    for (const auto& mode : graphs)
        for (const auto& state : mode)
            for (const auto& frame : state)
                for (auto* graph : frame)
                    graph->Write();
    for (auto* canvas : canvases)
        canvas->Write();
    TNamed("interpretation", "Per-strip, dead-masked geometry; shared particles split 0.5/0.5; errors "
                             "sqrt(sumw2); x errors angular RMS; no efficiency correction")
        .Write();
    output.Close();
    for (int state = 0; state < state_count; ++state)
        std::cout << state_label(state) << ": " << total[state] << " selected particles\n";
    std::cout << "Saved " << prefix << ".root/.txt/.png and _per_sr.png\n";
}
catch (const std::exception& error)
{
    ::Error("carbon12_strip_angular_distribution", "%s", error.what());
}
