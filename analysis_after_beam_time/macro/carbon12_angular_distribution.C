// From the analysis directory:
// .x macro/carbon12_angular_distribution.C+("rootfile/event0184.root")
// Optional output prefix. Pass false as the third argument to exclude recovered particles.
// Saves counts at prefix / prefix_2deg, plus solid-angle-normalized results at *_per_sr.
// Counts one reconstructed particle per accepted gate, without extra waveform/gamma cuts.
// CM graphs keep the Lab-bin counts and transform the bin edges for each final state.
// Kinematics: https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf

#include "carbon12_angles.hpp"
#include <TError.h>

namespace carbon12_angles
{

// Ideal annular detector only: no dead channels, gaps, or efficiency correction.
double azimuth_fraction(double theta_lab, const Geometry& geometry)
{
    const double rho = geometry.z * std::tan(theta_lab);
    const double offset = std::hypot(geometry.x, geometry.y);
    auto inside = [&](double radius) {
        if (offset == 0)
            return rho <= radius ? 1.0 : 0.0;
        if (rho == 0)
            return offset <= radius ? 1.0 : 0.0;
        const double edge = (rho * rho + offset * offset - radius * radius) / (2 * rho * offset);
        if (edge <= -1)
            return 1.0;
        if (edge >= 1)
            return 0.0;
        return std::acos(edge) / std::acos(-1.0);
    };
    return inside(ana::detail::outer_radius) - inside(ana::detail::inner_radius);
}

// Sample rays on a Lab cone and reject pixels needing a dead Junction or Ohmic strip.
double live_azimuth_fraction(double theta_lab, const Geometry& geometry)
{
    constexpr int samples = 4096;
    const double pi = std::acos(-1.0);
    static const auto directions = [=] {
        std::array<std::pair<double, double>, samples> values{};
        for (int i = 0; i < samples; ++i) {
            const double phi = 2 * pi * (i + 0.5) / samples;
            values[i] = {std::cos(phi), std::sin(phi)};
        }
        return values;
    }();
    const double rho = geometry.z * std::tan(theta_lab);
    const double pitch = (ana::detail::outer_radius - ana::detail::inner_radius) / 16;
    int accepted = 0;
    for (const auto& direction : directions) {
        const double x = rho * direction.first - geometry.x;
        const double y = rho * direction.second - geometry.y;
        const double radius = std::hypot(x, y);
        if (radius < ana::detail::inner_radius || radius >= ana::detail::outer_radius)
            continue;
        const int junction = static_cast<int>((radius - ana::detail::inner_radius) / pitch);
        double phi = std::atan2(y, -x) - pi / 2; // Channel lookup uses the upstream display.
        if (phi < 0)
            phi += 2 * pi;
        const int ohmic = std::min(15, static_cast<int>(phi * 16 / (2 * pi)));
        const int segment = ohmic / 4 + 1;
        if (!is_dead(segment, junction) && !is_dead(5, ohmic))
            ++accepted;
    }
    return static_cast<double>(accepted) / samples;
}

// Integrate accepted azimuth over each angular interval in Lab and CM.
std::array<double, 2> solid_angles(double low_deg, double high_deg, double excitation, bool exclude_dead,
                                   const Geometry& geometry)
{
    const int steps = exclude_dead ? 200 : 4000;
    const double pi = std::acos(-1.0);
    const double step_deg = (high_deg - low_deg) / steps;
    double previous_lab_cos = std::cos(low_deg * pi / 180);
    double previous_cm_cos = std::cos(cm_angle(low_deg, excitation) * pi / 180);
    std::array<double, 2> omega{};
    for (int step = 0; step < steps; ++step) {
        const double upper = low_deg + (step + 1) * step_deg;
        const double theta = (upper - 0.5 * step_deg) * pi / 180;
        const double fraction =
            exclude_dead ? live_azimuth_fraction(theta, geometry) : azimuth_fraction(theta, geometry);
        const double lab_cos = std::cos(upper * pi / 180);
        const double cm_cos = std::cos(cm_angle(upper, excitation) * pi / 180);
        omega[0] += 2 * pi * fraction * (previous_lab_cos - lab_cos);
        omega[1] += 2 * pi * fraction * (previous_cm_cos - cm_cos);
        previous_lab_cos = lab_cos;
        previous_cm_cos = cm_cos;
    }
    return omega;
}

// Align interior bins to whole multiples of the width and clip only the edge bins.
struct AngularBins {
    double width;
    std::vector<double> edges;
    std::array<std::vector<Long64_t>, state_count> all, live;

    AngularBins(double width_deg, const Geometry& geometry) : width(width_deg)
    {
        if (!std::isfinite(width) || width <= 0)
            throw std::invalid_argument("Invalid bin width");
        const auto [low, high] = geometry.range_deg();
        edges.push_back(low);
        for (double edge = (std::floor(low / width) + 1) * width; edge < high; edge += width)
            edges.push_back(edge);
        edges.push_back(high);
        for (int state = 0; state < state_count; ++state) {
            all[state].resize(edges.size() - 1);
            live[state].resize(edges.size() - 1);
        }
    }

    void fill(int state, const Particle& particle)
    {
        const double angle = particle.theta_deg;
        if (angle < edges.front() || angle > edges.back())
            throw std::runtime_error("Particle angle outside the stored detector geometry. Check XYZ.");
        auto bin = std::upper_bound(edges.begin(), edges.end(), angle) - edges.begin() - 1;
        if (angle == edges.back())
            --bin;
        ++all[state][bin];
        if (!particle.dead)
            ++live[state][bin];
    }
};

void save_distribution(const AngularBins& bins, const Geometry& geometry, const std::filesystem::path& source,
                       const std::string& uuid, const std::string& prefix, bool per_sr, bool exclude_dead,
                       bool include_recovered)
{
    namespace fs = std::filesystem;
    if (fs::exists(prefix + ".root") && fs::equivalent(source, prefix + ".root"))
        throw std::runtime_error("Output ROOT file must differ from the input");
    const auto& edges = bins.edges;
    const auto& counts = exclude_dead ? bins.live : bins.all;
    const int bin_count = edges.size() - 1;
    const double bin_width_deg = bins.width;
    const auto parent = fs::path(prefix).parent_path();
    if (!parent.empty())
        fs::create_directories(parent);
    std::ofstream table(prefix + ".txt");
    if (!table)
        throw std::runtime_error("Cannot create count table");
    table << "# Source: " << source << '\n'
          << "# Include recovered: " << include_recovered << '\n'
          << "# Right-handed XYZ [mm]: " << geometry.x << " " << geometry.y << " " << geometry.z << '\n'
          << "# Counts use stored alpha-plus-kinematics gates. Errors are sqrt(N).\n"
          << "# CM bins correspond to the same Lab bins; no cross-section normalization.\n"
          << "# Solid angle: displaced annulus; "
          << (exclude_dead ? "specified dead channels masked" : "all channels live")
          << "; no efficiency correction.\n"
          << "# Dead-channel correction: "
          << (exclude_dead ? dead_mask() + "; reject associated particles and mask solid angle" : "none")
          << '\n'
          << "# Y unit: " << (per_sr ? "particles/sr" : "particles/bin") << '\n'
          << "state\tlab_low_deg\tlab_high_deg\ttheta_lab_deg\thalf_lab_deg"
          << "\ttheta_cm_deg\thalf_cm_deg\tcount\tcount_error"
          << "\tomega_lab_sr\tomega_cm_sr\ty_lab\terror_lab\ty_cm\terror_cm\n"
          << std::setprecision(12);

    auto* canvas = new TCanvas(("c_" + fs::path(prefix).filename().string()).c_str(),
                               Form("12C angular distributions (%g degree bins)", bin_width_deg), 1200,
                               360 * state_count);
    canvas->Divide(2, state_count);
    TGraphErrors* graphs[state_count][2]{};
    for (int state = 0; state < state_count; ++state) {
        const double excitation = excitation_mev(state);
        for (int frame = 0; frame < 2; ++frame) {
            auto* graph = new TGraphErrors;
            graphs[state][frame] = graph;
            const std::string frame_name = frame == 0 ? "lab" : "cm";
            graph->SetName((std::string("g_") + gates[state].branch_label + "_" + frame_name).c_str());
            graph->SetTitle((std::string("^{12}C ") + state_label(state) +
                             (exclude_dead ? ", dead channels masked" : "") + ";#theta_{" + frame_name +
                             "} [deg];" + (per_sr ? "Particles / sr" : "Particles per angular interval"))
                                .c_str());
            graph->SetMarkerStyle(20);
            graph->SetMarkerColor(colors[state]);
            graph->SetLineColor(colors[state]);
            graph->SetMinimum(0);
        }
        double total = 0;
        for (int bin = 0; bin < bin_count; ++bin) {
            const double lab_low = edges[bin];
            const double lab_high = edges[bin + 1];
            const double cm_low = carbon12_angles::cm_angle(lab_low, excitation);
            const double cm_high = carbon12_angles::cm_angle(lab_high, excitation);
            const double lab = 0.5 * (lab_low + lab_high);
            const double cm = 0.5 * (cm_low + cm_high);
            const double count = counts[state][bin];
            const double error = std::sqrt(count);
            const auto omega =
                carbon12_angles::solid_angles(lab_low, lab_high, excitation, exclude_dead, geometry);
            if (omega[0] <= 0 || omega[1] <= 0) {
                if (count > 0)
                    throw std::runtime_error("Nonempty bin with zero acceptance");
                continue;
            }
            const int point = graphs[state][0]->GetN();
            const double scale_lab = per_sr ? 1 / omega[0] : 1;
            const double scale_cm = per_sr ? 1 / omega[1] : 1;
            graphs[state][0]->SetPoint(point, lab, count * scale_lab);
            graphs[state][0]->SetPointError(point, 0.5 * (lab_high - lab_low), error * scale_lab);
            graphs[state][1]->SetPoint(point, cm, count * scale_cm);
            graphs[state][1]->SetPointError(point, 0.5 * (cm_high - cm_low), error * scale_cm);
            table << gates[state].branch_label << '\t' << lab_low << '\t' << lab_high << '\t' << lab << '\t'
                  << 0.5 * (lab_high - lab_low) << '\t' << cm << '\t' << 0.5 * (cm_high - cm_low) << '\t'
                  << count << '\t' << error << '\t' << omega[0] << '\t' << omega[1] << '\t'
                  << count * scale_lab << '\t' << error * scale_lab << '\t' << count * scale_cm << '\t'
                  << error * scale_cm << '\n';
            total += count;
        }
        std::cout << state_label(state) << ": " << total << " particles\n";
        for (int frame = 0; frame < 2; ++frame) {
            canvas->cd(2 * state + frame + 1);
            graphs[state][frame]->Draw("AP");
        }
    }
    table.close();
    if (!table)
        throw std::runtime_error("Cannot finish count table");
    canvas->Update();
    canvas->SaveAs((prefix + ".png").c_str());
    TFile output((prefix + ".root").c_str(), "RECREATE");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create output ROOT file");
    for (const auto& state : graphs)
        for (auto* graph : state)
            graph->Write();
    canvas->Write();
    TNamed("source_file", source.string().c_str()).Write();
    TNamed("cm_mapping", "State-specific two-body CM alpha angle; same counts as corresponding Lab interval")
        .Write();
    write_selection(geometry, uuid, include_recovered);
    TNamed("dead_channels", exclude_dead ? dead_mask().c_str() : "none").Write();
    TNamed("y_unit", per_sr ? "particles/sr" : "particles/bin").Write();
    output.Close();
    std::cout << "Saved " << prefix << ".root, .txt, .png\n";
    // Canvas and graphs stay alive for interactive use after the files close.
}

} // namespace carbon12_angles

// Single custom bin width, compatible with the original helper.
void carbon12_angular_distribution_binned(const char* input_file, const char* output_prefix,
                                          double bin_width_deg, bool per_sr = false,
                                          bool exclude_dead = false, bool include_recovered = true) try
{
    using namespace carbon12_angles;
    load_angular_mask();
    const std::filesystem::path source(input_file);
    const std::string prefix =
        *output_prefix ? output_prefix
                       : (source.parent_path() / (source.stem().string() + "_angular_distribution" +
                                                  selection_suffix(include_recovered)))
                             .string();
    TFile input(input_file, "READ");
    if (input.IsZombie())
        throw std::runtime_error("Cannot open input ROOT file");
    const std::string uuid = input.GetUUID().AsString();
    const auto geometry = read_geometry(input);
    AngularBins bins(bin_width_deg, geometry);
    for_each_particle(input, include_recovered,
                      [&](int state, const Particle& particle) { bins.fill(state, particle); });
    input.Close();
    save_distribution(bins, geometry, source, uuid, prefix, per_sr, exclude_dead, include_recovered);
}
catch (const std::exception& error)
{
    ::Error("carbon12_angular_distribution_binned", "%s", error.what());
}

// Read the event tree only once for both binnings and all normalizations.
void carbon12_angular_distribution(const char* input_file = "rootfile/event0184.root",
                                   const char* output_prefix = "", bool include_recovered = true) try
{
    using namespace carbon12_angles;
    load_angular_mask();
    const std::filesystem::path source(input_file);
    const std::string prefix =
        *output_prefix ? output_prefix
                       : (source.parent_path() / (source.stem().string() + "_angular_distribution" +
                                                  selection_suffix(include_recovered)))
                             .string();
    TFile input(input_file, "READ");
    if (input.IsZombie())
        throw std::runtime_error("Cannot open input ROOT file");
    const std::string uuid = input.GetUUID().AsString();
    const auto geometry = read_geometry(input);
    AngularBins one(1.0, geometry);
    AngularBins two(2.0, geometry);
    for_each_particle(input, include_recovered, [&](int state, const Particle& particle) {
        one.fill(state, particle);
        two.fill(state, particle);
    });
    input.Close();
    for (const auto* bins : {&one, &two}) {
        const auto name = prefix + (bins == &one ? "" : "_2deg");
        save_distribution(*bins, geometry, source, uuid, name, false, false, include_recovered);
        save_distribution(*bins, geometry, source, uuid, name + "_per_sr", true, false, include_recovered);
        save_distribution(*bins, geometry, source, uuid, name + "_dead_corrected_per_sr", true, true,
                          include_recovered);
    }
}
catch (const std::exception& error)
{
    ::Error("carbon12_angular_distribution", "%s", error.what());
}
