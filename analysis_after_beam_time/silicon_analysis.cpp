// Uncomment to compute adc_fir for silicon waveforms. Disabled hits store NaN.
// #define IFIN_ENABLE_SILICON_FIR

#include "inc/histogram_directory.hpp"
#include "inc/silicon_analysis.hpp"
#include "inc/run_title.hpp"
#include "silicon_reconstruction.hpp"
#include "inc/silicon_hists.hpp"
#include "inc/TWaveformAnalysis.hpp"
#include "inc/event_builder.hpp"
#include "inc/reference_analysis.hpp"
#include "reference_signal.hpp"
#include "carbon12_analysis.hpp"
#ifdef IFIN_ENABLE_SILICON_FIR
#include "inc/filter/LPF_f15_N401.hpp"
#endif

#include <TCanvas.h>
#include <TROOT.h>
#include <TDirectory.h>
#include <TH1I.h>
#include <TH2I.h>
#include <TProfile2D.h>
#include <THttpServer.h>
#include <TTree.h>

#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace ana {
namespace {

constexpr int silicon_segment_count = 5;
constexpr int channels_per_segment = 16;
constexpr int silicon_channel_count = silicon_segment_count * channels_per_segment;

struct HistogramAxis {
    int bins;
    double min;
    double max;
};

// Each axis specifies the number of bins, lower edge and upper edge.
constexpr HistogramAxis adc_hard_axis{595, 50.0, 6000.0};
constexpr HistogramAxis adc_fir_axis{400, 0.0, 8000.0};
constexpr HistogramAxis energy_axis{300, 0.0, 30.0};
constexpr HistogramAxis waveform_energy_axis{30, 0.0, 30.0};
constexpr HistogramAxis timing_cfd_axis{500, 500.0, 1000.0};
constexpr HistogramAxis time_resolution_axis{3000, -750.0, 750.0};
constexpr HistogramAxis correlation_energy_axis{300, 0.0, 30.0};
constexpr HistogramAxis amax_hard_axis{256, 3000.0, 9000.0};
constexpr HistogramAxis amax_axis{200, 0.0, 1.0};

std::unique_ptr<TH2I> make_histogram(const std::string& name, const std::string& title,
                                   HistogramAxis x_axis, HistogramAxis y_axis)
{
    auto histogram = std::make_unique<TH2I>(
        name.c_str(), title.c_str(),
        x_axis.bins, x_axis.min, x_axis.max,
        y_axis.bins, y_axis.min, y_axis.max);
    histogram->SetDirectory(nullptr);
    histogram->SetOption("COLZ");
    return histogram;
}

struct SiliconCorrelations {
    std::unique_ptr<TH2I> amax_hard;
    std::unique_ptr<TH2I> amax;
};

SiliconCorrelations make_correlations(const std::string& name, const std::string& hard_title,
                                      const std::string& soft_title)
{
    return {
        make_histogram(name + "_hard", hard_title + ";energy (MeV);amax_hard",
                       correlation_energy_axis, amax_hard_axis),
        make_histogram(name + "_soft", soft_title + ";energy (MeV);amax",
                       correlation_energy_axis, amax_axis),
    };
}

struct SiliconSegmentHistograms {
    std::unique_ptr<TH2I> adc_hard;
    std::unique_ptr<TH2I> adc_fir;
    std::unique_ptr<TH2I> energy;
    std::unique_ptr<TH2I> waveform_total;
    std::unique_ptr<TH2I> waveform_missing;
    std::unique_ptr<TProfile2D> waveform_efficiency;
    std::unique_ptr<TH2I> timing_cfd;
    std::unique_ptr<TH2I> time_resolution;
    std::unique_ptr<TH2I> ohmic_trigger_timing;
    SiliconCorrelations correlations;
    std::array<SiliconCorrelations, channels_per_segment> channel_correlations;
    std::array<std::unique_ptr<TCanvas>, 2> comparison_canvases;
};

void make_comparison_canvases(int segment, SiliconSegmentHistograms& histograms)
{
    TVirtualPad::TContext pad_context;
    constexpr int channels_per_canvas = channels_per_segment / 2;
    for (int page = 0; page < 2; ++page) {
        const int first = page * channels_per_canvas;
        const auto range = "ch" + std::to_string(first) + "_" + std::to_string(first + channels_per_canvas - 1);
        const auto name = "amax_energy_seg" + std::to_string(segment) + "_" + range;
        const auto title = "Amax vs Energy - Seg" + std::to_string(segment) + " " + range;
        // Create an off-screen canvas even when the analyzer has a display.
        const bool was_batch = gROOT->IsBatch();
        gROOT->SetBatch(true);
        auto canvas = std::make_unique<TCanvas>(name.c_str(), title.c_str(), 1400, 1000);
        gROOT->SetBatch(was_batch);
        canvas->Divide(4, 4);
        for (int index = 0; index < channels_per_canvas; ++index) {
            const auto& pair = histograms.channel_correlations[first + index];
            canvas->cd(2 * index + 1);
            pair.amax_hard->Draw("COLZ");
            canvas->cd(2 * index + 2);
            pair.amax->Draw("COLZ");
        }
        histograms.comparison_canvases[page] = std::move(canvas);
    }
}

struct SiliconCalibration {
    double offset;
    double slope;
};

using SiliconCalibrations = std::map<ana::ModuleChannel, SiliconCalibration>;

SiliconCalibrations load_silicon_calibrations(const std::string& path)
{
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Cannot open silicon calibration table: " + path);
    }

    SiliconCalibrations calibrations;
    std::string line;
    while (std::getline(input, line)) {
        if (line.empty() || line.front() == '#' || line.rfind("module\t", 0) == 0) {
            continue;
        }
        std::istringstream row(line);
        int module, channel, status;
        std::string offset, slope, extra;
        if (!(row >> module >> channel >> status >> offset >> slope) || (row >> extra)) {
            throw std::runtime_error("Invalid silicon calibration row: " + line);
        }
        if (status != 0) {
            continue;
        }
        std::istringstream coefficients(offset + " " + slope);
        SiliconCalibration calibration{};
        if (!(coefficients >> calibration.offset >> calibration.slope) || (coefficients >> extra)
            || !std::isfinite(calibration.offset) || !std::isfinite(calibration.slope)
            || calibration.slope <= 0.0
            || !calibrations.emplace(ana::ModuleChannel{module, channel}, calibration).second) {
            throw std::runtime_error("Invalid or duplicate silicon calibration: " + line);
        }
    }
    if (input.bad() || calibrations.empty()) {
        throw std::runtime_error("No usable silicon calibrations in: " + path);
    }
    return calibrations;
}

struct SiliconHistograms {
    TH1I hitmap;
    TH1I hitmap_seg;
    std::unique_ptr<TH2Poly> ohmic = ana::make_ohmic_hist();
    std::unique_ptr<TH2Poly> junction = ana::make_junction_hist();

    SiliconHistograms()
        : hitmap("hitmap", "Silicon signals;Detector channel;Events",
                 silicon_channel_count, -0.5, silicon_channel_count - 0.5),
          hitmap_seg("hitmap_seg", "Silicon signals by segment;si_seg;Counts",
                          silicon_segment_count, 0.5, silicon_segment_count + 0.5)
    {
        hitmap.SetDirectory(nullptr);
        hitmap_seg.SetDirectory(nullptr);
    }
};

std::unique_ptr<TH2I> make_silicon_hit_comparison()
{
    constexpr int quadrant_count = silicon_segment_count - 1;
    constexpr int ohmic_channels_per_quadrant = channels_per_segment / quadrant_count;
    auto comparison = std::make_unique<TH2I>(
        "silicon_hit_comparison",
        "Silicon hits (upstream view, CCW from 12 o'clock);Quadrant;Detector side",
        quadrant_count, -0.5, quadrant_count - 0.5, 2, -0.5, 1.5);
    comparison->SetDirectory(nullptr);
    comparison->SetStats(false);
    comparison->SetOption("COLZ TEXT");
    comparison->GetYaxis()->SetBinLabel(1, "Junction");
    comparison->GetYaxis()->SetBinLabel(2, "Ohmic");
    for (int quadrant = 0; quadrant < quadrant_count; ++quadrant) {
        const int first = quadrant * ohmic_channels_per_quadrant;
        const int last = first + ohmic_channels_per_quadrant - 1;
        const auto label = "Q" + std::to_string(quadrant) + " (O " + std::to_string(first)
            + "-" + std::to_string(last) + ")";
        comparison->GetXaxis()->SetBinLabel(quadrant + 1, label.c_str());
    }
    return comparison;
}

struct SiliconHit {
    bool adjacent_dead = false;
    bool adjacent_noisy = false;
    int seg = -1;
    int channel = -1;
    double energy = std::numeric_limits<double>::quiet_NaN();
    double timing_cfd = std::numeric_limits<double>::quiet_NaN();
    double adc_fir = std::numeric_limits<double>::quiet_NaN();
    double amax = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> baseline_subtracted, smoothed, cfd_signal;
};

struct SiliconOutput {
    int silicon_count = 0;
    std::vector<bool> adjacent_dead, adjacent_noisy;
    // Counts and flags are independent of the full-assignment status codes.
    int particle_count = 0;
    bool has_particle = false;
    bool partial_event = false;
    std::vector<bool> has_waveform; // Per input hit, even when waveform storage is disabled.
    std::vector<bool> recovered;    // Per particle, only for isolated-pair recovery.
    // One score per reconstructed particle, indexed like junction_index_si.
    std::vector<double> amax_alpha;
    std::vector<bool> amax_alpha_valid;
    std::vector<bool> alpha_gate;
    std::array<std::vector<bool>, carbon12::kinematic_gates.size()> kinema_gate;
    bool event_alpha_gate = false;
    std::vector<bool> event_kinema_gate;
    std::vector<double> junction_energy, ohmic_energy, theta_deg, phi_deg, excitation;
    std::vector<ReconstructedParticle> particles;
    int reco_status = -1;
    std::vector<int> junction_index, neighbor_index, ohmic_index, ohmic_neighbor_index;
    std::vector<int> segment_reco_status;
    std::vector<bool> junction_merged, ohmic_merged, energy_from_ohmic;
    std::vector<double> reco_energy, radius_mm, phi_rad;
    std::vector<int> module, channel, segment, strip;
    std::vector<double> ts_ns, ts_corr_ns, timing_ns;
    std::vector<UShort_t> adc_hard;
    std::vector<double> adc_fir, energy, amax;
    std::vector<std::vector<ULong64_t>> amax_hard;
    std::vector<std::vector<Short_t>> waveform;
    bool save_processed_waveforms = false;
    std::vector<std::vector<double>> waveform_bsub, waveform_ma, waveform_cfd;

    void clear()
    {
        silicon_count = 0;
        particle_count = 0;
        has_particle = false;
        partial_event = false;
        has_waveform.clear();
        recovered.clear();
        adjacent_dead.clear();
        adjacent_noisy.clear();
        amax_alpha.clear();
        amax_alpha_valid.clear();
        alpha_gate.clear();
        for (auto& gate : kinema_gate) gate.clear();
        event_alpha_gate = false;
        event_kinema_gate.clear();
        junction_energy.clear();
        ohmic_energy.clear();
        theta_deg.clear();
        phi_deg.clear();
        excitation.clear();
        particles.clear();
        reco_status = -1;
        junction_index.clear();
        neighbor_index.clear();
        ohmic_index.clear();
        ohmic_neighbor_index.clear();
        segment_reco_status.assign(4, -1);
        junction_merged.clear();
        ohmic_merged.clear();
        energy_from_ohmic.clear();
        reco_energy.clear();
        radius_mm.clear();
        phi_rad.clear();
        module.clear();
        channel.clear();
        segment.clear();
        strip.clear();
        ts_ns.clear();
        ts_corr_ns.clear();
        timing_ns.clear();
        adc_hard.clear();
        adc_fir.clear();
        energy.clear();
        amax_hard.clear();
        amax.clear();
        waveform.clear();
        waveform_bsub.clear();
        waveform_ma.clear();
        waveform_cfd.clear();
    }

    void append(const TimedHit& raw, SiliconHit&& hit, UShort_t adc,
                const ULong64_t (&hardware_amax)[4], const std::vector<Short_t>& samples)
    {
        adjacent_dead.push_back(hit.adjacent_dead);
        adjacent_noisy.push_back(hit.adjacent_noisy);
        module.push_back(raw.module);
        channel.push_back(raw.channel);
        segment.push_back(hit.seg);
        strip.push_back(hit.channel);
        ts_ns.push_back(raw.timestamp_ns);
        ts_corr_ns.push_back(raw.corrected_ns);
        const double timing = hit.timing_cfd;
        timing_ns.push_back(timing >= 0.0 ? timing * waveform_sample_period_ns : timing);
        adc_hard.push_back(adc);
        adc_fir.push_back(hit.adc_fir);
        energy.push_back(hit.energy);
        amax_hard.emplace_back(hardware_amax, hardware_amax + 4);
        amax.push_back(hit.amax);
        has_waveform.push_back(!samples.empty());
        waveform.push_back(samples);
        if (save_processed_waveforms) {
            waveform_bsub.push_back(std::move(hit.baseline_subtracted));
            waveform_ma.push_back(std::move(hit.smoothed));
            waveform_cfd.push_back(std::move(hit.cfd_signal));
        }
    }
};

} // namespace

struct SiliconAnalysis::State {
    SiliconOutput output;
    std::unique_ptr<si_reco::Reconstruction> reconstruction;
    SiliconCalibrations calibrations;
    art::WaveformAnalyzer waveform_analyzer;
    SiliconHistograms hits;
    std::unique_ptr<TH2I> hit_comparison = make_silicon_hit_comparison();
    std::array<SiliconSegmentHistograms, silicon_segment_count> energy_histograms;

    SiliconHit analyze_hit(const DetectorAddress& address, ModuleChannel digitizer_channel,
                           double adc, ULong64_t amax_hard, const std::vector<Short_t>& waveform);

    template <typename Visitor>
    void visit_canvases(Visitor visit)
    {
        // Keep comparison canvases together, in segment and channel order.
        for (int segment = 1; segment <= silicon_segment_count; ++segment) {
            for (const auto& canvas : energy_histograms[segment - 1].comparison_canvases) {
                visit("silicon/amax_energy", *canvas);
            }
        }
    }

    template <typename Visitor>
    void visit_histograms(Visitor visit)
    {
        if (reconstruction) reconstruction->visit_histograms(visit);
        visit("silicon/hit", hits.hitmap);
        visit("silicon/hit", hits.hitmap_seg);
        visit("silicon/hit", *hits.ohmic);
        visit("silicon/hit", *hits.junction);
        visit("silicon/hit", *hit_comparison);
        for (int segment = 1; segment <= silicon_segment_count; ++segment) {
            const auto& histograms = energy_histograms[segment - 1];
            visit("silicon/spectra", *histograms.adc_hard);
            visit("silicon/spectra", *histograms.adc_fir);
            visit("silicon/spectra", *histograms.energy);
            visit("silicon/waveform_efficiency", *histograms.waveform_total);
            visit("silicon/waveform_efficiency", *histograms.waveform_missing);
            visit("silicon/waveform_efficiency", *histograms.waveform_efficiency);
            visit("silicon/timing_cfd", *histograms.timing_cfd);
            visit("silicon/time_resolution", *histograms.time_resolution);
            if (histograms.ohmic_trigger_timing)
                visit("silicon/time_resolution_ohmic", *histograms.ohmic_trigger_timing);

            const auto directory = "silicon/amax_energy/seg" + std::to_string(segment);
            visit(directory.c_str(), *histograms.correlations.amax_hard);
            visit(directory.c_str(), *histograms.correlations.amax);
            for (int channel = 0; channel < channels_per_segment; ++channel) {
                const auto& correlations = histograms.channel_correlations[channel];
                visit(directory.c_str(), *correlations.amax_hard);
                visit(directory.c_str(), *correlations.amax);
            }
        }
    }
};

SiliconAnalysis::SiliconAnalysis(const std::string& calibration_path, bool build_events)
    : state(std::make_unique<State>())
{
    state->calibrations = load_silicon_calibrations(calibration_path);
    if (build_events) {
        const auto options = si_reco::configured_options(calibration_path);
        state->reconstruction = std::make_unique<si_reco::Reconstruction>(options);
    }
    constexpr HistogramAxis channel_axis{channels_per_segment, -0.5, channels_per_segment - 0.5};
    for (int segment = 1; segment <= silicon_segment_count; ++segment) {
        const auto name = "si_seg" + std::to_string(segment);
        const auto segment_label = "Seg" + std::to_string(segment);
        const char* side = segment == silicon_segment_count ? "Ohmic" : "Junction";
        const auto detector_label = segment_label + " (" + side + ")";
        auto& histograms = state->energy_histograms[segment - 1];
        histograms.adc_hard = make_histogram(
            name, "Hardware ADC by channel - " + detector_label + ";Silicon channel;adc_hard",
            channel_axis, adc_hard_axis);
        histograms.adc_fir = make_histogram(
            name + "_adc_fir", "FIR ADC by channel - " + detector_label + ";Silicon channel;adc_fir",
            channel_axis, adc_fir_axis);
        histograms.energy = make_histogram(
            name + "_energy",
            "Calibrated energy by channel - " + detector_label + ";Silicon channel;Energy (MeV)",
            channel_axis, energy_axis);

        const auto axes = detector_label + ";Silicon channel;Energy [MeV]";
        histograms.waveform_total = make_histogram(
            name + "_total", "All hits - " + axes, channel_axis, waveform_energy_axis);
        histograms.waveform_missing = make_histogram(
            name + "_missing", "No waveform - " + axes, channel_axis, waveform_energy_axis);
        auto& efficiency = histograms.waveform_efficiency;
        efficiency = std::make_unique<TProfile2D>(
            (name + "_efficiency").c_str(), ("Waveform present - " + axes + ";Efficiency [%]").c_str(),
            channel_axis.bins, channel_axis.min, channel_axis.max,
            waveform_energy_axis.bins, waveform_energy_axis.min, waveform_energy_axis.max);
        efficiency->SetDirectory(nullptr);
        efficiency->SetOption("COLZ");
        efficiency->SetMinimum(0.);
        efficiency->SetMaximum(100.);

        histograms.timing_cfd = make_histogram(
            name, "CFD timing by channel - " + detector_label + ";si_ch;CFD timing (samples)",
            channel_axis, timing_cfd_axis);

        histograms.time_resolution = make_histogram(
            name, "Time resolution " + detector_label
                + ";si_ch;Time difference [ns]",
            channel_axis, time_resolution_axis);

        if (build_events) {
            histograms.ohmic_trigger_timing = make_histogram(
                name + "_dt_ohmic", detector_label + " relative to Ohmic trigger;si_ch;Hit - trigger [ns]",
                channel_axis, time_resolution_axis);
        }

        const auto hard_title = "Hardware Amax vs Energy - " + detector_label;
        const auto soft_title = "Soft " + segment_label;
        histograms.correlations = make_correlations(
            "all", hard_title + " All channels", soft_title + " All");
        for (int channel = 0; channel < channels_per_segment; ++channel) {
            const auto channel_number = std::to_string(channel);
            const auto channel_name = "ch" + channel_number;
            const auto channel_label = " Ch" + channel_number;
            histograms.channel_correlations[channel] = make_correlations(
                channel_name, hard_title + channel_label, soft_title + channel_label);
        }
        make_comparison_canvases(segment, histograms);
    }
}

SiliconAnalysis::~SiliconAnalysis() = default;

void SiliconAnalysis::add_branches(TTree& tree, bool save_processed_waveforms, bool save_waveforms)
{
    auto& output = state->output;
    output.save_processed_waveforms = save_processed_waveforms;
    if (!tree.Branch("event_size_si", &output.silicon_count, "event_size_si/I")
        || !tree.Branch("adjacent_dead_si", &output.adjacent_dead)
        || !tree.Branch("adjacent_noisy_si", &output.adjacent_noisy)
        || !tree.Branch("module_si", &output.module)
        || !tree.Branch("channel_si", &output.channel)
        || !tree.Branch("seg_si", &output.segment)
        || !tree.Branch("ch_si", &output.strip)
        || !tree.Branch("ts_ns_si", &output.ts_ns)
        || !tree.Branch("ts_corr_ns_si", &output.ts_corr_ns)
        || !tree.Branch("timing_ns_si", &output.timing_ns)
        || !tree.Branch("adc_hard", &output.adc_hard)
        || !tree.Branch("adc_fir", &output.adc_fir)
        || !tree.Branch("energy_hard", &output.energy)
        || !tree.Branch("amax_hard", &output.amax_hard)
        || !tree.Branch("amax", &output.amax)
        || !tree.Branch("has_waveform_si", &output.has_waveform)
        || (save_waveforms && !tree.Branch("waveform", &output.waveform))) {
        throw std::runtime_error("Cannot create silicon output branches");
    }
    if (state->reconstruction
        && (!tree.Branch("event_size_particle_si", &output.particle_count, "event_size_particle_si/I")
            || !tree.Branch("has_particle_si", &output.has_particle, "has_particle_si/O")
            || !tree.Branch("partial_event_si", &output.partial_event, "partial_event_si/O")
            || !tree.Branch("recovered_si", &output.recovered)
            || !tree.Branch("reco_status_si", &output.reco_status, "reco_status_si/I")
            || !tree.Branch("event_alpha_gate_si", &output.event_alpha_gate, "event_alpha_gate_si/O")
            || !tree.Branch("event_kinema_gate_si", &output.event_kinema_gate)
            || !tree.Branch("amax_alpha_si", &output.amax_alpha)
            || !tree.Branch("amax_alpha_valid_si", &output.amax_alpha_valid)
            || !tree.Branch("alpha_gate_si", &output.alpha_gate)
            || !tree.Branch("junction_energy_mev_si", &output.junction_energy)
            || !tree.Branch("ohmic_energy_mev_si", &output.ohmic_energy)
            || !tree.Branch("theta_deg_si", &output.theta_deg)
            || !tree.Branch("phi_deg_si", &output.phi_deg)
            || !tree.Branch("excitation_mev_si", &output.excitation)
            || !tree.Branch("junction_index_si", &output.junction_index)
            || !tree.Branch("junction_neighbor_index_si", &output.neighbor_index)
            || !tree.Branch("ohmic_index_si", &output.ohmic_index)
            || !tree.Branch("ohmic_neighbor_index_si", &output.ohmic_neighbor_index)
            || !tree.Branch("reco_status_by_segment_si", &output.segment_reco_status)
            || !tree.Branch("junction_merged_si", &output.junction_merged)
            || !tree.Branch("ohmic_merged_si", &output.ohmic_merged)
            || !tree.Branch("reco_energy_from_ohmic_si", &output.energy_from_ohmic)
            || !tree.Branch("reco_energy_mev_si", &output.reco_energy)
            || !tree.Branch("reco_radius_mm_si", &output.radius_mm)
            || !tree.Branch("reco_phi_rad_si", &output.phi_rad))) {
        throw std::runtime_error("Cannot create silicon reconstruction branches");
    }
    if (state->reconstruction) {
        for (size_t i = 0; i < carbon12::kinematic_gates.size(); ++i) {
            const auto name = std::string("kinema_gate_") + carbon12::kinematic_gates[i].branch_label + "_si";
            if (!tree.Branch(name.c_str(), &output.kinema_gate[i])) {
                throw std::runtime_error("Cannot create silicon particle gate branch");
            }
        }
    }
    if (save_processed_waveforms
        && (!tree.Branch("waveform_bsub_si", &output.waveform_bsub)
            || !tree.Branch("waveform_ma_si", &output.waveform_ma)
            || !tree.Branch("waveform_cfd_si", &output.waveform_cfd))) {
        throw std::runtime_error("Cannot create processed silicon waveform branches");
    }
}

void SiliconAnalysis::clear_event()
{
    state->output.clear();
}

void SiliconAnalysis::analyze(const DetectorAddress& address, const TimedHit& hit, UShort_t adc,
                              const ULong64_t (&amax_hard)[4], const std::vector<Short_t>& waveform)
{
    auto result = state->analyze_hit(address, {hit.module, hit.channel}, adc, amax_hard[0], waveform);
    result.adjacent_dead = address.adjacent_dead;
    result.adjacent_noisy = address.adjacent_noisy;
    state->output.append(hit, std::move(result), adc, amax_hard, waveform);
    ++state->output.silicon_count;
}

void SiliconAnalysis::store_unhandled_hit(const TimedHit& hit, UShort_t adc,
                                          const ULong64_t (&amax_hard)[4],
                                          const std::vector<Short_t>& waveform)
{
    // Keep the raw output of mapped signals that do not have a dedicated analysis yet.
    state->output.append(hit, SiliconHit{}, adc, amax_hard, waveform);
}

int SiliconAnalysis::size() const
{
    return state->output.silicon_count;
}

int SiliconAnalysis::stored_hit_count() const
{
    return static_cast<int>(state->output.module.size());
}

SiliconHit SiliconAnalysis::State::analyze_hit(const DetectorAddress& address,
                                               ModuleChannel digitizer_channel, double adc,
                                               ULong64_t amax_hard, const std::vector<Short_t>& waveform)
{
    const auto coefficients = calibrations.find(digitizer_channel);
    const auto* calibration = coefficients == calibrations.end()
        ? nullptr : &coefficients->second;
    const double energy = calibration ? calibration->offset + calibration->slope * adc
        : std::numeric_limits<double>::quiet_NaN();
    SiliconHit hit;
    hit.seg = address.detector_seg;
    hit.channel = address.detector_ch;
    hit.energy = energy;
    if (hit.seg < 1 || hit.seg > silicon_segment_count
        || hit.channel < 0 || hit.channel >= channels_per_segment) {
        return hit;
    }

    const auto& waveform_config = waveform_analyzer.GetConfig();
    if (waveform.size() > static_cast<std::size_t>(waveform_config.baselineEnd)) {
        auto baseline_subtracted = waveform_analyzer.subtract_baseline(waveform);
        auto smoothed = waveform_analyzer.applyMovingFilter(baseline_subtracted);
        hit.timing_cfd = waveform_analyzer.extractCfdTiming(
            smoothed, output.save_processed_waveforms ? &hit.cfd_signal : nullptr);
#ifdef IFIN_ENABLE_SILICON_FIR
        hit.adc_fir = waveform_analyzer.extractADCbyFIR(baseline_subtracted, LPF_f15_N401_par);
#endif
        hit.amax = waveform_analyzer.extractAmax(baseline_subtracted);
        if (output.save_processed_waveforms) {
            hit.baseline_subtracted = std::move(baseline_subtracted);
            hit.smoothed = std::move(smoothed);
        }
    }

    auto& segment_histograms = energy_histograms[hit.seg - 1];
    segment_histograms.adc_hard->Fill(hit.channel, adc);
    if (std::isfinite(hit.timing_cfd) && hit.timing_cfd >= 0.0) {
        segment_histograms.timing_cfd->Fill(hit.channel, hit.timing_cfd);
    }
    if (std::isfinite(hit.adc_fir)) {
        segment_histograms.adc_fir->Fill(hit.channel, hit.adc_fir);
    }

    if (std::isfinite(energy)) {
        segment_histograms.energy->Fill(hit.channel, energy);
        segment_histograms.waveform_total->Fill(hit.channel, energy);
        if (waveform.empty()) segment_histograms.waveform_missing->Fill(hit.channel, energy);
        segment_histograms.waveform_efficiency->Fill(hit.channel, energy, waveform.empty() ? 0. : 100.);
        auto& segment = segment_histograms.correlations;
        auto& channel = segment_histograms.channel_correlations[hit.channel];
        segment.amax_hard->Fill(energy, amax_hard);
        channel.amax_hard->Fill(energy, amax_hard);
        if (std::isfinite(hit.amax)) {
            segment.amax->Fill(energy, hit.amax);
            channel.amax->Fill(energy, hit.amax);
        }
    }


    const int detector_channel = (hit.seg - 1) * channels_per_segment + hit.channel;
    hits.hitmap.Fill(detector_channel);
    hits.hitmap_seg.Fill(hit.seg);
    constexpr int junction_segments = silicon_segment_count - 1;
    constexpr int ohmic_channels_per_quadrant = channels_per_segment / junction_segments;
    const bool is_ohmic = hit.seg == silicon_segment_count;
    const int quadrant = is_ohmic ? hit.channel / ohmic_channels_per_quadrant : hit.seg - 1;
    hit_comparison->Fill(quadrant, is_ohmic ? 1 : 0);
    ana::fill_silicon_hit(*hits.ohmic, *hits.junction, hit.seg, hit.channel);
    return hit;
}

void SiliconAnalysis::reconstruct_event()
{
    auto& output = state->output;
    std::vector<si_reco::Strip> strips;
    std::vector<size_t> output_indices;
    for (size_t i = 0; i < output.segment.size(); ++i) {
        if (output.segment[i] == -1) continue; // Placeholder for other detector types.
        output_indices.push_back(i);
        strips.push_back({output.segment[i], output.strip[i], output.energy[i],
                          output.ts_corr_ns[i], output.timing_ns[i]});
    }
    const auto result = state->reconstruction->analyze(strips);
    output.reco_status = static_cast<int>(result.status);
    output.particle_count = static_cast<int>(result.particles.size());
    output.has_particle = !result.particles.empty();
    output.partial_event = output.has_particle && result.status != si_reco::Status::Unique;
    output.segment_reco_status.clear();
    for (auto status : result.segment_status) output.segment_reco_status.push_back(static_cast<int>(status));
    for (const auto& particle : result.particles) {
        const auto i = output_indices.at(particle.ohmic);
        output.junction_index.push_back(output_indices.at(particle.junction));
        const int neighbor = particle.neighbor < 0 ? -1 : static_cast<int>(output_indices.at(particle.neighbor));
        output.neighbor_index.push_back(neighbor);
        output.ohmic_index.push_back(i);
        const int ohmic_neighbor = particle.ohmic_neighbor < 0 ? -1
            : static_cast<int>(output_indices.at(particle.ohmic_neighbor));
        output.ohmic_neighbor_index.push_back(ohmic_neighbor);
        output.recovered.push_back(particle.recovered);
        output.junction_merged.push_back(particle.junction_merged);
        output.ohmic_merged.push_back(particle.ohmic_merged);
        output.energy_from_ohmic.push_back(particle.energy_from_ohmic);
        output.reco_energy.push_back(particle.energy_mev);
        output.radius_mm.push_back(particle.radius_mm);
        output.phi_rad.push_back(particle.phi_rad);
        const auto junction = output_indices.at(particle.junction);
        double junction_energy = output.energy[junction];
        bool has_waveform = !output.waveform[junction].empty();
        auto leading = junction;
        if (neighbor >= 0) {
            junction_energy += output.energy[neighbor];
            has_waveform = has_waveform || !output.waveform[neighbor].empty();
            if (output.energy[neighbor] > output.energy[junction]) leading = neighbor;
        }
        ReconstructedParticle reconstructed;
        reconstructed.junction_index = static_cast<int>(junction);
        reconstructed.junction_neighbor_index = neighbor;
        reconstructed.ohmic_index = static_cast<int>(i);
        reconstructed.ohmic_neighbor_index = ohmic_neighbor;
        reconstructed.recovered = particle.recovered;
        reconstructed.junction_merged = particle.junction_merged;
        reconstructed.ohmic_merged = particle.ohmic_merged;
        reconstructed.energy_from_ohmic = particle.energy_from_ohmic;
        reconstructed.leading_junction_index = static_cast<int>(leading);
        reconstructed.module = output.module[leading];
        reconstructed.input_channel = output.channel[leading];
        reconstructed.segment = output.segment[leading];
        reconstructed.channel = output.strip[leading];
        reconstructed.energy_mev = particle.energy_mev;
        reconstructed.junction_energy_mev = particle.junction_merged ? missing_value : junction_energy;
        reconstructed.ohmic_energy_mev = particle.ohmic_merged ? missing_value
            : output.energy[i] + (ohmic_neighbor >= 0 ? output.energy[ohmic_neighbor] : 0.0);
        reconstructed.leading_energy_mev = output.energy[leading];
        reconstructed.radius_mm = particle.radius_mm;
        reconstructed.phi_rad = particle.phi_rad;
        reconstructed.ts_corr_ns = output.ts_corr_ns[leading];
        reconstructed.timing_ns = output.timing_ns[leading];
        reconstructed.amax_soft = output.amax[leading];
        reconstructed.amax_hard = output.amax_hard[leading][0];
        reconstructed.has_waveform = has_waveform;
        output.particles.push_back(std::move(reconstructed));
    }
}

void SiliconAnalysis::fill_ohmic_trigger_timing(int trigger_index)
{
    const auto& hits = state->output;
    if (trigger_index < 0 || static_cast<size_t>(trigger_index) >= hits.segment.size()) return;
    const auto trigger = static_cast<size_t>(trigger_index);
    if (hits.segment[trigger] != 5 || !(hits.timing_ns[trigger] >= 0.0)) return;

    for (size_t i = 0; i < hits.segment.size(); ++i) {
        const int seg = hits.segment[i];
        if (i == trigger || seg < 1 || seg > 5 || !(hits.timing_ns[i] >= 0.0)) continue;
        const double dt = (hits.ts_corr_ns[i] - hits.ts_corr_ns[trigger])
                        + (hits.timing_ns[i] - hits.timing_ns[trigger]);
        if (std::isfinite(dt))
            state->energy_histograms[seg - 1].ohmic_trigger_timing->Fill(hits.strip[i], dt);
    }
}

void SiliconAnalysis::fill_time_resolution(const ReferenceAnalysis& reference)
{
    const auto& output = state->output;
    for (std::size_t index = 0; index < output.module.size(); ++index) {
        const int segment = output.segment[index];
        const double timing = output.timing_ns[index];
        if (segment < 1 || !std::isfinite(timing) || timing < 0.0) {
            continue;
        }

        const double ref_time_ns = reference.corrected_time_ns(output.module[index]);
        const double hit_time_ns = output.ts_corr_ns[index] + timing;
        const double delta_ns = hit_time_ns - ref_time_ns;
        if (std::isfinite(delta_ns)) {
            auto& histograms = state->energy_histograms.at(segment - 1);
            histograms.time_resolution->Fill(output.strip[index], delta_ns);
        }
    }
}

void SiliconAnalysis::write(TDirectory& output) const
{
    std::map<std::string, TDirectory*> directories;
    auto write_object = [&](const char* path, TObject& histogram) {
        auto [entry, inserted] = directories.try_emplace(path);
        if (inserted) {
            entry->second = &ana::histogram_directory(output, path);
        }
        auto* directory = entry->second;
        if (!directory || directory->WriteTObject(&histogram) <= 0) {
            throw std::runtime_error(std::string("Cannot write silicon histogram: ") + path
                                     + "/" + histogram.GetName());
        }
    };
    state->visit_canvases(write_object);
    state->visit_histograms(write_object);
}

void SiliconAnalysis::apply_run_title(const RunTitle& title)
{
    state->visit_histograms(title);
}

void SiliconAnalysis::register_histograms(THttpServer& server) const
{
    auto register_object = [&server](const char* directory, TObject& object) {
        server.Register(directory, &object);
    };
    state->visit_canvases(register_object);
    state->visit_histograms(register_object);
}

void SiliconAnalysis::reset_histograms()
{
    state->visit_histograms([](const char*, TH1& histogram) {
        // Preserve theory curves attached to kinematics histograms.
        histogram.Reset("ICES");
    });
}

}

void ana::SiliconAnalysis::store_particle_analysis(const std::vector<ReconstructedParticle>& particles)
{
    auto& output = state->output;
    if (particles.size() != output.particles.size()) {
        throw std::runtime_error("Particle analysis changed the reconstructed particle count");
    }
    output.particles = particles;
    output.amax_alpha.clear();
    output.amax_alpha_valid.clear();
    output.alpha_gate.clear();
    for (auto& gate : output.kinema_gate) gate.clear();
    output.junction_energy.clear();
    output.ohmic_energy.clear();
    output.theta_deg.clear();
    output.phi_deg.clear();
    output.excitation.clear();
    output.event_alpha_gate = false;
    output.event_kinema_gate.assign(carbon12::kinematic_gates.size(), false);
    for (const auto& particle : output.particles) {
        if (particle.kinema_gates.size() != output.kinema_gate.size()) {
            throw std::runtime_error("Particle kinematic gate count does not match configuration");
        }
        output.amax_alpha.push_back(particle.amax_alpha);
        output.amax_alpha_valid.push_back(std::isfinite(particle.amax_alpha));
        output.alpha_gate.push_back(particle.alpha_gate);
        for (size_t gate = 0; gate < output.kinema_gate.size(); ++gate) {
            output.kinema_gate[gate].push_back(particle.kinema_gates[gate]);
            output.event_kinema_gate[gate] = output.event_kinema_gate[gate] || particle.kinema_gates[gate];
        }
        output.junction_energy.push_back(particle.junction_energy_mev);
        output.ohmic_energy.push_back(particle.ohmic_energy_mev);
        output.theta_deg.push_back(particle.theta_deg);
        output.phi_deg.push_back(particle.phi_deg);
        output.excitation.push_back(particle.excitation_mev);
        output.event_alpha_gate = output.event_alpha_gate || particle.alpha_gate;
    }
}

const std::vector<ana::ReconstructedParticle>& ana::SiliconAnalysis::particles() const
{
    return state->output.particles;
}

std::vector<ana::SiliconHitData> ana::SiliconAnalysis::event_hits() const
{
    const auto& output = state->output;
    std::vector<SiliconHitData> hits;
    hits.reserve(output.module.size());
    for (size_t i = 0; i < output.module.size(); ++i) {
        hits.push_back({output.module[i], output.channel[i], output.segment[i], output.strip[i],
            output.adc_hard[i], output.energy[i], output.ts_ns[i], output.ts_corr_ns[i],
            output.timing_ns[i], output.amax[i], static_cast<double>(output.amax_hard[i][0]),
            !output.waveform[i].empty(), output.adjacent_dead[i], output.adjacent_noisy[i]});
    }
    return hits;
}
