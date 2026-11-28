#include "inc/silicon_analysis.hpp"
#include "inc/silicon_hists.hpp"
#include "inc/TWaveformAnalysis.hpp"
#include "inc/filter/LPF_f15_N401.hpp"

#include <TDirectory.h>
#include <TH1I.h>
#include <TH2I.h>
#include <THttpServer.h>

#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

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
constexpr HistogramAxis energy_axis{600, 0.0, 12.0};
constexpr HistogramAxis timing_cfd_axis{4096, 0.0, 4096.0};
constexpr HistogramAxis correlation_energy_axis{240, 0.0, 12.0};
constexpr HistogramAxis amax_hard_axis{256, 0.0, 65536.0};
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
    std::unique_ptr<TH2I> timing_cfd;
    SiliconCorrelations correlations;
    std::array<SiliconCorrelations, channels_per_segment> channel_correlations;
};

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

std::unique_ptr<TH2I> make_silicon_quadrant_comparison()
{
    constexpr int quadrant_count = silicon_segment_count - 1;
    constexpr int ohmic_channels_per_quadrant = channels_per_segment / quadrant_count;
    auto comparison = std::make_unique<TH2I>(
        "silicon_quadrant_comparison",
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

} // namespace

struct SiliconAnalysis::State {
    SiliconCalibrations calibrations;
    art::WaveformAnalyzer waveform_analyzer;
    SiliconHistograms hits;
    std::unique_ptr<TH2I> quadrant_comparison = make_silicon_quadrant_comparison();
    std::array<SiliconSegmentHistograms, silicon_segment_count> energy_histograms;

    template <typename Visitor>
    void visit_histograms(Visitor visit)
    {
        visit("silicon/hit", hits.hitmap);
        visit("silicon/hit", hits.hitmap_seg);
        visit("silicon/hit", *hits.ohmic);
        visit("silicon/hit", *hits.junction);
        visit("silicon", *quadrant_comparison);
        for (int segment = 1; segment <= silicon_segment_count; ++segment) {
            const auto& histograms = energy_histograms[segment - 1];
            visit("silicon/spectra", *histograms.adc_hard);
            visit("silicon/spectra", *histograms.adc_fir);
            visit("silicon/spectra", *histograms.energy);
            visit("silicon/timing_cfd", *histograms.timing_cfd);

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

SiliconAnalysis::SiliconAnalysis(const std::string& calibration_path)
    : state(std::make_unique<State>())
{
    state->calibrations = load_silicon_calibrations(calibration_path);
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

        histograms.timing_cfd = make_histogram(
            name, "CFD timing by channel - " + detector_label + ";si_ch;CFD timing (samples)",
            channel_axis, timing_cfd_axis);

        const auto hard_title = "Hardware Amax vs calibrated energy - " + detector_label;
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
    }
}

SiliconAnalysis::~SiliconAnalysis() = default;

SiliconEvent SiliconAnalysis::analyze(const DetectorAddress& address, ModuleChannel digitizer_channel,
                                      double adc, ULong64_t amax_hard, const std::vector<Short_t>& waveform)
{
    const auto coefficients = state->calibrations.find(digitizer_channel);
    const auto* calibration = coefficients == state->calibrations.end()
        ? nullptr : &coefficients->second;
    auto& waveform_analyzer = state->waveform_analyzer;
    auto& hits = state->hits;
    const double energy = calibration ? calibration->offset + calibration->slope * adc
        : std::numeric_limits<double>::quiet_NaN();
    SiliconEvent event{address.detector_seg, address.detector_ch, energy};
    if (event.seg < 1 || event.seg > silicon_segment_count
        || event.channel < 0 || event.channel >= channels_per_segment) {
        return event;
    }

    const auto& waveform_config = waveform_analyzer.GetConfig();
    if (waveform.size() > static_cast<std::size_t>(waveform_config.baselineEnd)) {
        const auto baseline_subtracted = waveform_analyzer.subtract_baseline(waveform);
        const auto smoothed = waveform_analyzer.applyMovingFilter(baseline_subtracted);
        event.timing_cfd = waveform_analyzer.extractCfdTiming(smoothed);
        event.adc_fir = waveform_analyzer.extractADCbyFIR(baseline_subtracted, LPF_f15_N401_par);
        event.amax = waveform_analyzer.extractAmax(baseline_subtracted);
    }

    auto& segment_histograms = state->energy_histograms[event.seg - 1];
    segment_histograms.adc_hard->Fill(event.channel, adc);
    if (std::isfinite(event.timing_cfd) && event.timing_cfd >= 0.0) {
        segment_histograms.timing_cfd->Fill(event.channel, event.timing_cfd);
    }
    if (std::isfinite(event.adc_fir)) {
        segment_histograms.adc_fir->Fill(event.channel, event.adc_fir);
    }

    if (std::isfinite(energy)) {
        segment_histograms.energy->Fill(event.channel, energy);
        auto& segment = segment_histograms.correlations;
        auto& channel = segment_histograms.channel_correlations[event.channel];
        segment.amax_hard->Fill(energy, amax_hard);
        channel.amax_hard->Fill(energy, amax_hard);
        if (std::isfinite(event.amax)) {
            segment.amax->Fill(energy, event.amax);
            channel.amax->Fill(energy, event.amax);
        }
    }

    const int detector_channel = (event.seg - 1) * channels_per_segment + event.channel;
    hits.hitmap.Fill(detector_channel);
    hits.hitmap_seg.Fill(event.seg);
    constexpr int junction_segments = silicon_segment_count - 1;
    constexpr int ohmic_channels_per_quadrant = channels_per_segment / junction_segments;
    const bool is_ohmic = event.seg == silicon_segment_count;
    const int quadrant = is_ohmic ? event.channel / ohmic_channels_per_quadrant : event.seg - 1;
    state->quadrant_comparison->Fill(quadrant, is_ohmic ? 1 : 0);
    ana::fill_silicon_hit(*hits.ohmic, *hits.junction, event.seg, event.channel);
    return event;
}

void SiliconAnalysis::write(TDirectory& output) const
{
    std::map<std::string, TDirectory*> directories;
    state->visit_histograms([&](const char* path, TH1& histogram) {
        auto [entry, inserted] = directories.try_emplace(path);
        if (inserted) {
            entry->second = output.mkdir(path, "", true);
        }
        auto* directory = entry->second;
        if (!directory || directory->WriteTObject(&histogram) <= 0) {
            throw std::runtime_error(std::string("Cannot write silicon histogram: ") + path
                                     + "/" + histogram.GetName());
        }
    });
}

void SiliconAnalysis::register_histograms(THttpServer& server) const
{
    state->visit_histograms([&server](const char* directory, TH1& histogram) {
        server.Register(directory, &histogram);
    });
}

void SiliconAnalysis::reset_histograms()
{
    state->visit_histograms([](const char*, TH1& histogram) {
        histogram.Reset();
    });
}

}
