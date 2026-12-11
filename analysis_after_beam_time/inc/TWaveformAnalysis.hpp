#pragma once

#include <algorithm>
#include <cmath>
#include <iterator>
#include <numeric>
#include <stdexcept>
#include <vector>

// ROOT Headers
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>

namespace art {

struct ProcessingConfig {
    int baselineStart = 0;
    int baselineEnd = 101;
    int movingAverageWindow = 20;          // before and after 20 sample, 41 sample (82ns)
    int trapezoidL = 20;
    int trapezoidG = 0;
    int triangle = 8;
    int caenTrapezoidK = 150;              // Trapezoidal Rise Time
    int caenTrapezoidL = 250;              // Trapezoidal Rise Time + Flat Top (L > K)
    int caenDecaySample = 10000;           // For M factor in trapezoidal filter
    double caenAdcGain = 0.5e-7;           // ADC Gain
    // Previous silicon CFD settings:
    // double cfdFraction = 0.20;
    // int cfdDelay = 20;
    // double cfdArmThreshold = 100.0;
    double cfdFraction = 0.50;
    int cfdDelay = 48;                     // Delay in samples.
    double cfdArmThreshold = 100.0;        // Arm threshold in ADC counts.
};

// For tuning and debugging
struct HistgramsForTuning {
    TH2D *hWaveRaw = nullptr;
    TH2D *hWaveSubBaseline = nullptr;
    TH2D *hWavedk = nullptr;
    TH2D *hWavedkl = nullptr;
    TH2D *hWavedsn = nullptr;
    TH1D *hTrapFlatTopTiming = nullptr;
    TH2D *hWaveCfd = nullptr;
    TH2D *hWaveCfdBad = nullptr;
    TH1D *hCfdTiming = nullptr;
    TH2D *hWaveTriangle = nullptr; 
};

class WaveformAnalyzer {
private:
    ProcessingConfig config;
    HistgramsForTuning hist;
    bool isTuningMode;

public:
    WaveformAnalyzer();
    ~WaveformAnalyzer();

    // analysis conf
    void SetConfig(const ProcessingConfig& c) { config = c; }
    const ProcessingConfig& GetConfig() const { return config; }

    // Flag
    void EnableTuning(int waveformLength);
    void WriteHistograms();
    bool DrawHistogramForTuning();

    // -----------------------------------------------------
    // waveform algolism
    // -----------------------------------------------------
    template<typename T>
    std::vector<double> subtract_baseline(const std::vector<T>& waveform);

    template<typename T>
    std::vector<double> applyMovingFilter(const std::vector<T> &wave);

    std::vector<double> applyCAENTrapezoidalFilter(const std::vector<double> &waveformSubBaseline);
    std::vector<double> applyCAENTrapezoidalFilterWithoutSmoothing(const std::vector<double> &waveform);
    std::vector<double> applyTrapezoidalFilter(const std::vector<double> &waveformSubBaseline);
    std::vector<double> applyTriangleFilter(const std::vector<double> &waveformSubBaseline);
    std::vector<double> applyFIRfilter(const std::vector<double> &data, const std::vector<double> &par);

    // -----------------------------------------------------
    // extract Value
    // -----------------------------------------------------
    std::vector<double> makeCfdSignal(const std::vector<double>& waveform) const;
    double extractCfdTiming(const std::vector<double>& waveformSubBaseline,
                            std::vector<double>* output_signal = nullptr);
    double extractCAENTrapezoidalADC(const std::vector<double> &waveformSubBaselineTrap, double cfdTiming);
    double extractADCbyFIR(const std::vector<double> &waveformSubBaseline, const std::vector<double> &par);
    double extractAmax(const std::vector<double> &waveformSubBaseline);
};



// ----------------------------------------------------------  
// Template member functions
// ----------------------------------------------------------  
template<typename T>
std::vector<double> WaveformAnalyzer::subtract_baseline(const std::vector<T>& waveform) {
    if (config.baselineStart < 0 ||
        config.baselineEnd >= static_cast<int>(waveform.size()) ||
        config.baselineStart > config.baselineEnd) {
        throw std::out_of_range("Invalid baseline range");
    }

    if (waveform.empty()) return {};

    int start = config.baselineStart;
    int end   = config.baselineEnd;

    // baseline calc
    double sum = 0.0;
    int skipSample = 0;
    for (int i = start; i <= end; ++i) {
      if (waveform[i] == 0) {
	skipSample++;
	continue;
      }
      sum += waveform[i];
    }
    int validBaseSamples = (end - start + 1 - skipSample);
    if (validBaseSamples <= 0) {
      // return std::vector<double>(waveform.begin(), waveform.end());
	return std::vector<double>(waveform.size(), 0.0);
    }
    double baseline = sum / validBaseSamples;

    // baseline subtraction
    std::vector<double> waveformSubBaseline;
    waveformSubBaseline.reserve(waveform.size());

    constexpr double polarityThreshold = 50.0;
    int positiveCount = 0;
    int negativeCount = 0;

    for (auto v : waveform) {
        if (v == 0) {
            waveformSubBaseline.push_back(0.0);
            continue;
        }

        const double sub = static_cast<double>(v) - baseline;
        waveformSubBaseline.push_back(sub);
        if (sub > polarityThreshold) {
            ++positiveCount;
        } else if (sub < -polarityThreshold) {
            ++negativeCount;
        }
    }

    if (negativeCount > positiveCount) {
        for (auto& v : waveformSubBaseline) {
            v = -v;
        }
    }

    // tuning hist
    if (isTuningMode && hist.hWaveRaw && hist.hWaveSubBaseline) {
        for (size_t i = 0; i < waveform.size(); ++i) {
            hist.hWaveRaw->Fill(static_cast<double>(i), static_cast<double>(waveform[i]));
            hist.hWaveSubBaseline->Fill(static_cast<double>(i), waveformSubBaseline[i]);
        }
    }

    return waveformSubBaseline;
}

template<typename T>
std::vector<double> WaveformAnalyzer::applyMovingFilter(const std::vector<T> &wave) {
    int mWindowSize = config.movingAverageWindow;
    std::vector<double> waveform(wave.size(), 0.0);
    
    if (mWindowSize <= 0) {
        for (size_t i = 0; i < wave.size(); ++i) {
            waveform[i] = static_cast<double>(wave[i]);
        }
        return waveform;
    }
    
    for (size_t j = 0; j < wave.size(); ++j) {
        double sum = 0.0;
        int count = 0;
        for (int k = -mWindowSize; k <= mWindowSize; ++k) {
            int idx = static_cast<int>(j) + k;
            if (idx >= 0 && idx < (int)wave.size()) {
                sum += wave[idx];
                count++;
            }
        }
        waveform[j] = sum / count;
    }
    return waveform;
}

inline WaveformAnalyzer::WaveformAnalyzer() : isTuningMode(false) {}

inline WaveformAnalyzer::~WaveformAnalyzer() {

}

inline void WaveformAnalyzer::EnableTuning(int waveformLength) {
    isTuningMode = true;

    hist.hWaveRaw = new TH2D("hWaveRaw", "Raw Waveform;Sample;Amplitude",
        waveformLength, 0, waveformLength, 500, -1000, 16000);
    hist.hWaveSubBaseline = new TH2D("hWaveSubBaseline", "Baseline Subtracted Waveform;Sample;Amplitude",
        waveformLength, 0, waveformLength, 500, -1000, 16000);
    hist.hWavedk = new TH2D("hWavedk", "dk;Sample;dk",
        waveformLength, 0, waveformLength, 500, -16000, 16000);
    hist.hWavedkl = new TH2D("hWavedkl", "dkl;Sample;dkl",
        waveformLength, 0, waveformLength, 500, -16000, 16000);
    hist.hWavedsn = new TH2D("hWavedsn", "sn;Sample;sn",
        waveformLength, 0, waveformLength, 500, -1000, 16000);
    hist.hTrapFlatTopTiming = new TH1D("hTrapFlatTopTiming", "CAEN Trapezoidal Flat Top Timing;Sample",
        waveformLength, 0, waveformLength);
    hist.hWaveCfd = new TH2D("hWaveCfd", "CFD Signal;Sample;Amplitude",
        waveformLength, 0, waveformLength, 1600, -8000, 16000);
    hist.hWaveCfdBad = new TH2D("hWaveCfdBad", "Waveforms with CFD Timing Extraction Failure;Sample;Amplitude",
        waveformLength, 0, waveformLength, 500, -1000, 16000);
    hist.hCfdTiming = new TH1D("hCfdTiming", "Extracted CFD Timing;Sample",
        4 * waveformLength, 0, waveformLength);
    hist.hWaveTriangle = new TH2D("hWaveTriangle", "Triangle Filter Output;Sample;Normalized Amplitude",
        waveformLength, 0, waveformLength, 500, -0.5, 1.5);
}

inline void WaveformAnalyzer::WriteHistograms() {
    if (!isTuningMode) return;
    
    if(hist.hWaveRaw) hist.hWaveRaw->Write();
    if(hist.hWaveSubBaseline) hist.hWaveSubBaseline->Write();
    if(hist.hWavedk) hist.hWavedk->Write();
    if(hist.hWavedkl) hist.hWavedkl->Write();
    if(hist.hWavedsn) hist.hWavedsn->Write();
    if(hist.hTrapFlatTopTiming) hist.hTrapFlatTopTiming->Write();
    if(hist.hWaveCfd) hist.hWaveCfd->Write();
    if(hist.hWaveCfdBad) hist.hWaveCfdBad->Write();
    if(hist.hCfdTiming) hist.hCfdTiming->Write();
    if(hist.hWaveTriangle) hist.hWaveTriangle->Write();
}

inline bool WaveformAnalyzer::DrawHistogramForTuning() {
    if (isTuningMode && hist.hWaveRaw) {
        TCanvas *CANVAS1 = new TCanvas("CAENTrap Analysis", "CAENTrap Analysis", 1600, 800);
        CANVAS1->Divide(4, 2);
        CANVAS1->cd(1); hist.hWaveRaw->Draw("COLZ");
        CANVAS1->cd(2); hist.hWaveSubBaseline->Draw("COLZ");
        CANVAS1->cd(3); hist.hWavedk->Draw("COLZ");
        CANVAS1->cd(4); hist.hWavedkl->Draw("COLZ");
        CANVAS1->cd(5); hist.hWavedsn->Draw("COLZ");
        CANVAS1->cd(6); hist.hTrapFlatTopTiming->Draw("COLZ");
        CANVAS1->cd(7); hist.hWaveTriangle->Draw("COLZ");

        TCanvas *CANVAS2 = new TCanvas("CFD Analysis", "CFD Analysis", 1200, 800);
        CANVAS2->Divide(2, 2);
        CANVAS2->cd(1); hist.hWaveRaw->Draw("COLZ");
        CANVAS2->cd(2); hist.hWaveCfdBad->Draw("COLZ");
        CANVAS2->cd(3); hist.hWaveCfd->Draw("COLZ");
        CANVAS2->cd(4); hist.hCfdTiming->Draw("COLZ");
        
        return true;
    }
    return false;
}

inline std::vector<double> WaveformAnalyzer::applyCAENTrapezoidalFilter(const std::vector<double> &waveformSubBaseline) {
    return applyCAENTrapezoidalFilterWithoutSmoothing(applyMovingFilter(waveformSubBaseline));
}

inline std::vector<double> WaveformAnalyzer::applyCAENTrapezoidalFilterWithoutSmoothing(
    const std::vector<double> &waveform) {

    const int K = config.caenTrapezoidK;
    const int L = config.caenTrapezoidL;
    const double M = 1.0 / (std::exp(1.0 / config.caenDecaySample) - 1.0);
    
    std::vector<double> rn;
    rn.reserve(waveform.size());    
    
    double pn_acc = 0.0;
    double sn_acc = 0.0;
    for (size_t j = 0; j < waveform.size(); ++j) {
        double x_j = waveform[j];
        double x_jK = (j >= static_cast<size_t>(K)) ? waveform[j - K] : 0.0;
        double x_jL = (j >= static_cast<size_t>(L)) ? waveform[j - L] : 0.0;
        double x_jKL = (j >= static_cast<size_t>(K + L)) ? waveform[j - (K + L)] : 0.0;

        double dk_curr = x_j - x_jK;
        double dkl_curr = dk_curr - (x_jL - x_jKL);

        if (isTuningMode && hist.hWavedk) hist.hWavedk->Fill(static_cast<double>(j), (j >= static_cast<size_t>(K)) ? dk_curr : 0.0);
        if (isTuningMode && hist.hWavedkl) hist.hWavedkl->Fill(static_cast<double>(j), dkl_curr);

        pn_acc += dkl_curr;
        sn_acc += pn_acc + M * dkl_curr; 
        
        if (isTuningMode && hist.hWavedsn) {
            hist.hWavedsn->Fill(static_cast<double>(j), sn_acc * config.caenAdcGain);
        }
        rn.push_back(sn_acc);
    }
    return rn;
}


inline std::vector<double> WaveformAnalyzer::applyTriangleFilter(const std::vector<double> &waveformSubBaseline) {
    std::vector<double> ret;
    int length = static_cast<int>(waveformSubBaseline.size());

    for (int j = 0, n = length - (2 * config.triangle) + 1; j < n; j++) {
        double tmp = 0;
        for (int k = 0; k < config.triangle; k++) {
            tmp += waveformSubBaseline[j + k] * (-1.0 / config.triangle);
        }
        for (int k = 0; k < config.triangle; k++) {
            tmp += waveformSubBaseline[j + k + config.triangle] * (1.0 / config.triangle);
        }
        ret.push_back(tmp);
    }
    return ret;
}

inline std::vector<double> WaveformAnalyzer::applyFIRfilter(const std::vector<double> &data, const std::vector<double> &par) {
    int M = par.size() - 1;
    std::vector<double> ret;
    std::vector<double> u(M + 1, 0);
    for (size_t i = 0; i < data.size(); ++i) {
        double xn = data[i];
        for (int m = 0; m < M; ++m) {
            u[m] = par[m] * xn + u[m + 1];
        }
        u[M] = par[M] * xn;
        ret.push_back(u[0]);
    }
    return ret;
}

inline std::vector<double> WaveformAnalyzer::makeCfdSignal(const std::vector<double>& waveform) const
{
    std::vector<double> signal(waveform.size(), 0.0);
    if (config.cfdDelay < 0) return signal;
    const auto delay = static_cast<std::size_t>(config.cfdDelay);
    for (std::size_t sample = delay; sample < waveform.size(); ++sample) {
        signal[sample] = waveform[sample - delay] - config.cfdFraction * waveform[sample];
    }
    return signal;
}

inline double WaveformAnalyzer::extractCfdTiming(const std::vector<double>& waveformSubBaseline,
                                                std::vector<double>* output_signal)
{
    double cfdTiming = -1.0;
    if (config.cfdDelay < 0 || waveformSubBaseline.size() <= static_cast<size_t>(config.cfdDelay)) {
        if (output_signal) {
            output_signal->clear();
        }
        return cfdTiming;
    }

    const size_t waveformLength = waveformSubBaseline.size();
    std::vector<double> local_signal;
    auto& cfd_signal = output_signal ? *output_signal : local_signal;
    cfd_signal = makeCfdSignal(waveformSubBaseline);
    const double arm_threshold = config.cfdArmThreshold;
    const auto delay = static_cast<size_t>(config.cfdDelay);

    if (isTuningMode && hist.hWaveCfd) {
        for (size_t j = 0; j < waveformLength; ++j) hist.hWaveCfd->Fill(static_cast<double>(j), cfd_signal[j]);
    }

    bool is_armed = false;
    for (size_t j = delay + 1; j < waveformLength; ++j) {
        if (!is_armed && waveformSubBaseline[j] > arm_threshold) {
            is_armed = true;
        }
        if (is_armed && cfd_signal[j-1] < 0 && cfd_signal[j] >= 0) {
            double delta_y = cfd_signal[j] - cfd_signal[j-1];
            if (delta_y > 0) {
                double sub_sample_offset = (-cfd_signal[j-1]) / delta_y;
                cfdTiming = static_cast<double>(j - 1) + sub_sample_offset;
                if (isTuningMode && hist.hCfdTiming) {
                    hist.hCfdTiming->Fill(cfdTiming);
                }
                return cfdTiming;
            }
        }
    }
    
    if (isTuningMode && hist.hWaveCfdBad) {
        for (size_t j = 0; j < waveformLength; ++j) hist.hWaveCfdBad->Fill(static_cast<double>(j), waveformSubBaseline[j]);
    }
    
    return cfdTiming;
}

inline double WaveformAnalyzer::extractCAENTrapezoidalADC(const std::vector<double> &waveformSubBaselineTrap, double cfdTiming) {
    // The flat-top window is centered relative to the filtered maximum.
    (void)cfdTiming;
    int flattopWidth = config.caenTrapezoidL - config.caenTrapezoidK; 
    
    auto it_max = std::max_element(waveformSubBaselineTrap.begin(), waveformSubBaselineTrap.end());
    int flattopMean = static_cast<int>(std::distance(waveformSubBaselineTrap.begin(), it_max)) - 10;
    
    if (isTuningMode && hist.hTrapFlatTopTiming) {
        hist.hTrapFlatTopTiming->Fill(static_cast<double>(flattopMean));
    }

    int calcWidth = 2 * flattopWidth / 10; 
    

    if (calcWidth <= 0) calcWidth = 1;
    const int length = static_cast<int>(waveformSubBaselineTrap.size());
    const int startIdx = std::clamp(flattopMean - calcWidth / 2, 0, length);
    const int endIdx = std::clamp(flattopMean + calcWidth / 2, 0, length);

    double adcAccum = std::accumulate(
        waveformSubBaselineTrap.begin() + startIdx, 
        waveformSubBaselineTrap.begin() + endIdx, 
        0.0
    );
    double adc = config.caenAdcGain * adcAccum / std::max(1, (endIdx - startIdx));
    return adc;
}

inline double WaveformAnalyzer::extractADCbyFIR(const std::vector<double> &waveformSubBaseline, const std::vector<double> &par) {
    std::vector<double> waveformFIR = applyFIRfilter(waveformSubBaseline, par);
    if (waveformFIR.empty()) return 0.0;
    return *std::max_element(waveformFIR.begin(), waveformFIR.end());
}

inline double WaveformAnalyzer::extractAmax(const std::vector<double> &waveformSubBaseline) {
    if (waveformSubBaseline.empty()) return 0.0;

    int waveformLength = static_cast<int>(waveformSubBaseline.size());
    std::vector<double> waveformNormalize;
    waveformNormalize.reserve(waveformLength);
    
    double adc_max = *std::max_element(waveformSubBaseline.begin(), waveformSubBaseline.end());
    

    if (adc_max <= 0.0) adc_max = 1.0; 

    for (auto v : waveformSubBaseline) {
        waveformNormalize.push_back(v / adc_max);
    }
    
    std::vector<double> waveformTriangle = applyTriangleFilter(waveformNormalize);
    

    if (isTuningMode && hist.hWaveTriangle) {
        for (size_t i = 0; i < waveformTriangle.size(); ++i) {
            hist.hWaveTriangle->Fill(static_cast<double>(i), waveformTriangle[i]);
        }
    }

    if (waveformTriangle.empty()) return 0.0;
    double amax_max = *std::max_element(waveformTriangle.begin(), waveformTriangle.end());
    double amax_min = *std::min_element(waveformTriangle.begin(), waveformTriangle.end());
    
    return amax_max - amax_min;
}

} // namespace art
