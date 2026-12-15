#pragma once

#include "../../inc/detector_lookup.hpp"
#include "../../inc/detector_type.hpp"

#include <TFile.h>
#include <TTree.h>
#include <TChain.h>
#include <TLeaf.h>
#include <TH1D.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TSpectrum.h>
#include <TGraphErrors.h>
#include <TNamed.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

// ===================== User parameters =====================
namespace Fit3AlphaSettings {
    // Default peak-search interval for every module/channel, in ADC units.
    constexpr double searchMin = 250.;
    constexpr double searchMax = 4000.;
    constexpr double minimumJointPeakSignificance = 3.;
    constexpr double maximumSpacingMismatch = 0.25;
}
// ===========================================================

namespace Fit3AlphaSettings {

// Use the same three candidates as the independent fits. Keep the means ordered
// and allow broader peaks while fitting one common constant background.
inline bool fitJointTriplet(TH1D& histogram, const std::array<double,3>& seeds,
                            double expectedGapRatio, TF1& model)
{
    const double gap = std::min(seeds[1] - seeds[0], seeds[2] - seeds[1]);
    const double meanWindow = 0.36 * gap;
    const double maxSigma = 0.58 * gap;
    const double height = std::max(1., histogram.GetMaximum());
    const auto* axis = histogram.GetXaxis();
    model.SetRange(std::max(axis->GetBinLowEdge(axis->GetFirst()), seeds[0] - 0.8 * gap),
                   std::min(axis->GetBinUpEdge(axis->GetLast()), seeds[2] + 0.8 * gap));
    for (int peak = 0; peak < 3; ++peak) {
        const int base = 3 * peak;
        const double seed = seeds[peak];
        model.SetParameter(base, histogram.GetBinContent(histogram.FindBin(seed)));
        model.SetParLimits(base, 0., 10. * height);
        model.SetParameter(base + 1, seed);
        model.SetParLimits(base + 1, seed - meanWindow, seed + meanWindow);
        model.SetParameter(base + 2, 0.2 * gap);
        model.SetParLimits(base + 2, 0.6, maxSigma);
    }
    model.SetParameter(9, 0.1);
    model.SetParLimits(9, 0., height);
    auto result = histogram.Fit(&model, "QRSNL");
    if (int(result) != 0 || !result.Get() || !result->IsValid() || result->CovMatrixStatus() != 3)
        return false;

    for (int peak = 0; peak < 3; ++peak) {
        const int base = 3 * peak;
        const double amplitudeError = model.GetParError(base);
        const double center = model.GetParameter(base + 1);
        const double width = model.GetParameter(base + 2);
        if (!(amplitudeError > 0. && model.GetParameter(base) > minimumJointPeakSignificance * amplitudeError
              && std::abs(center - seeds[peak]) < 0.99 * meanWindow
              && model.GetParError(base + 1) > 0. && model.GetParError(base + 1) < meanWindow
              && width > 0.606 && width < 0.99 * maxSigma))
            return false;
    }
    const double gapRatio = (model.GetParameter(4) - model.GetParameter(1))
                          / (model.GetParameter(7) - model.GetParameter(4));
    return std::abs(gapRatio - expectedGapRatio) <= maximumSpacingMismatch;
}

} // namespace Fit3AlphaSettings

// Dominant alpha-line energies, in MeV: IAEA INDC(NDS)-0502.
// https://nds.iaea.org/publications/indc/indc-nds-0502.pdf

void fit3alpha(const char* inputFile = "",
               const char* inputTreeName = "tree", const char* outputFile = "",
               double searchMin = Fit3AlphaSettings::searchMin,
               double searchMax = Fit3AlphaSettings::searchMax,
               TTree* providedTree = nullptr,
               const char* parameterFileName = "calib_param.txt",
               const char* parameterDirectory = "") {
    namespace fs = std::filesystem;
    const auto macroDirectory = fs::absolute(__FILE__).parent_path();
    const auto analysisDirectory = macroDirectory.parent_path().parent_path();
    const auto logDirectory = macroDirectory / "log";
    const fs::path inputPath = *inputFile ? fs::path(inputFile)
        : analysisDirectory / "rootfile" / "run0017.root";
    // Store calibration tables under the source run, for both runNNNN and eventNNNN.
    std::string runName = inputPath.stem().string();
    if (runName.rfind("event", 0) == 0) {
        runName.replace(0, 5, "run");
    }
    const fs::path paramDirectory = *parameterDirectory ? fs::path(parameterDirectory)
        : macroDirectory / "param" / runName;
    const std::string outputStem = inputPath.stem().string() + "_fit3alpha";
    const fs::path outputPath = *outputFile ? fs::path(outputFile)
        : logDirectory / (outputStem + ".root");
    const auto textPath = (providedTree ? outputPath.parent_path() : logDirectory)
        / (outputPath.stem().string() + ".txt");
    const auto paramPath = paramDirectory / parameterFileName;
    const auto siliconParamPath = paramDirectory
        / (fs::path(parameterFileName).stem().string() + "_si.txt");
    fs::create_directories(logDirectory);
    fs::create_directories(paramDirectory);
    if (!outputPath.parent_path().empty()) fs::create_directories(outputPath.parent_path());
    for (const auto& path : {outputPath, textPath, paramPath, siliconParamPath}) {
        if (fs::exists(path)) {
            std::cerr << "Output already exists: " << path << '\n';
            return;
        }
    }
    std::unique_ptr<TFile> input;
    TTree* tree = providedTree;
    if (!tree) {
        input.reset(TFile::Open(inputPath.c_str(), "READ"));
        if (!input || input->IsZombie()) return;
        tree = input->Get<TTree>(inputTreeName);
    }
    if (!tree || tree->GetEntries() == 0 || tree->LoadTree(0) < 0) {
        std::cerr << "Input tree is missing or empty\n";
        return;
    }
    // The wave tree stores the hardware ADC in energy, not a calibrated energy.
    const char* adcName = std::string(tree->GetName()) == "wave" ? "energy"
        : (tree->GetBranch("adc") ? "adc" : "energy");
    for (auto name : {"module", "channel", adcName}) {
        auto* leaf = tree->GetLeaf(name);
        if (!leaf || leaf->GetLenStatic() != 1 || leaf->GetLeafCount()) {
            std::cerr << "Missing or non-scalar branch: " << name << '\n'; return;
        }
    }
    if (!(searchMax > searchMin)) return;
    const auto lut = ana::load_all_module_luts(analysisDirectory / "lut" / "modules.txt");
    tree->SetBranchStatus("*", 0);
    for (auto name : {"module", "channel", adcName}) tree->SetBranchStatus(name, 1);
    std::vector<ana::ModuleChannel> channels;
    if (providedTree) {
        for (const auto& [channel, address] : lut) {
            if (address.detector_type == static_cast<int>(ana::DetectorType::Silicon))
                channels.push_back(channel);
        }
    } else {
        for (int module = 0; module < 3; ++module)
            for (int channel = 0; channel < 32; ++channel)
                channels.emplace_back(module, channel);
    }
    if (channels.empty()) throw std::runtime_error("No silicon channels configured in LUT");
    auto isOhmic = [&](int module, int channel) {
        const auto address = ana::find_detector_address(lut, module, channel);
        return address && address->detector_type == static_cast<int>(ana::DetectorType::Silicon)
            && address->detector_seg == 5;
    };
    std::vector<std::unique_ptr<TH1D>> histograms;
    std::map<ana::ModuleChannel, std::size_t> histogramIndices;
    for (const auto& [module, channel] : channels) {
        const int binWidth = isOhmic(module, channel) ? 1 : 2;
        histogramIndices.emplace(ana::ModuleChannel{module, channel}, histograms.size());
        auto histogram = std::make_unique<TH1D>(Form("energy_m%d_ch%02d", module, channel),
            Form("Module %d Channel %d;ADC;Counts / %d ADC", module, channel, binWidth),
            65536 / binWidth, 0, 65536);
        histogram->SetDirectory(nullptr);
        histograms.push_back(std::move(histogram));
    }
    for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
        if (tree->GetEntry(entry) <= 0) throw std::runtime_error("Cannot read calibration input entry");
        const int module = tree->GetLeaf("module")->GetValue();
        const int channel = tree->GetLeaf("channel")->GetValue();
        const auto found = histogramIndices.find({module, channel});
        if (found != histogramIndices.end())
            histograms[found->second]->Fill(tree->GetLeaf(adcName)->GetValue());
    }
    std::unique_ptr<TFile> output(TFile::Open(outputPath.c_str(),"CREATE"));
    if (!output || output->IsZombie()) return;
    std::ofstream dump(textPath);
    if (!dump) { std::cerr << "Cannot create text dump\n"; return; }
    std::ofstream parameters(paramPath);
    if (!parameters) { std::cerr << "Cannot create calibration parameter file\n"; return; }
    parameters << "# Source run: " << runName << "; tree: " << inputTreeName << "; ADC branch: " << adcName << '\n'
               << "# Energy_MeV = offset_MeV + slope_MeV_per_ADC * ADC\n"
               << "# status: 0 OK, 1 low statistics, 2 no triplet, 3 peak fit failed, 4 calibration failed\n"
               << "# Failed channels have nan coefficients.\n"
               << "module\tchannel\tstatus\toffset_MeV\tslope_MeV_per_ADC\n"
               << std::setprecision(std::numeric_limits<double>::max_digits10);
    std::ofstream siliconParameters(siliconParamPath);
    if (!siliconParameters) { std::cerr << "Cannot create silicon calibration table\n"; return; }
    siliconParameters << "# Energy_MeV = offset_MeV + slope_MeV_per_ADC * ADC\n"
                      << "# Status codes are the same as in calib_param.txt.\n"
                      << "si_seg\tsi_ch\tstatus\toffset_MeV\tslope_MeV_per_ADC\n"
                      << std::setprecision(std::numeric_limits<double>::max_digits10);
    struct ChannelCalibration {
        int status;
        double offset;
        double slope;
    };
    std::map<std::pair<int, int>, ChannelCalibration> siliconCalibrations;
    dump << "# Input: " << inputPath << ", tree: " << inputTreeName << '\n'
         << "# Peak search interval [ADC]: " << searchMin << " to " << searchMax << '\n'
         << "# Gaussian peak fits; resolution_adc_pct = 100 * FWHM_ADC / mean_ADC\n"
         << "# Calibrated resolution uses mean_MeV = offset + slope * mean_ADC.\n"
         << "# channel_status: 0 OK, 1 low statistics, 2 no triplet, 3 peak fit failed, 4 calibration failed\n"
         << "# peak_fit_status: 0 OK, -1 not attempted, 100 quality check failed, other ROOT fit status\n"
         << "# Energies: Pu239=5.15659 Am241=5.48556 Cm244=5.80477 MeV\n"
         << "# Reference: https://nds.iaea.org/publications/indc/indc-nds-0502.pdf\n"
         << "module\tchannel\tisotope\tentries\tchannel_status\tpeak_fit_status\tmean_ADC\tmean_error_ADC\tFWHM_ADC\tFWHM_error_ADC\tresolution_adc_pct\tmean_MeV\tFWHM_MeV\tresolution_energy_pct\tfit_method\n";
    if (auto* chain = dynamic_cast<TChain*>(tree)) {
        TIter next(chain->GetListOfFiles());
        while (auto* file = next()) dump << "# Input file: " << file->GetTitle() << '\n';
    }
    dump << std::setprecision(10);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    int module, channel, status, peakStatus[3];
    double entries, mean[3], meanError[3], sigma[3], fwhm[3], fwhmError[3], resolution[3];
    double slope, offset;
    const double referenceEnergy[3] = {5.15659,5.48556,5.80477};
    const char* isotope[3] = {"Pu239","Am241","Cm244"};
    TTree results("tree","Triple-alpha calibration; status: 0 OK, 1 low statistics, 2 no triplet, 3 peak fit failed, 4 calibration failed");
    results.Branch("module",&module,"module/I"); results.Branch("channel",&channel,"channel/I");
    results.Branch("status",&status,"status/I"); results.Branch("entries",&entries,"entries/D");
    results.Branch("peak_status",peakStatus,"peak_status[3]/I");
    results.Branch("mean",mean,"mean[3]/D"); results.Branch("mean_error",meanError,"mean_error[3]/D");
    results.Branch("sigma",sigma,"sigma[3]/D"); results.Branch("fwhm",fwhm,"fwhm[3]/D");
    results.Branch("fwhm_error",fwhmError,"fwhm_error[3]/D");
    results.Branch("resolution_adc_pct",resolution,"resolution_adc_pct[3]/D");
    results.Branch("slope",&slope,"slope/D"); results.Branch("offset",&offset,"offset/D");
    // Method describes the peak fit used, independently of the final linear calibration.
    int fitMethod;
    results.Branch("fit_method", &fitMethod, "fit_method/I");
    TNamed("fit_method_codes", "0 not attempted, 1 independent, 2 joint, 3 joint failed").Write();
    int successful = 0;
    for (std::size_t index = 0; index < channels.size(); ++index) {
        module = channels[index].first; channel = channels[index].second; status=0; slope=offset=nan;
        fitMethod = 0;
        auto& histogram = *histograms[index]; entries=histogram.GetEntries();
        for(int peak=0;peak<3;++peak) {
            mean[peak]=meanError[peak]=sigma[peak]=fwhm[peak]=fwhmError[peak]=resolution[peak]=nan;
            peakStatus[peak]=-1;
        }
        histogram.GetXaxis()->SetRangeUser(searchMin,searchMax);
        const bool lowRange = isOhmic(module, channel);
        TSpectrum spectrum(24);
        int count=0;
        if(entries<60) status=1;
        else count=spectrum.Search(&histogram,lowRange ? 1.5 : 3.,"goff",0.12);
        std::vector<double> candidates;
        for(int peak=0;peak<count;++peak) candidates.push_back(spectrum.GetPositionX()[peak]);
        std::sort(candidates.begin(),candidates.end());
        std::array<double,3> seeds{};
        double bestScore=1.e99;
        // Require the approximately equal alpha-energy spacings; prefer populated peaks.
        for(size_t a=0;a<candidates.size();++a) for(size_t b=a+1;b<candidates.size();++b)
            for(size_t c=b+1;c<candidates.size();++c) {
                double gap1=candidates[b]-candidates[a], gap2=candidates[c]-candidates[b];
                double mismatch=std::abs(gap1/gap2-(referenceEnergy[1]-referenceEnergy[0])/(referenceEnergy[2]-referenceEnergy[1]));
                if(gap1<(lowRange ? 10. : 16.) || gap2<(lowRange ? 10. : 16.) || mismatch>Fit3AlphaSettings::maximumSpacingMismatch) continue;
                double strength=0;
                for(double x:{candidates[a],candidates[b],candidates[c]}) strength+=histogram.GetBinContent(histogram.FindBin(x));
                double score=mismatch+2./std::max(1.,strength);
                if(score<bestScore) { bestScore=score; seeds={candidates[a],candidates[b],candidates[c]}; }
            }
        if(status==0 && bestScore==1.e99) status=2;
        if(status==0) {
            fitMethod = 1;
            auto savePeak = [&](int peak, const TF1& fit, int base) {
                peakStatus[peak] = 0;
                mean[peak] = fit.GetParameter(base + 1);
                meanError[peak] = fit.GetParError(base + 1);
                sigma[peak] = fit.GetParameter(base + 2);
                fwhm[peak] = 2.354820045 * sigma[peak];
                fwhmError[peak] = 2.354820045 * fit.GetParError(base + 2);
                resolution[peak] = 100. * fwhm[peak] / mean[peak];
            };
            std::array<std::unique_ptr<TF1>,3> curves;
            double halfWidth=(lowRange ? 0.45 : 0.32)*std::min(seeds[1]-seeds[0],seeds[2]-seeds[1]);
            const double sigmaMaximum = halfWidth * (lowRange ? 0.8 : 0.5);
            for(int peak=0;peak<3;++peak) {
                TF1 fit(Form("fit_%s_m%d_ch%02d",isotope[peak],module,channel),"gaus(0)+pol0(3)",seeds[peak]-halfWidth,seeds[peak]+halfWidth);
                fit.SetParameters(histogram.GetBinContent(histogram.FindBin(seeds[peak])),seeds[peak],halfWidth/4.,0.1);
                fit.SetParLimits(0,0,std::max(10.,10.*histogram.GetMaximum())); fit.SetParLimits(1,seeds[peak]-halfWidth/2.,seeds[peak]+halfWidth/2.);
                fit.SetParLimits(2,0.6,sigmaMaximum); fit.SetParLimits(3,0,std::max(2.,histogram.GetMaximum()));
                auto fitResult=histogram.Fit(&fit,"QRSNL");
                peakStatus[peak]=int(fitResult);
                if(int(fitResult)!=0 || !fitResult.Get() || !fitResult->IsValid() || fitResult->CovMatrixStatus()<2
                   || fit.GetParameter(2)>=0.99*sigmaMaximum || fit.GetParameter(2)<=0.606) {
                    if(peakStatus[peak]==0) peakStatus[peak]=100;
                    status=3; continue;
                }
                fit.SetLineColor(peak+2);
                curves[peak].reset(static_cast<TF1*>(fit.Clone()));
                savePeak(peak, fit, 0);
            }
            if (status == 3) {
                TF1 joint(Form("triplet_m%d_ch%02d", module, channel),
                          "gaus(0)+gaus(3)+gaus(6)+pol0(9)", searchMin, searchMax);
                const double ratio = (referenceEnergy[1] - referenceEnergy[0])
                                   / (referenceEnergy[2] - referenceEnergy[1]);
                if (Fit3AlphaSettings::fitJointTriplet(histogram, seeds, ratio, joint)) {
                    for (int peak = 0; peak < 3; ++peak)
                        savePeak(peak, joint, 3 * peak);
                    histogram.GetListOfFunctions()->Add(joint.Clone());
                    fitMethod = 2;
                    status = 0;
                } else {
                    fitMethod = 3;
                }
            }
            if (fitMethod != 2) {
                for (auto& curve : curves)
                    if (curve) histogram.GetListOfFunctions()->Add(curve.release());
            }
        }
        output->cd();
        auto* directory=output->GetDirectory(Form("module_%d",module));
        if(!directory) directory=output->mkdir(Form("module_%d",module));
        directory->cd();
        if(status==0) {
            TGraphErrors calibration(3,mean,referenceEnergy,meanError,nullptr);
            calibration.SetName(Form("calibration_ch%02d",channel));
            calibration.SetTitle("Energy calibration;Peak centroid [ADC];Energy [MeV]");
            TF1 linear("linear_calibration","pol1",mean[0],mean[2]);
            linear.SetParameters(referenceEnergy[0]-(referenceEnergy[2]-referenceEnergy[0])/(mean[2]-mean[0])*mean[0],
                                     (referenceEnergy[2]-referenceEnergy[0])/(mean[2]-mean[0]));
            auto fitResult=calibration.Fit(&linear,"QRS");
            if(int(fitResult)==0 && fitResult.Get() && fitResult->IsValid() && linear.GetParameter(1)>0) {
                offset=linear.GetParameter(0); slope=linear.GetParameter(1); ++successful;
            } else status=4;
            calibration.Write();
        }
        // Persist a useful initial view while retaining every original bin.
        if (bestScore < 1.e99) {
            const double margin = 0.6 * std::max(seeds[1]-seeds[0],seeds[2]-seeds[1]);
            histogram.GetXaxis()->SetRangeUser(std::max(0.,seeds[0]-margin),
                                               std::min(65536.,seeds[2]+margin));
        } else {
            // Use central occupied quantiles when no triplet was identified.
            double probabilities[2] = {0.02,0.98}, quantiles[2] = {searchMin,searchMax};
            if (histogram.Integral() > 0) {
                histogram.GetQuantiles(2,quantiles,probabilities);
                const double margin = std::max(10.,0.15*(quantiles[1]-quantiles[0]));
                histogram.GetXaxis()->SetRangeUser(std::max(searchMin,quantiles[0]-margin),
                                                   std::min(searchMax,quantiles[1]+margin));
            }
        }
        histogram.Write();
        const char* methodNames[] = {"none", "independent", "joint", "joint_failed"};
        for(int peak=0;peak<3;++peak) {
            const double energyMean=offset+slope*mean[peak], energyFwhm=slope*fwhm[peak];
            dump << module << '\t' << channel << '\t' << isotope[peak] << '\t' << entries << '\t' << status << '\t' << peakStatus[peak]
                 << '\t' << mean[peak] << '\t' << meanError[peak] << '\t' << fwhm[peak] << '\t' << fwhmError[peak]
                 << '\t' << resolution[peak] << '\t' << energyMean << '\t' << energyFwhm << '\t' << 100.*energyFwhm/energyMean << '\t' << methodNames[fitMethod] << '\n';
        }
        parameters << module << '\t' << channel << '\t' << status
                   << '\t' << offset << '\t' << slope << '\n';
        const auto address = ana::find_detector_address(lut, module, channel);
        if (address && address->detector_type == static_cast<int>(ana::DetectorType::Silicon)) {
            if (!siliconCalibrations.emplace(std::make_pair(address->detector_seg, address->detector_ch),
                                             ChannelCalibration{status, offset, slope}).second) {
                throw std::runtime_error("Duplicate silicon address in LUT");
            }
        }
        results.Fill();
    }
    output->cd(); results.Write();
    TNamed("calibration_formula","Energy_MeV = offset + slope * ADC; Gaussian FWHM = 2.354820045 * sigma").Write();
    TNamed("energy_reference","https://nds.iaea.org/publications/indc/indc-nds-0502.pdf; Pu239 5.15659, Am241 5.48556, Cm244 5.80477 MeV").Write();
    for (const auto& [address, calibration] : siliconCalibrations) {
        siliconParameters << address.first << '\t' << address.second << '\t' << calibration.status
                          << '\t' << calibration.offset << '\t' << calibration.slope << '\n';
    }
    siliconParameters.close();
    dump << "# Calibrated " << successful << "/" << channels.size() << " channels\n";
    dump.close();
    parameters.close();
    output->Close();
    if (!dump || !parameters || !siliconParameters || output->TestBit(TFile::kWriteError)) {
        std::cerr << "Failed to finish writing calibration results\n";
        return;
    }
    std::cout << "Calibrated " << successful << "/" << channels.size() << " channels\nROOT: " << outputPath
              << "\nLog: " << textPath << "\nParameters: " << paramPath << "\nSilicon parameters: " << siliconParamPath << '\n';
}
