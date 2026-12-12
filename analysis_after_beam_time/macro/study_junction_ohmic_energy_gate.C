// Run from analysis_after_beam_time with ROOT ACLiC.
// This diagnostic does not change reconstruction gates or stored energies.
#include "../silicon_reconstruction.hpp"
#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPaveText.h>
#include <TTree.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <limits>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

namespace jo_gate_study {
constexpr int pair_count = 4 * 16 * 4;
constexpr int energy_bins = 25;
constexpr int difference_bins = 400;
constexpr double minimum_fit_entries = 200;
struct Spectra {
    std::array<std::unique_ptr<TH2D>, 3> samples; // Training prompt, validation prompt, validation time sideband.
};
struct Model {
    bool valid = false;
    double mean = 0;
    double sigma = 0;
};
struct Counts {
    double prompt = 0, sideband = 0;
    double prompt_covered = 0, sideband_covered = 0;
    double prompt_old = 0, sideband_old = 0;
    double prompt_center90 = 0, sideband_center90 = 0;
    double prompt_three = 0, sideband_three = 0;
    double prompt_four = 0, sideband_four = 0;
};
}

// Publish a validated fit table together with the exact ADC calibration identity.
void publish_junction_ohmic_energy_model(const char* fit_table, const char* calibration_path,
                                       const char* destination)
{
    std::ifstream calibration(calibration_path, std::ios::binary);
    if (!calibration) throw std::runtime_error("Cannot read calibration for model publication");
    std::uint64_t hash = 14695981039346656037ULL;
    for (char byte; calibration.get(byte);) {
        hash ^= static_cast<unsigned char>(byte);
        hash *= 1099511628211ULL;
    }
    std::ifstream source(fit_table);
    if (!source) throw std::runtime_error("Missing fitted model table");
    const auto directory=std::filesystem::path(destination).parent_path();
    if (!directory.empty()) std::filesystem::create_directories(directory);
    std::ofstream output(destination);
    if (!output) throw std::runtime_error("Cannot publish fitted model table");
    output << "# calibration_fnv1a64 " << std::hex << hash << std::dec << '\n'
           << "# calibration_file " << calibration_path << '\n'
           << "# source_fit_table " << fit_table << '\n'
           << "# J1-O1, valid CFD, 1 MeV mean-energy bins; residual EJ-EO in MeV.\n"
           << "# Missing models, missing CFD and unsupported domains use the legacy gate.\n"
           << source.rdbuf();
    if (!output) throw std::runtime_error("Failed to publish fitted model table");
}

void study_junction_ohmic_energy_gate(
    const char* input_path = "../analysis/rootfile/event0307.root",
    const char* calibration_path = "", const char* output_label = "event0307",
    const char* published_model_path = "")
{
    using namespace jo_gate_study;
    // An empty calibration path preserves energy_hard; otherwise recompute from the stored ADC.
    std::map<std::pair<int,int>,std::pair<double,double>> coefficients;
    const bool recalibrate = calibration_path && *calibration_path;
    if (recalibrate) {
        std::ifstream table(calibration_path);
        if (!table) throw std::runtime_error("Missing requested calibration table");
        for (std::string line;std::getline(table,line);) {
            if (line.empty() || line[0]=='#' || line.rfind("module",0)==0) continue;
            int module,channel,status;
            std::string offset,slope;
            std::istringstream row(line);
            if (!(row>>module>>channel>>status>>offset>>slope)) throw std::runtime_error("Invalid calibration row");
            if (status==0) coefficients[{module,channel}]={std::stod(offset),std::stod(slope)};
        }
    }
    TFile input(input_path);
    auto* tree = input.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Missing input tree");
    std::vector<int> *segments = nullptr, *channels = nullptr;
    std::vector<double> *energies = nullptr, *timestamps = nullptr, *timings = nullptr;
    std::vector<int> *modules = nullptr, *input_channels = nullptr;
    std::vector<UShort_t>* adc = nullptr;
    tree->SetBranchStatus("*", false);
    auto bind = [&](const char* name, auto* address) {
        if (!tree->GetBranch(name)) throw std::runtime_error(name);
        tree->SetBranchStatus(name, true);
        tree->SetBranchAddress(name, address);
    };
    bind("seg_si", &segments);
    bind("ch_si", &channels);
    bind("energy_hard", &energies);
    bind("ts_corr_ns_si", &timestamps);
    bind("timing_ns_si", &timings);
    if (recalibrate) {
        bind("module_si", &modules);
        bind("channel_si", &input_channels);
        bind("adc_hard", &adc);
    }
    std::array<Spectra, pair_count> spectra;
    for (int pair = 0; pair < pair_count; ++pair) {
        for (int sample = 0; sample < 3; ++sample) {
            spectra[pair].samples[sample] = std::make_unique<TH2D>(
                Form("h_pair%d_sample%d", pair, sample),
                "J1 O1;(E_{J}+E_{O})/2 [MeV];E_{J}-E_{O} [MeV]",
                energy_bins, 0, 25, difference_bins, -1, 1);
            spectra[pair].samples[sample]->SetDirectory(nullptr);
        }
    }
    // Use timestamp-only pairs in a separate count: sideband exposure differs by 1 ns.
    std::array<Counts, 4> counts;
    std::array<double, 4> timestamp_only{};
    const auto entries = tree->GetEntries();
    for (Long64_t entry = 0; entry < entries; ++entry) {
        if (entry % 10000000 == 0) std::cout << "Reading " << entry << '/' << entries << std::endl;
        if (tree->GetEntry(entry) <= 0) throw std::runtime_error("Read failure");
        const auto size = segments->size();
        if (recalibrate) {
            if (modules->size()!=size || input_channels->size()!=size || adc->size()!=size)
                throw std::runtime_error("Calibration branch size mismatch");
            for (std::size_t hit=0;hit<size;++hit) {
                const auto found=coefficients.find({modules->at(hit),input_channels->at(hit)});
                energies->at(hit)=found==coefficients.end() ? std::numeric_limits<double>::quiet_NaN()
                    : found->second.first+found->second.second*adc->at(hit);
            }
        }
        if (size != 2) continue; // Exactly one observed strip on each face globally.
        if (channels->size() != size || energies->size() != size
            || timestamps->size() != size || timings->size() != size)
            throw std::runtime_error("Inconsistent hit vector sizes");
        int j = -1, o = -1;
        bool valid = true;
        for (int hit = 0; hit < 2; ++hit) {
            const int segment = segments->at(hit);
            const int channel = channels->at(hit);
            if (segment < 1 || segment > 5 || channel < 0 || channel >= 16
                || !std::isfinite(energies->at(hit)) || energies->at(hit) <= 0
                || !std::isfinite(timestamps->at(hit))) valid = false;
            if (segment == 5) o = hit;
            else j = hit;
        }
        if (!valid || j < 0 || o < 0) continue;
        const int segment = segments->at(j) - 1;
        if (channels->at(o) / 4 != segment) continue;
        const bool fine = std::isfinite(timings->at(j)) && timings->at(j) >= 0
                       && std::isfinite(timings->at(o)) && timings->at(o) >= 0;
        const double dt = timestamps->at(j) - timestamps->at(o)
                        + (fine ? timings->at(j) - timings->at(o) : 0);
        const bool prompt = fine ? ana::si_reco::cfd_time_ns.contains(dt)
                                 : ana::si_reco::timestamp_ns.contains(dt);
        const bool sideband = std::abs(dt) >= 30 && std::abs(dt) < 60;
        if (!prompt && !sideband) continue;
        // Evaluate using only valid CFD pairs, keeping a single known timing exposure.
        if (!fine) {
            if (entry % 2 && prompt) ++timestamp_only[segment];
            continue;
        }
        const int sample = entry % 2 == 0 ? 0 : (prompt ? 1 : 2);
        if (sample == 0 && !prompt) continue;
        const double energy = (energies->at(j) + energies->at(o)) / 2;
        const double difference = energies->at(j) - energies->at(o);
        const int pair = (segment * 16 + channels->at(j)) * 4 + channels->at(o) % 4;
        spectra[pair].samples[sample]->Fill(energy, difference);
        if (sample == 1) ++counts[segment].prompt;
        if (sample == 2) ++counts[segment].sideband;
    }
    TFile output(Form("rootfile/%s_energy_gate_study.root", output_label), "RECREATE");
    std::ofstream models(Form("rootfile/%s_energy_gate_models.tsv", output_label));
    models << "segment\tjunction_ch\tohmic_ch\tenergy_low_MeV\tenergy_high_MeV\ttrain_entries\tvalid\tmean_MeV\tsigma_MeV\tchi2\tndf\n";
    std::array<std::unique_ptr<TH1D>, 4> raw, corrected, standardized;
    std::array<std::unique_ptr<TH2D>, 4> center_map, width_map, map_weights;
    for (int s = 0; s < 4; ++s) {
        raw[s] = std::make_unique<TH1D>(Form("h_raw_seg%d", s+1), "Prompt validation;E_{J}-E_{O} [MeV];Counts / 5 keV", 400, -1, 1);
        corrected[s] = std::make_unique<TH1D>(Form("h_centered_seg%d", s+1), "Prompt validation;(E_{J}-E_{O})-#mu [MeV];Counts / 5 keV", 400, -1, 1);
        standardized[s] = std::make_unique<TH1D>(Form("h_z_seg%d", s+1), "Prompt validation;[(E_{J}-E_{O})-#mu]/#sigma;Counts", 240, -12, 12);
        center_map[s] = std::make_unique<TH2D>(Form("h_center_seg%d",s+1), "Peak center (Ohmic-weighted);Junction channel;(E_{J}+E_{O})/2 [MeV];Mean [keV]",16,-.5,15.5,25,0,25);
        width_map[s] = std::make_unique<TH2D>(Form("h_width_seg%d",s+1), "Peak width (Ohmic-weighted);Junction channel;(E_{J}+E_{O})/2 [MeV];Sigma [keV]",16,-.5,15.5,25,0,25);
        map_weights[s] = std::make_unique<TH2D>(Form("h_weights_seg%d",s+1), "",16,-.5,15.5,25,0,25);
    }
    for (int pair = 0; pair < pair_count; ++pair) {
        const int segment = pair / 64;
        const int jch = pair / 4 % 16;
        const int och = segment * 4 + pair % 4;
        for (int energy_bin = 1; energy_bin <= energy_bins; ++energy_bin) {
            auto projection = std::unique_ptr<TH1D>(spectra[pair].samples[0]->ProjectionY("h_fit_projection", energy_bin, energy_bin));
            projection->SetDirectory(nullptr);
            Model model;
            double chi2 = 0;
            int ndf = 0;
            const double training_entries = projection->Integral();
            if (training_entries >= minimum_fit_entries) {
                projection->GetXaxis()->SetRangeUser(-.6,.6);
                const double peak = projection->GetBinCenter(projection->GetMaximumBin());
                TF1 fit("f_peak", "gaus(0)+[3]", peak-.25, peak+.25);
                fit.SetParameters(projection->GetMaximum(),peak,.08,0);
                fit.SetParLimits(0,0,projection->GetMaximum()*5);
                fit.SetParLimits(1,peak-.15,peak+.15);
                fit.SetParLimits(2,.015,.25);
                fit.SetParLimits(3,0,projection->GetMaximum());
                auto result = projection->Fit(&fit,"SQNR");
                if (int(result)==0 && result->CovMatrixStatus() >= 2
                    && fit.GetParameter(0) > fit.GetParameter(3)
                    && fit.GetParameter(2) > .0151 && fit.GetParameter(2) < .249) {
                    model = {true,fit.GetParameter(1),fit.GetParameter(2)};
                }
                chi2 = fit.GetChisquare();
                ndf = fit.GetNDF();
            }
            models << segment+1 << '\t' << jch << '\t' << och << '\t' << energy_bin-1 << '\t' << energy_bin
                   << '\t' << training_entries << '\t' << model.valid << '\t' << model.mean << '\t' << model.sigma << '\t' << chi2 << '\t' << ndf << '\n';
            if (!model.valid) continue;
            center_map[segment]->Fill(jch,energy_bin-.5,training_entries*model.mean*1000);
            width_map[segment]->Fill(jch,energy_bin-.5,training_entries*model.sigma*1000);
            map_weights[segment]->Fill(jch,energy_bin-.5,training_entries);
            for (int sample = 1; sample <= 2; ++sample) {
                auto& hist = *spectra[pair].samples[sample];
                auto& count = counts[segment];
                const double covered = hist.Integral(energy_bin,energy_bin,1,difference_bins);
                (sample==1 ? count.prompt_covered : count.sideband_covered) += covered;
                for (int bin = 1; bin <= difference_bins; ++bin) {
                    const double weight = hist.GetBinContent(energy_bin,bin);
                    if (!weight) continue;
                    const double difference = hist.GetYaxis()->GetBinCenter(bin);
                    const double z = (difference-model.mean)/model.sigma;
                    if (ana::si_reco::single_energy_mev.contains(difference))
                        (sample==1 ? count.prompt_old : count.sideband_old) += weight;
                    if (std::abs(difference-model.mean)<=.09)
                        (sample==1 ? count.prompt_center90 : count.sideband_center90) += weight;
                    if (std::abs(z)<=3) (sample==1 ? count.prompt_three : count.sideband_three) += weight;
                    if (std::abs(z)<=4) (sample==1 ? count.prompt_four : count.sideband_four) += weight;
                    if (sample==1) {
                        raw[segment]->Fill(difference,weight);
                        corrected[segment]->Fill(difference-model.mean,weight);
                        standardized[segment]->Fill(z,weight);
                    }
                }
            }
        }
        // Persist binned sufficient statistics to avoid reading the 44 GB input again.
        for (auto& sample : spectra[pair].samples) sample->Write();
    }
    std::ofstream summary(Form("rootfile/%s_energy_gate_summary.tsv", output_label));
    summary << "# CFD pairs only. Train: even source entries; validation: odd entries. No alpha/kinema cuts.\n"
            << "# Prompt dt [-13,9] ns; control 30<=abs(dt)<60 ns. Control is not an unbiased accidental estimate.\n"
            << "# Counts use 5 keV bin centers; energy support [0,25) MeV and residual [-1,1) MeV.\n"
            << "segment\tprompt_center90\tside_center90\tprompt_total\tprompt_model_covered\tprompt_old90\tprompt_3sigma\tprompt_4sigma\tside_total\tside_model_covered\tside_old90\tside_3sigma\tside_4sigma\ttimestamp_only_prompt_excluded\n";
    for (int s=0;s<4;++s) {
        auto& c=counts[s];
        summary << s+1 << '\t' << c.prompt_center90 << '\t' << c.sideband_center90 << '\t' << c.prompt << '\t' << c.prompt_covered << '\t' << c.prompt_old << '\t' << c.prompt_three << '\t' << c.prompt_four
                << '\t' << c.sideband << '\t' << c.sideband_covered << '\t' << c.sideband_old << '\t' << c.sideband_three << '\t' << c.sideband_four << '\t' << timestamp_only[s] << '\n';
        center_map[s]->Divide(map_weights[s].get());
        width_map[s]->Divide(map_weights[s].get());
        TCanvas canvas(Form("c_gate_study_seg%d",s+1),Form("Seg%d energy gate validation",s+1),1300,950);
        canvas.Divide(2,2);
        canvas.cd(1)->SetLeftMargin(.13);
        raw[s]->SetStats(false);
        corrected[s]->SetStats(false);
        raw[s]->SetLineColor(kBlue+1);
        corrected[s]->SetLineColor(kRed);
        raw[s]->GetXaxis()->SetRangeUser(-.6,.6);
        raw[s]->SetMaximum(1.15*std::max(raw[s]->GetMaximum(),corrected[s]->GetMaximum()));
        raw[s]->Draw("HIST");
        corrected[s]->Draw("HIST SAME");
        TLegend legend(.55,.75,.9,.9);
        legend.AddEntry(raw[s].get(),"Original difference","l");
        legend.AddEntry(corrected[s].get(),"After peak centering","l");
        legend.Draw();
        canvas.cd(2)->SetLogy();
        standardized[s]->SetStats(false);
        standardized[s]->SetMinimum(.5);
        standardized[s]->Draw("HIST");
        std::array<std::unique_ptr<TLine>,4> lines;
        int line_index=0;
        for(double x:{-4.,-3.,3.,4.}) {
            lines[line_index]=std::make_unique<TLine>(x,.5,x,standardized[s]->GetMaximum());
            lines[line_index]->SetLineColor(std::abs(x)==3?kRed:kBlue);
            lines[line_index]->SetLineStyle(2);
            lines[line_index++]->Draw();
        }
        for(int panel=0;panel<2;++panel) {
            canvas.cd(3+panel)->SetRightMargin(.17);
            auto* map=panel==0?center_map[s].get():width_map[s].get();
            map->SetStats(false);
            map->Draw("COLZ");
        }
        canvas.SaveAs(Form("output/figures/%s_energy_gate_study_seg%d.png",output_label,s+1));
        canvas.Write();
        raw[s]->Write();
        corrected[s]->Write();
        standardized[s]->Write();
        center_map[s]->Write();
        width_map[s]->Write();
    }
    models.close();
    if (published_model_path && *published_model_path) {
        if (!recalibrate) throw std::runtime_error("Publishing requires an explicit ADC calibration");
        publish_junction_ohmic_energy_model(Form("rootfile/%s_energy_gate_models.tsv", output_label),
                                            calibration_path, published_model_path);
    }
    std::cout << "Saved " << output_label << " energy-gate models, summary and four segment images" << std::endl;
}
