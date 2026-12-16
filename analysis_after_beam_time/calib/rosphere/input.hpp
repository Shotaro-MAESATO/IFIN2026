#pragma once
#include <TFile.h>
#include <TH1D.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <array>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>

namespace rosphere_cal {
namespace fs = std::filesystem;
constexpr int count = 25;
constexpr int unused = 10; // C1 is the target ladder.
using Spectra = std::array<std::unique_ptr<TH1D>, count>;

inline std::string detectorName(int id)
{
    const char* groups[] = {"A", "B", "C", "-B", "-A"};
    return std::string(groups[id / 5]) + std::to_string(id % 5 + 1);
}

inline Spectra makeSpectra(std::string source, int bins, double upper)
{
    Spectra spectra;
    for (int id = 0; id < count; ++id) {
        const auto name = source + "_" + detectorName(id);
        spectra[id] = std::make_unique<TH1D>(name.c_str(), (name + ";ADC;Counts").c_str(), bins, 0, upper);
        spectra[id]->SetDirectory(nullptr);
    }
    return spectra;
}

inline Spectra readRun(const fs::path& directory, int run)
{
    const auto name = std::string(Form("run%04d", run));
    const auto path = directory / (name + ".root");
    TFile file(path.c_str());
    auto* tree = file.Get<TTree>("tree");
    if (!tree || !tree->GetBranch("id_labr") || !tree->GetBranch("adc_labr"))
        throw std::runtime_error("Need tree with id_labr and adc_labr in " + path.string());
    auto spectra = makeSpectra(name, 1800, 1800);
    TTreeReader reader(tree);
    TTreeReaderArray<int> ids(reader, "id_labr");
    TTreeReaderArray<unsigned short> adc(reader, "adc_labr");
    Long64_t entries = 0;
    while (reader.Next()) {
        if (ids.GetSize() != adc.GetSize()) throw std::runtime_error("Inconsistent LaBr hit vectors");
        for (size_t i = 0; i < ids.GetSize(); ++i)
            spectra.at(ids[i])->Fill(adc[i]);
        ++entries;
    }
    if (!entries || entries != tree->GetEntries()) throw std::runtime_error("Incomplete read of " + name);
    return spectra;
}

inline Spectra readSource(const fs::path& directory)
{
    auto spectra = makeSpectra("PoBeNi", 1000, 16000);
    int files = 0;
    for (const auto& entry : fs::directory_iterator(directory)) {
        if (entry.path().extension() != ".root") continue;
        TFile file(entry.path().c_str());
        if (file.IsZombie()) throw std::runtime_error("Cannot open " + entry.path().string());
        for (int id = 0; id < count; ++id) {
            if (id == unused) continue;
            const auto name = detectorName(id);
            const auto base = "ROSPHERE/" + name.substr(0, name.size()-1) + "/adc/";
            auto* h = file.Get<TH1>((base + "labr_adc_" + name).c_str());
            if (!h) h = file.Get<TH1>((base + "cebr_adc_" + name).c_str());
            if (!h || h->GetNbinsX() != 1000 || h->GetXaxis()->GetXmin() != 0
                || h->GetXaxis()->GetXmax() != 16000 || !spectra[id]->Add(h))
                throw std::runtime_error("Invalid ADC spectrum for " + name + " in " + entry.path().string());
        }
        ++files;
    }
    if (!files) throw std::runtime_error("No Po-Be-Ni files in " + directory.string());
    return spectra;
}
} // namespace rosphere_cal
