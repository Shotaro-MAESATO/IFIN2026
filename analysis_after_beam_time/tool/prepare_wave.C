#include "../inc/wave_splits.hpp"

#include <TEnv.h>
#include <TFileMerger.h>
#include <TTree.h>

#include <iostream>
#include <stdexcept>
#include <vector>

// Snapshot the completed splits before merging so one event can span two files.
void prepare_wave(int run, const char* output, unsigned max_files = 0)
{
    gEnv->SetValue("TFile.Recover", 0);
    std::vector<std::filesystem::path> inputs;
    Long64_t entries = 0;
    for (const auto& [key, path] : ana::find_splits(ana::default_wave_directory())) {
        if (key.first != run) continue;
        auto file = ana::open_completed(path);
        if (!file) {
            std::cerr << "Skipping incomplete or unreadable split: " << path << '\n';
            continue;
        }
        auto* tree = file->Get<TTree>("wave");
        if (!tree) throw std::runtime_error("Missing wave tree: " + path.string());
        entries += tree->GetEntries();
        inputs.push_back(path);
        std::cout << "Selected split " << key.second << ": " << path << '\n';
        if (max_files && inputs.size() == max_files) break;
    }
    if (inputs.empty()) throw std::runtime_error("No completed wave splits for run " + std::to_string(run));
    std::cout << "Analyzing " << inputs.size() << " splits, " << entries << " entries\n";
    {
        TFileMerger merger(false);
        if (!merger.OutputFile(output, "CREATE")) throw std::runtime_error("Cannot create wave snapshot");
        merger.AddObjectNames("wave");
        for (const auto& path : inputs) {
            if (!merger.AddFile(path.c_str())) throw std::runtime_error("Cannot add " + path.string());
        }
        if (!merger.PartialMerge(TFileMerger::kAll | TFileMerger::kOnlyListed)) {
            throw std::runtime_error("Cannot merge wave trees");
        }
    }
    TFile snapshot(output);
    auto* tree = snapshot.Get<TTree>("wave");
    if (!tree || tree->GetEntries() != entries) throw std::runtime_error("Incomplete wave snapshot");
}
