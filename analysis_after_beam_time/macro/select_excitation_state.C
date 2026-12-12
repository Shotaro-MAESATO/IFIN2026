// From the analysis directory: .x macro/select_excitation_state.C("rootfile/event0307.root","4p44")
// Select events using the particle flags already stored by main.
#include <TFile.h>
#include <TH1.h>
#include <TKey.h>
#include <TNamed.h>
#include <TTree.h>
#include <TUUID.h>

#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

void select_excitation_state(const char* event_file, std::string state = "4p44")
{
    namespace fs = std::filesystem;
    if (state != "gs" && state != "4p44" && state != "7p65" && state != "9p65")
        throw std::invalid_argument("State must be gs, 4p44, 7p65 or 9p65");

    const fs::path path(event_file);
    TFile input(event_file, "READ");
    auto* tree = input.Get<TTree>("tree");
    const std::string flag_name = "kinema_gate_" + state + "_si";
    std::vector<bool>* flags = nullptr;
    auto* flag_branch = tree ? tree->GetBranch(flag_name.c_str()) : nullptr;
    if (!flag_branch || tree->SetBranchAddress(flag_name.c_str(), &flags) < 0)
        throw std::runtime_error("Missing or incompatible particle flag: " + flag_name);
    if (tree->GetBranch("source_entry") || tree->GetBranch("selected_particle_indices"))
        throw std::runtime_error("Use the full built-event tree as input");

    const fs::path destination = path.parent_path() / (path.stem().string() + "_" + state + ".root");
    if (fs::exists(destination)) throw std::runtime_error("Output already exists: " + destination.string());
    const fs::path temporary = destination.string() + "." + TUUID().AsString() + ".tmp";
    Long64_t kept = 0;
    try {
        TFile output(temporary.c_str(), "CREATE");
        if (output.IsZombie()) throw std::runtime_error("Cannot create output file");
        Long64_t source_entry = 0;
        std::vector<int> selected;
        auto* result = tree->CloneTree(0);
        result->Branch("source_entry", &source_entry);
        result->Branch("selected_particle_indices", &selected);
        for (; source_entry < tree->GetEntries(); ++source_entry) {
            if (flag_branch->GetEntry(source_entry) <= 0) throw std::runtime_error("Cannot read particle flags");
            selected.clear();
            for (size_t i = 0; i < flags->size(); ++i)
                if ((*flags)[i]) selected.push_back(static_cast<int>(i));
            if (selected.empty()) continue;
            if (tree->GetEntry(source_entry) <= 0 || result->Fill() < 0)
                throw std::runtime_error("Cannot copy event");
            ++kept;
        }
        if (result->Write("", TObject::kOverwrite) <= 0) throw std::runtime_error("Cannot write tree");

        // Preserve the full-run normalization and the analyzer's top-level parameter objects.
        if (auto* current = input.Get<TH1>("beam/h_current")) {
            auto* beam = output.mkdir("beam");
            if (!beam || beam->WriteTObject(current) <= 0) throw std::runtime_error("Cannot copy beam monitor");
        }
        for (auto* object : *input.GetListOfKeys()) {
            auto* key = static_cast<TKey*>(object);
            const std::string type = key->GetClassName();
            if (type != "TNamed" && type.find("TParameter<") != 0) continue;
            std::unique_ptr<TObject> setting(key->ReadObj());
            if (!setting || output.WriteTObject(setting.get()) <= 0) throw std::runtime_error("Cannot copy setting");
        }
        TNamed source("source_event_file", fs::absolute(path).c_str());
        TNamed gate("selected_particle_gate", flag_name.c_str());
        if (output.WriteTObject(&source) <= 0 || output.WriteTObject(&gate) <= 0)
            throw std::runtime_error("Cannot write selection metadata");
        output.Close();
        if (output.TestBit(TFile::kWriteError)) throw std::runtime_error("Write error");
        fs::create_hard_link(temporary, destination);
    } catch (...) {
        std::error_code ignored;
        fs::remove(temporary, ignored);
        throw;
    }
    fs::remove(temporary);
    std::cout << kept << " selected events in " << destination << '\n';
}
