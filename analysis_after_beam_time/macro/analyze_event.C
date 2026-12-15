// From the analysis directory:
//   root -l 'macro/analyze_event.C("rootfile/event0001.root")'

#include <TFile.h>
#include <TInterpreter.h>
#include <TLeaf.h>
#include <TTree.h>

#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

void analyze_event(const char* path = "rootfile/event0001.root")
{
    // To read an optional branch, uncomment its declaration and its binding lines below.
    // Event trigger.
    // Int_t trigger_index = 0;

    // Silicon.
    Int_t event_size_si = 0;
    // std::vector<int> module_si;
    // std::vector<int> channel_si;
    std::vector<int> seg_si;
    std::vector<int> ch_si;
    // std::vector<double> ts_ns_si;
    // std::vector<double> ts_corr_ns_si;
    // std::vector<double> timing_ns_si;
    // std::vector<UShort_t> adc_hard;
    // std::vector<double> adc_fir;
    std::vector<double> energy_hard;
    // std::vector<std::vector<ULong64_t>> amax_hard;
    // std::vector<double> amax;
    // std::vector<bool> has_waveform_si; // Available even without --wave.
    // std::vector<std::vector<Short_t>> waveform;

    // Per-hit LUT flags use the same indices as ch_si.
    // std::vector<bool> adjacent_dead_si;
    // std::vector<bool> adjacent_noisy_si;
    // Built events only. A partial event can contain fully matched segments.
    // Int_t event_size_particle_si = 0;
    // Bool_t has_particle_si = false;
    // Bool_t partial_event_si = false;
    // Full assignment status: 0 unmatched or empty, 1 unique,
    // 2 ambiguous, 3 unsupported sharing, 4 busy, 5 invalid.
    // Int_t reco_status_si = -1;
    // One entry per accepted particle. Indices refer to seg_si/ch_si; -1 means no neighbor.
    // std::vector<bool> recovered_si; // Isolated pair in an unmatched segment.
    // std::vector<int> junction_index_si;
    // std::vector<int> junction_neighbor_index_si;
    // std::vector<int> ohmic_index_si;
    // Use the Ohmic energy for a merged Junction and the Junction sum otherwise.
    // std::vector<double> reco_energy_mev_si;
    // std::vector<int> ohmic_neighbor_index_si;
    // std::vector<int> reco_status_by_segment_si; // Segments 1-4; same codes as reco_status_si.
    // std::vector<bool> junction_merged_si;
    // std::vector<bool> ohmic_merged_si;
    // std::vector<bool> reco_energy_from_ohmic_si;
    // std::vector<double> junction_energy_mev_si;
    // std::vector<double> ohmic_energy_mev_si;
    // std::vector<double> theta_deg_si;
    // std::vector<double> phi_deg_si; // Target-centered RH azimuth in degrees; +X left, +Y up, +Z downstream.
    // std::vector<double> excitation_mev_si;
    // std::vector<bool> alpha_gate_si;
    // std::vector<bool> kinema_gate_gs_si;
    // std::vector<bool> kinema_gate_4p44_si;
    // std::vector<bool> kinema_gate_7p65_si;
    // std::vector<bool> kinema_gate_9p65_si;
    // Bool_t event_alpha_gate_si = false;
    // std::vector<bool> event_kinema_gate_si;
    // std::vector<double> reco_radius_mm_si;
    // std::vector<double> reco_phi_rad_si; // Detector-centered RH azimuth in radians.

    // LaBr.
    // Int_t event_size_labr = 0;
    // std::vector<int> module_labr;
    // std::vector<int> channel_labr;
    // std::vector<int> id_labr;
    // Segments: A=0, B=1, C=2, -B=3, -A=4. Channels: 1-5.
    // Flat ID = segment * 5 + channel - 1.
    // std::vector<int> seg_labr;
    // std::vector<int> ch_labr;
    // std::vector<double> ts_ns_labr;
    // std::vector<double> ts_corr_ns_labr;
    // std::vector<double> dt_ns_labr; // Detector timestamp minus same-module reference [ns].
    // std::vector<UShort_t> adc_labr;
    // std::vector<double> energy_labr;
    // std::vector<bool> bgo_coin_labr;

    // BGO.
    // Int_t event_size_bgo = 0;
    // std::vector<int> module_bgo;
    // std::vector<int> channel_bgo;
    // std::vector<int> id_bgo;
    // Segments: A=0, B=1, C=2, -B=3, -A=4. Channels: 1-5.
    // Flat ID = segment * 5 + channel - 1.
    // std::vector<int> seg_bgo;
    // std::vector<int> ch_bgo;
    // std::vector<double> ts_ns_bgo;
    // std::vector<double> ts_corr_ns_bgo;
    // std::vector<UShort_t> adc_bgo;
    // std::vector<double> energy_bgo;

    // Reference signals.
    // Bool_t ref_all1 = false;
    // Bool_t refall_labr = false;
    // std::unique_ptr<Bool_t[]> duplicate_ref;
    // std::unique_ptr<Int_t[]> channel_ref;
    // std::unique_ptr<Double_t[]> ts_ns_ref;
    // std::unique_ptr<Double_t[]> ts_corr_ns_ref;
    // std::unique_ptr<Double_t[]> timing_ns_ref;
    // std::vector<std::vector<Short_t>> waveform_ref;

    TFile input(path, "READ");
    if (input.IsZombie()) {
        throw std::runtime_error(std::string("Cannot open ") + path);
    }
    auto* tree = input.Get<TTree>("tree");
    if (!tree) {
        throw std::runtime_error(std::string("Missing tree in ") + path);
    }

    // Only the enabled branches are read by GetEntry.
    tree->SetBranchStatus("*", false);
    auto bind = [&](const char* name, auto* address) {
        tree->SetBranchStatus(name, true);
        if (tree->SetBranchAddress(name, address) < 0) {
            throw std::runtime_error(std::string("Cannot read branch ") + name);
        }
    };
    // Fixed-size reference arrays use the board count recorded in this file.
    auto board_count = [&](const char* name) {
        auto* leaf = tree->GetLeaf(name);
        if (!leaf || leaf->GetLenStatic() <= 0) {
            throw std::runtime_error(std::string("Missing reference array ") + name);
        }
        return leaf->GetLenStatic();
    };

    // Uncomment when reading waveform, waveform_ref or amax_hard in standalone ROOT.
    // gInterpreter->GenerateDictionary("vector<vector<short>>;vector<vector<unsigned long long>>", "vector");

    // Event trigger.
    // bind("trigger_index", &trigger_index);

    // Silicon.
    bind("event_size_si", &event_size_si);
    // auto* has_waveform_si_ptr = &has_waveform_si;
    // bind("has_waveform_si", &has_waveform_si_ptr);
    // bind("event_size_particle_si", &event_size_particle_si);
    // bind("has_particle_si", &has_particle_si);
    // bind("partial_event_si", &partial_event_si);
    // auto* recovered_si_ptr = &recovered_si;
    // bind("recovered_si", &recovered_si_ptr);
    // bind("reco_status_si", &reco_status_si);
    // auto* adjacent_dead_si_ptr = &adjacent_dead_si;
    // bind("adjacent_dead_si", &adjacent_dead_si_ptr);
    // auto* adjacent_noisy_si_ptr = &adjacent_noisy_si;
    // bind("adjacent_noisy_si", &adjacent_noisy_si_ptr);
    // auto* junction_index_si_ptr = &junction_index_si;
    // bind("junction_index_si", &junction_index_si_ptr);
    // auto* junction_neighbor_index_si_ptr = &junction_neighbor_index_si;
    // bind("junction_neighbor_index_si", &junction_neighbor_index_si_ptr);
    // auto* ohmic_index_si_ptr = &ohmic_index_si;
    // bind("ohmic_index_si", &ohmic_index_si_ptr);
    // bind("event_alpha_gate_si", &event_alpha_gate_si);
    // auto* junction_energy_mev_si_ptr = &junction_energy_mev_si;
    // bind("junction_energy_mev_si", &junction_energy_mev_si_ptr);
    // auto* ohmic_energy_mev_si_ptr = &ohmic_energy_mev_si;
    // bind("ohmic_energy_mev_si", &ohmic_energy_mev_si_ptr);
    // auto* theta_deg_si_ptr = &theta_deg_si;
    // bind("theta_deg_si", &theta_deg_si_ptr);
    // auto* phi_deg_si_ptr = &phi_deg_si;
    // bind("phi_deg_si", &phi_deg_si_ptr);
    // auto* excitation_mev_si_ptr = &excitation_mev_si;
    // bind("excitation_mev_si", &excitation_mev_si_ptr);
    // auto* alpha_gate_si_ptr = &alpha_gate_si;
    // bind("alpha_gate_si", &alpha_gate_si_ptr);
    // auto* kinema_gate_gs_si_ptr = &kinema_gate_gs_si;
    // bind("kinema_gate_gs_si", &kinema_gate_gs_si_ptr);
    // auto* kinema_gate_4p44_si_ptr = &kinema_gate_4p44_si;
    // bind("kinema_gate_4p44_si", &kinema_gate_4p44_si_ptr);
    // auto* kinema_gate_7p65_si_ptr = &kinema_gate_7p65_si;
    // bind("kinema_gate_7p65_si", &kinema_gate_7p65_si_ptr);
    // auto* kinema_gate_9p65_si_ptr = &kinema_gate_9p65_si;
    // bind("kinema_gate_9p65_si", &kinema_gate_9p65_si_ptr);
    // auto* event_kinema_gate_si_ptr = &event_kinema_gate_si;
    // bind("event_kinema_gate_si", &event_kinema_gate_si_ptr);
    // auto* reco_energy_mev_si_ptr = &reco_energy_mev_si;
    // bind("reco_energy_mev_si", &reco_energy_mev_si_ptr);
    // auto* ohmic_neighbor_index_si_ptr = &ohmic_neighbor_index_si;
    // bind("ohmic_neighbor_index_si", &ohmic_neighbor_index_si_ptr);
    // auto* reco_status_by_segment_si_ptr = &reco_status_by_segment_si;
    // bind("reco_status_by_segment_si", &reco_status_by_segment_si_ptr);
    // auto* junction_merged_si_ptr = &junction_merged_si;
    // bind("junction_merged_si", &junction_merged_si_ptr);
    // auto* ohmic_merged_si_ptr = &ohmic_merged_si;
    // bind("ohmic_merged_si", &ohmic_merged_si_ptr);
    // auto* reco_energy_from_ohmic_si_ptr = &reco_energy_from_ohmic_si;
    // bind("reco_energy_from_ohmic_si", &reco_energy_from_ohmic_si_ptr);
    // auto* reco_radius_mm_si_ptr = &reco_radius_mm_si;
    // bind("reco_radius_mm_si", &reco_radius_mm_si_ptr);
    // auto* reco_phi_rad_si_ptr = &reco_phi_rad_si;
    // bind("reco_phi_rad_si", &reco_phi_rad_si_ptr);
    // auto* module_si_ptr = &module_si;
    // bind("module_si", &module_si_ptr);
    // auto* channel_si_ptr = &channel_si;
    // bind("channel_si", &channel_si_ptr);
    auto* seg_si_ptr = &seg_si;
    bind("seg_si", &seg_si_ptr);
    auto* ch_si_ptr = &ch_si;
    bind("ch_si", &ch_si_ptr);
    // auto* ts_ns_si_ptr = &ts_ns_si;
    // bind("ts_ns_si", &ts_ns_si_ptr);
    // auto* ts_corr_ns_si_ptr = &ts_corr_ns_si;
    // bind("ts_corr_ns_si", &ts_corr_ns_si_ptr);
    // auto* timing_ns_si_ptr = &timing_ns_si;
    // bind("timing_ns_si", &timing_ns_si_ptr);
    // auto* adc_hard_ptr = &adc_hard;
    // bind("adc_hard", &adc_hard_ptr);
    // auto* adc_fir_ptr = &adc_fir;
    // bind("adc_fir", &adc_fir_ptr);
    auto* energy_hard_ptr = &energy_hard;
    bind("energy_hard", &energy_hard_ptr);
    // auto* amax_hard_ptr = &amax_hard;
    // bind("amax_hard", &amax_hard_ptr);
    // auto* amax_ptr = &amax;
    // bind("amax", &amax_ptr);
    // auto* waveform_ptr = &waveform;
    // bind("waveform", &waveform_ptr);

    // LaBr.
    // bind("event_size_labr", &event_size_labr);
    // auto* module_labr_ptr = &module_labr;
    // bind("module_labr", &module_labr_ptr);
    // auto* channel_labr_ptr = &channel_labr;
    // bind("channel_labr", &channel_labr_ptr);
    // auto* id_labr_ptr = &id_labr;
    // bind("id_labr", &id_labr_ptr);
    // auto* seg_labr_ptr = &seg_labr;
    // bind("seg_labr", &seg_labr_ptr);
    // auto* ch_labr_ptr = &ch_labr;
    // bind("ch_labr", &ch_labr_ptr);
    // auto* ts_ns_labr_ptr = &ts_ns_labr;
    // bind("ts_ns_labr", &ts_ns_labr_ptr);
    // auto* ts_corr_ns_labr_ptr = &ts_corr_ns_labr;
    // bind("ts_corr_ns_labr", &ts_corr_ns_labr_ptr);
    // auto* dt_ns_labr_ptr = &dt_ns_labr;
    // bind("dt_ns_labr", &dt_ns_labr_ptr);
    // auto* adc_labr_ptr = &adc_labr;
    // bind("adc_labr", &adc_labr_ptr);
    // auto* energy_labr_ptr = &energy_labr;
    // bind("energy_labr", &energy_labr_ptr);
    // auto* bgo_coin_labr_ptr = &bgo_coin_labr;
    // bind("bgo_coin_labr", &bgo_coin_labr_ptr);

    // BGO.
    // bind("event_size_bgo", &event_size_bgo);
    // auto* module_bgo_ptr = &module_bgo;
    // bind("module_bgo", &module_bgo_ptr);
    // auto* channel_bgo_ptr = &channel_bgo;
    // bind("channel_bgo", &channel_bgo_ptr);
    // auto* id_bgo_ptr = &id_bgo;
    // bind("id_bgo", &id_bgo_ptr);
    // auto* seg_bgo_ptr = &seg_bgo;
    // bind("seg_bgo", &seg_bgo_ptr);
    // auto* ch_bgo_ptr = &ch_bgo;
    // bind("ch_bgo", &ch_bgo_ptr);
    // auto* ts_ns_bgo_ptr = &ts_ns_bgo;
    // bind("ts_ns_bgo", &ts_ns_bgo_ptr);
    // auto* ts_corr_ns_bgo_ptr = &ts_corr_ns_bgo;
    // bind("ts_corr_ns_bgo", &ts_corr_ns_bgo_ptr);
    // auto* adc_bgo_ptr = &adc_bgo;
    // bind("adc_bgo", &adc_bgo_ptr);
    // auto* energy_bgo_ptr = &energy_bgo;
    // bind("energy_bgo", &energy_bgo_ptr);

    // Reference signals.
    // bind("ref_all1", &ref_all1);
    // bind("refall_labr", &refall_labr);
    // duplicate_ref = std::make_unique<Bool_t[]>(board_count("duplicate_ref"));
    // bind("duplicate_ref", duplicate_ref.get());
    // channel_ref = std::make_unique<Int_t[]>(board_count("channel_ref"));
    // bind("channel_ref", channel_ref.get());
    // ts_ns_ref = std::make_unique<Double_t[]>(board_count("ts_ns_ref"));
    // bind("ts_ns_ref", ts_ns_ref.get());
    // ts_corr_ns_ref = std::make_unique<Double_t[]>(board_count("ts_corr_ns_ref"));
    // bind("ts_corr_ns_ref", ts_corr_ns_ref.get());
    // timing_ns_ref = std::make_unique<Double_t[]>(board_count("timing_ns_ref"));
    // bind("timing_ns_ref", timing_ns_ref.get());
    // auto* waveform_ref_ptr = &waveform_ref;
    // bind("waveform_ref", &waveform_ref_ptr);

    // Book histograms here.

    const Long64_t entries = tree->GetEntries();
    for (Long64_t entry = 0; entry < entries; ++entry) {
        if (tree->GetEntry(entry) <= 0) {
            throw std::runtime_error("Cannot read entry " + std::to_string(entry));
        }

        // Write event-level analysis here. One entry is one built event.

        for (Int_t hit = 0; hit < event_size_si; ++hit) {
            // Write silicon hit analysis here, for example:
            // if (seg_si.at(hit) == 1 && ch_si.at(hit) == 0)
            //     spectrum.Fill(energy_hard.at(hit));
        }
        // Uncomment the corresponding declarations and bindings before using these loops.
        // for (Int_t hit = 0; hit < event_size_labr; ++hit) {
        //     if (seg_labr.at(hit) == 0 && ch_labr.at(hit) == 1) {
        //         spectrum_labr_A1.Fill(adc_labr.at(hit));
        //     }
        // }
        // for (Int_t hit = 0; hit < event_size_bgo; ++hit) {
        //     if (seg_bgo.at(hit) == 0 && ch_bgo.at(hit) == 1) {
        //         spectrum_bgo_A1.Fill(adc_bgo.at(hit));
        //     }
        // }
    }

    tree->ResetBranchAddresses();

    // Draw or save histograms here.
    std::cout << "Processed " << entries << " events from " << path << '\n';
}
