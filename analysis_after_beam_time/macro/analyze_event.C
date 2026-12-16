// From the analysis directory:
//   root -l 'macro/analyze_event.C("rootfile/event0001.root")'

#include <TClass.h>
#include <TFile.h>
#include <TInterpreter.h>
#include <TLeaf.h>
#include <TTree.h>
#include <TVirtualCollectionProxy.h>

#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

void analyze_event(const char* path = "rootfile/event0001.root")
{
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
        // Standalone ROOT may need a compiled collection proxy for nested vectors.
        using Value = std::remove_pointer_t<std::remove_pointer_t<decltype(address)>>;
        if constexpr (std::is_same_v<Value, std::vector<std::vector<Short_t>>>
                   || std::is_same_v<Value, std::vector<std::vector<ULong64_t>>>) {
            auto* cls = TClass::GetClass(typeid(Value));
            auto* proxy = cls ? cls->GetCollectionProxy() : nullptr;
            if (!proxy || (proxy->GetProperties() & TVirtualCollectionProxy::kIsEmulated)) {
                const char* type_name = std::is_same_v<Value, std::vector<std::vector<Short_t>>>
                    ? "vector<vector<short>>" : "vector<vector<unsigned long long>>";
                gInterpreter->GenerateDictionary(type_name, "vector");
            }
        }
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

    // Uncomment one READ line to declare the variable and bind its branch.
    // ROOT needs a stable pointer-to-pointer for vectors and a buffer for leaf arrays.
#define READ_SCALAR(type, name) \
    type name{}; \
    bind(#name, &name)
#define READ_VECTOR(type, name) \
    std::vector<type> name; \
    auto* name##_ptr = &name; \
    bind(#name, &name##_ptr)
#define READ_ARRAY(type, name) \
    auto name = std::make_unique<type[]>(board_count(#name)); \
    bind(#name, name.get())

    // Event trigger.
    // READ_SCALAR(Int_t, trigger_index);

    // Silicon.
    READ_SCALAR(Int_t, event_size_si);
    // READ_VECTOR(int, module_si);
    // READ_VECTOR(int, channel_si);
    READ_VECTOR(int, seg_si);
    READ_VECTOR(int, ch_si);
    // READ_VECTOR(double, ts_ns_si);
    // READ_VECTOR(double, ts_corr_ns_si);
    // READ_VECTOR(double, timing_ns_si);
    // READ_VECTOR(UShort_t, adc_hard);
    // READ_VECTOR(double, adc_fir);
    READ_VECTOR(double, energy_hard);
    // READ_VECTOR(std::vector<ULong64_t>, amax_hard);
    // READ_VECTOR(double, amax);
    // READ_VECTOR(bool, has_waveform_si); // Available even without --wave.
    // READ_VECTOR(std::vector<Short_t>, waveform);

    // Per-hit LUT flags use the same indices as ch_si.
    // READ_VECTOR(bool, adjacent_dead_si);
    // READ_VECTOR(bool, adjacent_noisy_si);
    // Built events only. A partial event can contain fully matched segments.
    // READ_SCALAR(Int_t, event_size_particle_si);
    // READ_SCALAR(Bool_t, has_particle_si);
    // READ_SCALAR(Bool_t, partial_event_si);
    // Full assignment status: 0 unmatched or empty, 1 unique,
    // 2 ambiguous, 3 unsupported sharing, 4 busy, 5 invalid.
    // READ_SCALAR(Int_t, reco_status_si);
    // One entry per accepted particle. Indices refer to seg_si/ch_si; -1 means no neighbor.
    // READ_VECTOR(bool, recovered_si); // Isolated pair in an unmatched segment.
    // READ_VECTOR(int, junction_index_si);
    // READ_VECTOR(int, junction_neighbor_index_si);
    // READ_VECTOR(int, ohmic_index_si);
    // Use the Ohmic energy for a merged Junction and the Junction sum otherwise.
    // READ_VECTOR(double, reco_energy_mev_si);
    // READ_VECTOR(int, ohmic_neighbor_index_si);
    // READ_VECTOR(int, reco_status_by_segment_si); // Segments 1-4; same codes as reco_status_si.
    // READ_VECTOR(bool, junction_merged_si);
    // READ_VECTOR(bool, ohmic_merged_si);
    // READ_VECTOR(bool, reco_energy_from_ohmic_si);
    // READ_VECTOR(double, junction_energy_mev_si);
    // READ_VECTOR(double, ohmic_energy_mev_si);
    // READ_VECTOR(double, theta_deg_si);
    // READ_VECTOR(double, phi_deg_si); // Target-centered RH azimuth in degrees; +X left, +Y up, +Z downstream.
    // READ_VECTOR(double, excitation_mev_si);
    // READ_VECTOR(double, amax_alpha_si);
    // READ_VECTOR(bool, amax_alpha_valid_si);
    // READ_VECTOR(bool, alpha_gate_si);
    // READ_VECTOR(bool, kinema_gate_gs_si);
    // READ_VECTOR(bool, kinema_gate_4p44_si);
    // READ_VECTOR(bool, kinema_gate_7p65_si);
    // READ_VECTOR(bool, kinema_gate_9p65_si);
    // READ_SCALAR(Bool_t, event_alpha_gate_si);
    // READ_VECTOR(bool, event_kinema_gate_si);
    // READ_VECTOR(double, reco_radius_mm_si);
    // READ_VECTOR(double, reco_phi_rad_si); // Detector-centered RH azimuth in radians.

    // LaBr.
    // READ_SCALAR(Int_t, event_size_labr);
    // READ_VECTOR(int, module_labr);
    // READ_VECTOR(int, channel_labr);
    // READ_VECTOR(int, id_labr);
    // Segments: A=0, B=1, C=2, -B=3, -A=4. Channels: 1-5.
    // Flat ID = segment * 5 + channel - 1.
    // READ_VECTOR(int, seg_labr);
    // READ_VECTOR(int, ch_labr);
    // READ_VECTOR(double, ts_ns_labr);
    // READ_VECTOR(double, ts_corr_ns_labr);
    // READ_VECTOR(double, dt_ns_labr); // Detector timestamp minus same-module reference [ns].
    // READ_VECTOR(UShort_t, adc_labr);
    // READ_VECTOR(double, energy_labr);
    // READ_VECTOR(bool, bgo_coin_labr);

    // BGO.
    // READ_SCALAR(Int_t, event_size_bgo);
    // READ_VECTOR(int, module_bgo);
    // READ_VECTOR(int, channel_bgo);
    // READ_VECTOR(int, id_bgo);
    // Segments: A=0, B=1, C=2, -B=3, -A=4. Channels: 1-5.
    // Flat ID = segment * 5 + channel - 1.
    // READ_VECTOR(int, seg_bgo);
    // READ_VECTOR(int, ch_bgo);
    // READ_VECTOR(double, ts_ns_bgo);
    // READ_VECTOR(double, ts_corr_ns_bgo);
    // READ_VECTOR(UShort_t, adc_bgo);
    // READ_VECTOR(double, energy_bgo);

    // Reference signals.
    // READ_SCALAR(Bool_t, ref_all1);
    // READ_SCALAR(Bool_t, refall_labr);
    // READ_ARRAY(Bool_t, duplicate_ref);
    // READ_ARRAY(Int_t, channel_ref);
    // READ_ARRAY(Double_t, ts_ns_ref);
    // READ_ARRAY(Double_t, ts_corr_ns_ref);
    // READ_ARRAY(Double_t, timing_ns_ref);
    // READ_VECTOR(std::vector<Short_t>, waveform_ref);

#undef READ_SCALAR
#undef READ_VECTOR
#undef READ_ARRAY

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
        // Uncomment the corresponding READ lines before using these loops.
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
