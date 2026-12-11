#pragma once

#include "DelilaWave.hpp"

#include <TBranch.h>
#include <TLeaf.h>
#include <TTree.h>

#include <stdexcept>
#include <string>
#include <vector>

namespace ana {

// Read only the requested hit. Scalar scans of the tree leave the wave branches disabled.
class InputWaveform {
public:
    explicit InputWaveform(TTree& tree)
    {
        if (std::string(tree.GetName()) != "wave") {
            bind(tree, "analog_probe1", &samples_ptr, raw);
            return;
        }
        if (!tree.GetBranch("wf_lo") && !tree.GetBranch("wf_hi") && !tree.GetBranch("wf_state")) {
            return; // Scalar-only wave trees have no payload.
        }
        const auto* leaf = tree.GetLeaf("wf_state");
        if (!leaf || leaf->GetLenStatic() != 1 || leaf->GetLeafCount()) {
            throw std::runtime_error("Expected scalar wf_state in wave tree");
        }
        bind(tree, "wf_state", &state, status);
        bind(tree, "wf_lo", &low_ptr, low_branch);
        bind(tree, "wf_hi", &high_ptr, high_branch);
    }

    InputWaveform(const InputWaveform&) = delete;
    InputWaveform& operator=(const InputWaveform&) = delete;

    const std::vector<short>& read(Long64_t entry)
    {
        if (raw) {
            read_branch(*raw, entry);
            return samples;
        }
        samples.clear();
        if (status) {
            read_branch(*status, entry);
            if (state == 1) {
                read_branch(*low_branch, entry);
                read_branch(*high_branch, entry);
                if (!dwave::decode(low, high, samples)) {
                    throw std::runtime_error("Wave byte counts differ at entry " + std::to_string(entry));
                }
            }
        }
        return samples;
    }

private:
    template<class T>
    static void bind(TTree& tree, const char* name, T* value, TBranch*& branch)
    {
        if (!tree.GetBranch(name)) throw std::runtime_error(std::string("Missing branch ") + name);
        tree.SetBranchStatus(name, true);
        if (tree.SetBranchAddress(name, value, &branch) < 0) {
            throw std::runtime_error(std::string("Cannot bind ") + name);
        }
        tree.SetBranchStatus(name, false);
    }

    static void read_branch(TBranch& branch, Long64_t entry)
    {
        if (branch.GetEntry(entry, 1) <= 0) {
            throw std::runtime_error(std::string("Cannot read ") + branch.GetName()
                                     + " at entry " + std::to_string(entry));
        }
    }

    UChar_t state{};
    std::vector<unsigned char> low, high;
    std::vector<unsigned char>* low_ptr = &low;
    std::vector<unsigned char>* high_ptr = &high;
    std::vector<short> samples;
    std::vector<short>* samples_ptr = &samples;
    TBranch *status{}, *low_branch{}, *high_branch{}, *raw{};
};

} // namespace ana
