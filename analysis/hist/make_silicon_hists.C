#include "../inc/silicon_hists.hpp"

#include <TFile.h>
#include <stdexcept>

void make_silicon_hists(const char* output_path = "silicon_hists.root")
{
    const auto ohmic = ana::make_ohmic_hist();
    const auto junction = ana::make_junction_hist();
    const auto matrix = ana::make_silicon_matrix_hist();

    TFile output(output_path, "CREATE");
    if (output.IsZombie() || ohmic->Write() <= 0 || junction->Write() <= 0
        || matrix->Write() <= 0) {
        throw std::runtime_error("Cannot write silicon histograms");
    }
}
