#include <TArc.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TH2Poly.h>
#include <TLine.h>
#include <TMath.h>

#include <cmath>
#include <stdexcept>

void draw_silicon_hist(const char* input_path = "silicon_hists.root",
                       const char* output_path = "silicon_hist.png")
{
    TFile input(input_path, "READ");
    const auto* histogram = input.Get<TH2Poly>("hDetector");
    if (!histogram || histogram->GetNumberOfBins() != 256) {
        throw std::runtime_error("Expected the 256-bin S1 histogram");
    }

    constexpr int strips = 16;
    constexpr double inner_radius = 24.0;
    constexpr double outer_radius = 48.0;
    TCanvas canvas("silicon_preview", "S1 Silicon Detector", 1000, 1000);
    canvas.SetCanvasSize(1000, 1000);
    canvas.SetMargin(0.11, 0.11, 0.11, 0.11);
    canvas.DrawFrame(-50, -50, 50, 50, "S1 Silicon Detector;x [mm];y [mm]");

    for (int boundary = 0; boundary <= strips; ++boundary) {
        const double radius = inner_radius + (outer_radius - inner_radius) * boundary / strips;
        TArc circle(0.0, 0.0, radius);
        circle.SetFillStyle(0);
        circle.DrawClone();
    }
    for (int sector = 0; sector < strips; ++sector) {
        const double phi = TMath::TwoPi() * sector / strips;
        const double cos_phi = std::cos(phi);
        const double sin_phi = std::sin(phi);
        TLine boundary(inner_radius * cos_phi, inner_radius * sin_phi,
                       outer_radius * cos_phi, outer_radius * sin_phi);
        boundary.DrawClone();
    }
    canvas.SaveAs(output_path);
}
