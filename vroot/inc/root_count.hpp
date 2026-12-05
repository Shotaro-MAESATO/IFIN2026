#pragma once

#include <TCanvas.h>
#include <TDirectory.h>
#include <TH2.h>
#include <TROOT.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace vroot {

struct CountRange {
    double low;
    double high;
};

struct CountBins {
    int first;
    int last;
};

// Select regular bins by center in [low, high). Ignore display zoom.
inline CountBins count_bins(const TAxis& axis, const std::optional<CountRange>& range)
{
    CountBins bins{1, axis.GetNbins()};
    if (range) {
        while (bins.first <= bins.last && axis.GetBinCenter(bins.first) < range->low)
            ++bins.first;
        while (bins.last >= bins.first && axis.GetBinCenter(bins.last) >= range->high)
            --bins.last;
    }
    return bins;
}

inline void collect_drawn_histograms(TVirtualPad& pad, std::vector<TH1*>& histograms)
{
    TIter next(pad.GetListOfPrimitives());
    while (auto* object = next()) {
        if (auto* histogram = dynamic_cast<TH1*>(object))
            histograms.push_back(histogram);
        else if (auto* child = dynamic_cast<TVirtualPad*>(object))
            collect_drawn_histograms(*child, histograms);
    }
}

inline void print_count(TH1& histogram, const std::optional<CountRange>& x,
                        const std::optional<CountRange>& y)
{
    std::ostringstream result;
    result << std::setprecision(12) << histogram.GetName();
    const int dimension = histogram.GetDimension();
    if (dimension > 2 || histogram.InheritsFrom("TH2Poly") ||
        histogram.InheritsFrom("TProfile") || histogram.InheritsFrom("TProfile2D")) {
        std::cerr << result.str() << ": count requires a regular 1D or 2D histogram\n";
        return;
    }
    if (y && dimension == 1) {
        std::cerr << result.str() << ": a Y selection requires a 2D histogram\n";
        return;
    }

    const auto xb = count_bins(*histogram.GetXaxis(), x);
    const auto yb = count_bins(*histogram.GetYaxis(), y);
    double sum = 0;
    if (xb.first <= xb.last && yb.first <= yb.last) {
        if (dimension == 2)
            sum = static_cast<TH2&>(histogram).Integral(xb.first, xb.last, yb.first, yb.last);
        else
            sum = histogram.Integral(xb.first, xb.last);
    }

    if (x) result << "  X centers [" << x->low << ", " << x->high << ")";
    if (y) result << "  Y centers [" << y->low << ", " << y->high << ")";
    std::cout << result.str() << "  sum of bin contents = " << std::setprecision(12)
              << sum << '\n';
}

inline void count_command(const std::string& command)
{
    constexpr auto usage = "Usage: count NAME [x MIN MAX] [y MIN MAX]\n";
    std::istringstream input(command);
    std::string keyword;
    std::string name;
    input >> keyword;
    if (!(input >> std::quoted(name))) {
        std::cout << usage;
        return;
    }

    std::optional<CountRange> x, y;
    std::string axis;
    while (input >> axis) {
        CountRange range{};
        if ((axis != "x" && axis != "y") || !(input >> range.low >> range.high) ||
            !std::isfinite(range.low) || !std::isfinite(range.high) || range.low >= range.high) {
            std::cerr << usage;
            return;
        }
        auto& selection = axis == "x" ? x : y;
        if (selection) {
            std::cerr << "Range already specified for " << axis << '\n';
            return;
        }
        selection = range;
    }

    auto* canvases = gROOT->GetListOfCanvases();
    std::vector<TH1*> histograms;
    if (auto* canvas = dynamic_cast<TCanvas*>(canvases->FindObject(name.c_str()))) {
        collect_drawn_histograms(*canvas, histograms);
    } else if (auto* histogram = gDirectory ? gDirectory->Get<TH1>(name.c_str()) : nullptr) {
        histograms.push_back(histogram);
    } else {
        TIter next(canvases);
        while (auto* canvas = static_cast<TCanvas*>(next())) {
            std::vector<TH1*> drawn;
            collect_drawn_histograms(*canvas, drawn);
            for (auto* item : drawn) {
                if (name == item->GetName()) histograms.push_back(item);
            }
        }
    }
    if (histograms.empty()) {
        std::cerr << "No histogram found for " << name << '\n';
        return;
    }
    std::set<TH1*> printed;
    for (auto* histogram : histograms) {
        if (printed.insert(histogram).second) print_count(*histogram, x, y);
    }
}

} // namespace vroot
