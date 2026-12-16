#pragma once
#include "input.hpp"
#include <TF1.h>
#include <TFitResult.h>
#include <TGraphErrors.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace rosphere_cal {
constexpr double energies[] = {0.661657, 1.173228, 1.332492, 4.438, 8.999};
constexpr const char* lines[] = {"Cs137", "Co60_low", "Co60_high", "C12", "Ni", "Escape"};
constexpr double niMin = 7., niMax = 9.28; // MeV on the four-point scale.

struct Peak {
    std::shared_ptr<TF1> curve;
    double x = NAN, error = NAN, sigma = NAN, significance = NAN;
    int status = -1, covariance = 0;
    bool valid = false;
};
using Peaks = std::array<Peak,6>;

inline Peak fitPeak(TH1& h, int index, double seed)
{
    Peak p;
    const bool low = index < 3;
    const double half[] = {45,45,45,170,165,170};
    const double limit[] = {20,20,20,85,65,75};
    const double minWidth[] = {1,1,1,18,20,20};
    const double maxWidth[] = {35,35,35,120,115,125};
    const double left = std::max(seed-half[index], low ? (index ? 1000. : 550.) : 0.);
    const double right = std::min(seed+half[index], low ? (index ? (index==1 ? 1230. : 1400.) : 780.) : 16000.);
    if (left >= right || h.Integral(h.FindBin(left), h.FindBin(right)) < 60) return p;
    const char* formula = low ? "gaus(0)+pol1(3)" : "gaus(0)+[3]+[4]*(x-[5])";
    p.curve = std::make_shared<TF1>(lines[index], formula, left, right, TF1::EAddToList::kNo);
    auto& f = *p.curve;
    const double height = h.GetBinContent(h.FindBin(seed));
    if (low) {
        f.SetParameters(height,seed,12,1,0);
        f.SetParLimits(0,0,std::max(10.,10*height));
    } else {
        const double bg = (h.GetBinContent(h.FindBin(left))+h.GetBinContent(h.FindBin(right)))/2;
        const double width = index == 3 ? 50 : 0.4*(minWidth[index]+maxWidth[index]);
        f.SetParameters(std::max(1.,height-bg),seed,width,bg,0,seed);
        f.FixParameter(5,seed);
        f.SetParLimits(0,0,1e9);
    }
    f.SetParLimits(1,std::max(left,seed-limit[index]),std::min(right,seed+limit[index]));
    f.SetParLimits(2,minWidth[index],maxWidth[index]);
    auto result = h.Fit(&f,"QLRSN");
    p.status = int(result);
    p.covariance = result.Get() ? result->CovMatrixStatus() : 0;
    p.x = f.GetParameter(1);
    p.error = f.GetParError(1);
    p.sigma = f.GetParameter(2);
    p.significance = f.GetParError(0)>0 ? f.GetParameter(0)/f.GetParError(0) : 0;
    p.valid = !p.status && p.covariance>=2 && p.error>0 && std::isfinite(p.error);
    if (low) p.valid &= p.sigma>1.01 && p.sigma<34.9;
    else if (index==3) p.valid &= p.sigma>19 && p.sigma<119 && p.significance>5;
    else p.valid &= std::abs(p.x-seed)<limit[index]*.99 && p.sigma>minWidth[index]*1.02
                    && p.sigma<maxWidth[index]*.98 && p.significance>=5;
    return p;
}

struct Calibration {
    double a = NAN, b = NAN, c = NAN;
    int points = 0;
    double energy(double x) const { return a+x*(b+c*x); }
};

inline Calibration fitScale(const Peaks& peaks, int n)
{
    TGraphErrors graph;
    for (int i=0; i<n; ++i) {
        if (!peaks[i].valid) return {};
        graph.SetPoint(i,peaks[i].x,energies[i]);
        // Keep the original ADC weighting for the linear fit and equal weights for pol2.
        if (n==3) graph.SetPointError(i,peaks[i].error,0);
    }
    TF1 scale("scale",n==3 ? "pol1" : "pol2",0,16000,TF1::EAddToList::kNo);
    if (n==3) scale.SetParameters(0,0.001);
    auto result = graph.Fit(&scale,"QSN");
    if (int(result) || !result.Get() || !result->IsValid()) return {};
    Calibration q{scale.GetParameter(0),scale.GetParameter(1),n==3 ? 0. : scale.GetParameter(2),n};
    if (!(q.b>0 && q.b+32000*q.c>0 && std::isfinite(q.energy(16000)))) return {};
    return q;
}

inline Calibration fitLow(TH1& cs, TH1& co, Peaks& peaks)
{
    for (int i=0; i<3; ++i) {
        TH1& h = i==0 ? cs : co;
        double left = i==0 ? 550 : 1000;
        double right = i==0 ? 780 : 1230;
        if (i==2) {
            if (!peaks[1].valid) break;
            const double expected = peaks[1].x*energies[2]/energies[1];
            left = std::max(1000.,expected-35);
            right = std::min(1400.,expected+35);
        }
        h.GetXaxis()->SetRangeUser(left,right);
        const double seed = h.GetBinCenter(h.GetMaximumBin());
        peaks[i] = fitPeak(h,i,seed);
        h.GetXaxis()->SetRange(0,0);
    }
    return fitScale(peaks,3);
}

// Score a central window against two sidebands on the 16-ADC source spectrum.
inline double score(TH1& h, int bin, bool carbon)
{
    const int w = carbon ? 4 : 3;
    const int inner = carbon ? 9 : 7;
    const int outer = carbon ? 13 : 11;
    const double scale = carbon ? .9 : .7;
    const double counts = h.Integral(bin-w,bin+w);
    const double bg = scale*(h.Integral(bin-outer,bin-inner)+h.Integral(bin+inner,bin+outer));
    return (counts-bg)/std::sqrt(1+counts+(carbon ? bg : scale*bg));
}

inline Calibration fitHigh(TH1& h, Peaks& peaks, Calibration linear)
{
    if (!linear.points) return {};
    double best = -INFINITY;
    int seed = 0;
    const int start = std::max(0,int((3.75-linear.a)/linear.b));
    const int end = std::min(16000,int((4.95-linear.a)/linear.b));
    for (int x=start; x<end; x+=4) {
        const int bin = 1+int(std::nearbyint((x-8)/16.));
        if (bin<17 || bin>984) continue;
        const double value = score(h,bin,true);
        if (value>best) {
            best = value;
            seed = x;
        }
    }
    if (!seed) return {};
    peaks[3] = fitPeak(h,3,seed);
    const auto four = fitScale(peaks,4);
    if (!four.points) return {};

    std::vector<int> candidates, used;
    for (int bin=21; bin<=980; ++bin) {
        const double e = four.energy(h.GetBinCenter(bin));
        if (e>=niMin && e<=niMax && score(h,bin,false)>=4) candidates.push_back(bin);
    }
    std::stable_sort(candidates.begin(),candidates.end(),[&](int a,int b) {
        return score(h,a,false)>score(h,b,false);
    });
    auto selected = four;
    for (int bin : candidates) {
        if (std::any_of(used.begin(),used.end(),[&](int b){ return std::abs(bin-b)<13; })) continue;
        used.push_back(bin);
        const double adc = h.GetBinCenter(bin);
        const double e = four.energy(adc);
        int partner = 0;
        double strength = 3.;
        for (int k=14; k<bin; ++k) {
            const double distance = e-four.energy(h.GetBinCenter(k));
            if (distance<.39 || distance>.63) continue;
            const double value = score(h,k,false);
            if (value>=strength) {
                partner = k;
                strength = value;
            }
        }
        if (!partner) continue;
        auto photo = fitPeak(h,4,adc);
        auto escape = fitPeak(h,5,h.GetBinCenter(partner));
        if (!photo.valid || !escape.valid) continue;
        const double high = four.energy(photo.x);
        const double gap = high-four.energy(escape.x);
        if (high<niMin || high>niMax || gap<=.39 || gap>=.63) continue;
        if (selected.points==5 && photo.x<=peaks[4].x) continue;
        // The escape feature only validates the identification. Never fit it as an anchor.
        auto trial = peaks;
        trial[4] = photo;
        trial[5] = escape;
        const auto five = fitScale(trial,5);
        const double spacing = energies[4]-five.energy(escape.x);
        if (five.points && spacing>=.42 && spacing<=.60) {
            peaks = trial;
            selected = five;
        }
    }
    return selected;
}
} // namespace rosphere_cal
