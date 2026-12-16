// Run from analysis_after_beam_time:
// .x calib/calibrate_rosphere.C+(76,67)        // Cs + Co
// .x calib/calibrate_rosphere.C+(76,67,true)   // add Po-Be-Ni
// Optional arguments: analyzed run directory, source directory, new output directory.
#include "rosphere/report.hpp"
#include <iostream>

void calibrate_rosphere(int csRun = 76, int coRun = 67, bool highEnergy = false,
                        const char* runs = "../analysis/rootfile",
                        const char* source = "data/Po-Be-Ni_run",
                        const char* destination = "")
{
    using namespace rosphere_cal;
    try {
        if (csRun<0 || coRun<0 || csRun>9999 || coRun>9999 || csRun==coRun)
            throw std::invalid_argument("Provide distinct Cs and Co runs between 0 and 9999");
        const auto tag = std::string(Form("Cs%04d_Co%04d",csRun,coRun)) + (highEnergy ? "_PoBeNi" : "");
        const fs::path out = *destination ? fs::path(destination) : fs::path("calib/rosphere/results") / tag;
        if (fs::exists(out))
            throw std::runtime_error("Choose a new output directory. Already exists: " + out.string());

        auto cs = readRun(runs,csRun);
        auto co = readRun(runs,coRun);
        Spectra high;
        if (highEnergy) high = readSource(source);

        if (!fs::create_directories(out)) throw std::runtime_error("Cannot create output directory");
        TFile file((out/"fits.root").c_str(),"CREATE");
        std::ofstream linear(out/"calib_param.txt"), log(out/"peaks.tsv"), quadratic;
        if (highEnergy) quadratic.open(out/"coefficients.tsv");
        if (file.IsZombie() || !linear || !log || (highEnergy && !quadratic))
            throw std::runtime_error("Cannot open calibration output");
        linear << "# Cs run " << csRun << ", Co run " << coRun << "\n"
               << "# status: 0 OK, 1 missing or rejected peak, 2 linear fit failed\n"
               << "id\tseg\tch\tstatus\toffset_MeV\tslope_MeV_per_ADC\n" << std::setprecision(17);
        if (highEnergy)
            quadratic << "id\tname\tscheme\ta_MeV\tb_MeV_per_ADC\tc_MeV_per_ADC2\n" << std::setprecision(17);
        log << "name\tline\tfit_status\tcovariance\tvalid\tused\tmean_ADC\terror_ADC\tsigma_ADC\theight_over_error\tresidual_keV\n"
            << std::setprecision(12);
        const auto pdf = (out/"fits.pdf").string();
        TCanvas page("rosphere_fits","ROSPHERE",highEnergy ? 1500 : 1000,800);
        page.SetBatch(true);
        page.Print((pdf+"[").c_str());
        std::array<int,6> summary{};
        for (int id=0; id<rosphere_cal::count; ++id) {
            Peaks peaks;
            Calibration low;
            if (id!=unused) low = fitLow(*cs[id],*co[id],peaks);
            const bool lowValid = peaks[0].valid && peaks[1].valid && peaks[2].valid;
            const int status = low.points ? 0 : (lowValid ? 2 : 1);
            linear << id << '\t' << id/5 << '\t' << id%5+1 << '\t' << status
                   << '\t' << low.a << '\t' << low.b << '\n';
            const auto q = highEnergy ? fitHigh(*high[id],peaks,low) : low;
            if (highEnergy)
                quadratic << id << '\t' << detectorName(id) << '\t' << q.points
                          << '\t' << q.a << '\t' << q.b << '\t' << q.c << '\n';
            if (id==unused) continue;
            ++summary[q.points];
            auto* dir = file.mkdir(detectorName(id).c_str());
            if (!dir) throw std::runtime_error("Cannot create detector directory");
            report(page,*dir,log,id,*cs[id],*co[id],high[id].get(),peaks,q);
            page.Print(pdf.c_str());
        }
        page.Print((pdf+"]").c_str());
        file.Close();
        linear.close();
        log.close();
        if (highEnergy) quadratic.close();
        if (!linear || !log || (highEnergy && !quadratic) || file.TestBit(TFile::kWriteError))
            throw std::runtime_error("Calibration write error");
        std::cout << out << "  3-point " << summary[3] << ", 4-point " << summary[4]
                  << ", 5-point " << summary[5] << ", failed " << summary[0] << " (C1 excluded)\n";
    } catch (const std::exception& error) {
        Error("calibrate_rosphere","%s",error.what());
    }
}
