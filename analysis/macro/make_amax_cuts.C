// From analysis: .x macro/make_amax_cuts.C(184)       // Step through Seg1-4, Ch0-15.
//                .x macro/make_amax_cuts.C(184, 1, 0) // Edit Seg1 Ch0.
#include <TCanvas.h>
#include <TCutG.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH2.h>
#include <TROOT.h>
#include <TString.h>

#include <TSystem.h>
#include <cerrno>
#include <poll.h>
#include <termios.h>
#include <unistd.h>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>

namespace {
class SingleKeyInput {
public:
    SingleKeyInput()
    {
        if (!isatty(STDIN_FILENO)) return;
        if (tcgetattr(STDIN_FILENO, &original_) != 0)
            throw std::runtime_error("Cannot read terminal settings.");
        auto mode = original_;
        mode.c_lflag &= ~(ICANON | ECHO);
        mode.c_cc[VMIN] = 1;
        mode.c_cc[VTIME] = 0;
        if (tcsetattr(STDIN_FILENO, TCSANOW, &mode) != 0)
            throw std::runtime_error("Cannot enable single-key input.");
        active_ = true;
    }

    ~SingleKeyInput()
    {
        if (active_) tcsetattr(STDIN_FILENO, TCSANOW, &original_);
    }

private:
    termios original_{};
    bool active_ = false;
};

TH1* draw_amax_channel(TFile& input, TFile* cuts, int seg, int ch)
{
    const TString path = Form("silicon/amax_energy/seg%d/ch%d_soft", seg, ch);
    auto* hist = input.Get<TH2>(path);
    if (!hist) throw std::runtime_error(std::string("Missing histogram: ") + path.Data());
    auto* view = hist->DrawCopy("COLZ");
    view->SetStats(false);
    if (cuts) {
        auto* cut = cuts->Get<TCutG>(Form("cut_seg%d_ch%d", seg, ch));
        if (cut) cut->DrawClone("L SAME");
    }
    return view;
}
}

void make_amax_cuts(int run, int segment = -1, int channel = -1)
{
    const bool sequential = segment == -1 && channel == -1;
    if (run < 0 || run > 9999 || (!sequential && (segment < 1 || segment > 5 || channel < 0 || channel > 15)))
    {
        std::cerr << "Use (run, segment 1-5, channel 0-15), e.g. .x macro/make_amax_cuts.C(184,1,0) for Seg1 Ch0.\n";
        return;
    }
    if (gROOT->IsBatch()) {
        std::cerr << "Use interactive ROOT to draw cuts.\n";
        return;
    }

    TDirectory::TContext restore;
    const TString input_path = Form("rootfile/event%04d.root", run);
    const std::filesystem::path cut_path = Form("cutg/amax_cuts_run%04d.root", run);
    TFile input(input_path);
    if (input.IsZombie()) return;
    std::filesystem::create_directories(cut_path.parent_path());
    TFile cuts(cut_path.c_str(), "UPDATE");
    if (cuts.IsZombie()) return;

    SingleKeyInput keyboard;
    auto* canvas = new TCanvas("", "Amax cut editor", 1000, 700);
    for (int seg = sequential ? 1 : segment; seg <= (sequential ? 4 : segment); ++seg) {
        for (int ch = sequential ? 0 : channel; ch <= (sequential ? 15 : channel); ++ch) {
            canvas->Clear();
            canvas->cd();
            canvas->SetTitle(Form("Run %04d Seg%d Ch%d", run, seg, ch));
            auto* view = draw_amax_channel(input, &cuts, seg, ch);
            canvas->Update();
            struct ResetEditor {
                ~ResetEditor() { gROOT->SetEditorMode(""); }
            } reset_editor;
            const bool can_draw = view->GetEntries() > 0;
            if (can_draw) gROOT->SetEditorMode("CutG");
            std::cout << "Seg" << seg << " Ch" << ch
                      << (can_draw ? " | Click to draw, double-click to save." : " | Empty histogram.")
                      << " Terminal: q or Enter to skip, Q to quit." << std::endl;
            while (true) {
                gSystem->ProcessEvents();
                if (!gROOT->GetListOfCanvases()->FindObject(canvas)) return;
                auto* cut = dynamic_cast<TCutG*>(canvas->GetListOfPrimitives()->FindObject("CUTG"));
                if (!cut || gROOT->GetEditorMode() != 0) {
                    pollfd terminal{STDIN_FILENO, POLLIN, 0};
                    const int ready = poll(&terminal, 1, 25);
                    if (ready == 0) continue;
                    if (ready < 0 && errno == EINTR) continue;
                    char key;
                    if (ready < 0 || read(STDIN_FILENO, &key, 1) != 1) return;
                    if (key == 'Q') return;
                    if (key == 'q' || key == '\n' || key == '\r') break;
                    continue;
                }
                if (!cut || cut->GetN() < 4 || !(std::abs(cut->Area()) > 0)) return;
                cut->SetName(Form("cut_seg%d_ch%d", seg, ch));
                cut->SetVarX("energy_hard");
                cut->SetVarY("amax");
                cut->SetLineColor(kRed + 1);
                cut->SetLineWidth(2);
                cuts.cd();
                if (cut->Write(nullptr, TObject::kOverwrite) <= 0) return;
                cuts.SaveSelf(true);
                cuts.Flush();
                canvas->Modified();
                canvas->Update();
                std::cout << "Saved " << cut->GetName() << std::endl;
                break;
            }
        }
    }
}
