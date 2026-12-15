#pragma once

#include <TCanvas.h>
#include <TDirectory.h>
#include <TH1.h>
#include <TROOT.h>
#include <TRef.h>

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace vroot {

// Only canvases created by the canvas command advance automatically.
// A window can also be closed or deleted by ROOT outside the command prompt.
class CanvasCommands {
    struct Grid {
        TRef canvas;
        int pad_count;
        int next_pad = 1;
    };

    std::vector<Grid> grids;

    Grid* find_grid(TCanvas* canvas)
    {
        if (!canvas) return nullptr;
        for (auto& grid : grids) {
            if (grid.canvas.GetObject() == canvas) return &grid;
        }
        return nullptr;
    }

    void forget_closed()
    {
        auto closed = [](const Grid& grid) {
            auto* canvas = grid.canvas.GetObject();
            return !canvas || !gROOT->GetListOfCanvases()->FindObject(canvas);
        };
        grids.erase(std::remove_if(grids.begin(), grids.end(), closed), grids.end());
    }

    static std::string available_name()
    {
        auto* keys = gDirectory ? gDirectory->GetListOfKeys() : nullptr;
        for (int i = 1; ; ++i) {
            const auto name = "c" + std::to_string(i);
            if (gROOT->GetListOfCanvases()->FindObject(name.c_str())) continue;
            if (gDirectory && gDirectory->FindObject(name.c_str())) continue;
            if (keys && keys->FindObject(name.c_str())) continue;
            return name;
        }
    }

public:
    void create(std::istringstream& args)
    {
        constexpr int width = 1100;
        constexpr int height = 800;
        int columns = 1;
        int rows = 1;
        args >> std::ws;
        if (!args.eof()) {
            std::string extra;
            if (!(args >> columns >> rows) || args >> extra || columns < 1 || rows < 1) {
                std::cerr << "Usage: canvas [COLUMNS ROWS] (positive integers)\n";
                return;
            }
        }

        // Avoid allocating an unusable number of tiny ROOT pads on a typo.
        constexpr int min_pad_pixels = 32;
        if (columns > width / min_pad_pixels || rows > height / min_pad_pixels) {
            std::cerr << "Canvas grid is too dense for this window\n";
            return;
        }

        forget_closed();
        const auto name = available_name();
        auto* canvas = new TCanvas(name.c_str(), name.c_str(), width, height);
        canvas->Divide(columns, rows, 0.02 / columns, 0.02 / rows);
        for (int i = 1; i <= columns * rows; ++i) {
            auto* pad = canvas->GetPad(i);
            pad->SetLeftMargin(0.14);
            pad->SetRightMargin(0.16);
        }
        grids.push_back({TRef(canvas), columns * rows});
        canvas->cd(1);
        canvas->Update();
        std::cout << name << " (" << columns << " x " << rows << ")\n";
    }

    void close(std::istringstream& args)
    {
        std::string name;
        std::string extra;
        auto* canvas = gPad ? gPad->GetCanvas() : nullptr;
        args >> std::ws;
        if (!args.eof()) {
            if (!(args >> std::quoted(name)) || args >> extra) {
                std::cerr << "Usage: delcanvas [NAME]\n";
                return;
            }
            canvas = dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject(name.c_str()));
        }
        if (!canvas) {
            if (name.empty()) std::cerr << "No active canvas\n";
            else std::cerr << "No open canvas named " << name << '\n';
            return;
        }

        name = canvas->GetName();
        // Other canvases may belong to a macro or a stack variable.
        if (find_grid(canvas)) delete canvas;
        else canvas->Close();
        forget_closed();
        std::cout << "Closed " << name << '\n';
    }

    void draw(TH1& histogram)
    {
        auto* canvas = gPad ? gPad->GetCanvas() : nullptr;
        auto* grid = find_grid(canvas);
        if (grid && canvas->GetPad(grid->next_pad)) {
            canvas->cd(grid->next_pad);
            // After the last pad, replace the oldest plot starting at the top left.
            grid->next_pad = grid->next_pad % grid->pad_count + 1;
        }

        histogram.Draw();
        if (gPad) {
            gPad->Modified();
            gPad->Update();
        }
    }
};

} // namespace vroot
