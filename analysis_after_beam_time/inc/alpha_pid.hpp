#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace ana::alpha_pid {

// Both analyzers use the same normalized soft Amax and strict gate.
inline constexpr double sigma_limit = 3.0;
inline constexpr double pivot_mev = 16.0;
inline constexpr double invalid = std::numeric_limits<double>::quiet_NaN();

struct Band {
    double low, high; // Leading Junction strip energy in MeV.
    double a2, a1, a0;
    double b1, b0;
    int slices = 0;

    double width(double energy) const { return b1 * (energy - pivot_mev) + b0; }

    bool valid() const
    {
        return slices >= 3 && low >= 10 && low < high && high <= 25
            && std::isfinite(a2) && std::isfinite(a1) && std::isfinite(a0)
            && width(low) > 0 && width(high) > 0;
    }

    double score(double energy, double soft_amax) const
    {
        if (!slices || !std::isfinite(energy) || !std::isfinite(soft_amax)
            || energy < low || energy > high || energy >= 25) return invalid;
        const double x = energy - pivot_mev;
        const double mean = (a2 * x + a1) * x + a0;
        return (soft_amax - mean) / width(energy);
    }
};

inline bool accepts(double score)
{
    return std::isfinite(score) && std::abs(score) < sigma_limit;
}

class Model {
    // Each entry uses the coefficients trained on the opposite entry parity.
    std::array<std::array<std::array<Band, 2>, 16>, 4> bands{};

public:
    explicit Model(const std::string& path)
    {
        std::ifstream input(path);
        if (!input) throw std::runtime_error("Cannot open alpha PID table: " + path);
        std::string line;
        int line_number = 0;
        int loaded = 0;
        while (std::getline(input, line)) {
            ++line_number;
            std::istringstream row(line);
            row >> std::ws;
            if (row.eof() || row.peek() == '#' || line.rfind("seg", 0) == 0) continue;
            int seg, ch, parity;
            Band b{};
            std::string extra;
            if (!(row >> seg >> ch >> parity >> b.low >> b.high >> b.a2 >> b.a1 >> b.a0
                      >> b.b1 >> b.b0 >> b.slices) || (row >> extra)
                || seg < 1 || seg > 4 || ch < 0 || ch >= 16 || parity < 0 || parity > 1
                || !b.valid() || bands[seg-1][ch][parity].slices) {
                throw std::runtime_error("Invalid alpha PID row " + path + ":" + std::to_string(line_number));
            }
            bands[seg-1][ch][parity] = b;
            ++loaded;
        }
        if (!loaded || input.bad()) throw std::runtime_error("Empty or unreadable alpha PID table: " + path);
        for (const auto& segment : bands) {
            for (const auto& pair : segment) {
                if ((pair[0].slices == 0) != (pair[1].slices == 0))
                    throw std::runtime_error("Missing alpha PID parity in " + path);
            }
        }
    }

    double score(std::size_t entry, int seg, int ch, double energy, double soft_amax, bool merged) const
    {
        if (merged || seg < 1 || seg > 4 || ch < 0 || ch >= 16) return invalid;
        return bands[seg-1][ch][entry % 2].score(energy, soft_amax);
    }
};

} // namespace ana::alpha_pid
