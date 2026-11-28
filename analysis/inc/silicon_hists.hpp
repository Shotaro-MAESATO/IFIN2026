#ifndef ANA_SILICON_HISTS_HPP
#define ANA_SILICON_HISTS_HPP

#include <TH2Poly.h>
#include <TMath.h>

#include <array>
#include <cmath>
#include <memory>

namespace ana {

namespace detail {

inline constexpr double inner_radius = 24.0;
inline constexpr double outer_radius = 48.0;

inline double sector_angle(double sector, int sector_count)
{
    return TMath::PiOver2() + TMath::TwoPi() * sector / sector_count;
}

inline void fill_annular_hit(TH2Poly& histogram, int ring, int sector,
                             int ring_count, int sector_count)
{
    const double radius = inner_radius + (ring + 0.5) * (outer_radius - inner_radius) / ring_count;
    const double phi = sector_angle(sector + 0.5, sector_count);
    histogram.Fill(radius * std::cos(phi), radius * std::sin(phi));
}

inline std::unique_ptr<TH2Poly> make_annular_hist(
    const char* name, const char* title, int ring_count, int sector_count,
    bool ring_first = false)
{
    auto histogram = std::make_unique<TH2Poly>(name, title, -50, 50, -50, 50);
    histogram->SetDirectory(nullptr);
    histogram->SetOption("COLZ L");
    constexpr int arc_points = 361;
    const double radial_step = (outer_radius - inner_radius) / ring_count;

    for (int index = 0; index < ring_count * sector_count; ++index) {
        const int sector = ring_first ? index % sector_count : index / ring_count;
        const int ring = ring_first ? index / sector_count : index % ring_count;
        const double inner = inner_radius + ring * radial_step;
        const double outer = inner_radius + (ring + 1) * radial_step;
        std::array<double, 2 * arc_points> x_points{};
        std::array<double, 2 * arc_points> y_points{};
        for (int point = 0; point < arc_points; ++point) {
            const double fraction = static_cast<double>(point) / (arc_points - 1);
            const double phi = sector_angle(sector + fraction, sector_count);
            const int outer_point = 2 * arc_points - 1 - point;
            x_points[point] = inner * std::cos(phi);
            y_points[point] = inner * std::sin(phi);
            x_points[outer_point] = outer * std::cos(phi);
            y_points[outer_point] = outer * std::sin(phi);
        }
        histogram->AddBin(2 * arc_points, x_points.data(), y_points.data());
    }
    return histogram;
}

}

[[nodiscard]] inline std::unique_ptr<TH2Poly> make_ohmic_hist()
{
    return detail::make_annular_hist("ohmic", "S1 Ohmic (upstream view, LUT seg 5, channels 0-15 CCW from 12 o'clock);x [mm];y [mm]", 1, 16);
}

[[nodiscard]] inline std::unique_ptr<TH2Poly> make_junction_hist()
{
    return detail::make_annular_hist("junction", "S1 Junction (upstream view, segments 0-3 CCW from 12 o'clock, strips 0-15 inner to outer);x [mm];y [mm]", 16, 4);
}

inline void fill_silicon_hit(TH2Poly& ohmic, TH2Poly& junction, int seg, int channel)
{
    if (channel < 0 || channel >= 16) {
        return;
    }
    if (seg == 5) {
        // Ohmic channels start at the 12 o'clock boundary and increase counterclockwise.
        detail::fill_annular_hit(ohmic, 0, channel, 1, 16);
    } else if (seg >= 1 && seg <= 4) {
        // Junction sectors start at the 12 o'clock boundary and increase counterclockwise.
        // LUT segments 1-4 map to displayed segments 0-3.
        // Junction strip 0 is innermost and strip 15 is outermost.
        detail::fill_annular_hit(junction, channel, seg - 1, 16, 4);
    }
}

[[nodiscard]] inline std::unique_ptr<TH2Poly> make_silicon_matrix_hist()
{
    return detail::make_annular_hist("hDetector", "S1 Matrix;x [mm];y [mm]", 16, 16, true);
}

}

#endif
