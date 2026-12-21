// perron_fixtures.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

// =============================================================================
// Perron (2011) Appendix-B fixtures shared by the Perron benchmark drivers
// written after P6. The geometry and analytical solutions are copied from the
// P6 driver (fixed physical domain, variable resolution); the finished P1-P6
// drivers keep their own copies and are deliberately not refactored.
//
//   P1: 5-row periodic strip, length 198 m, both end columns fixed at zero,
//       boundary codes "popo". Analytical profile: Perron eq. B1.
//   P2: axisymmetric disc of radius 99 m on an n x n grid; cells at radius
//       >= 99 m are fixed at the analytical solution (eq. B7); "nnnn".
//
// Parameters are the Perron-exact parameter set:
// K = 0.0035 m2/yr, Sc = 1.25, effective source U_eff = 2e-4 m/yr.
// =============================================================================

#ifndef LSDTT_TESTS_PERRON_FIXTURES_HPP
#define LSDTT_TESTS_PERRON_FIXTURES_HPP

#include "../../src/cpu/lsdtt_raster_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace perron
{

constexpr double K      = 0.0035;   // m2/yr
constexpr double SC     = 1.25;
constexpr double U_EFF  = 2.0e-4;   // m/yr, (rho_r/rho_s) * 1e-4
constexpr double LENGTH = 198.0;    // m, strip length = disc diameter

struct fixture
{
    std::string problem;            // "P1" or "P2"
    int n = 0;                      // nodes per side (P1: along the strip)
    int nr = 0, nc = 0;
    double h = 0.0;                 // cell size, m
    double source = 0.0;            // m/yr used for the analytical solution
    double relief = 0.0;            // max analytical elevation, m
    std::string bc;                 // NESW boundary codes
    std::vector<double> initial;    // flat interior, fixed cells at boundary values
    std::vector<double> exact;      // analytical equilibrium at `source`
    std::vector<std::uint8_t> fixed;
};

// Perron eq. B1 helper.
inline double b1_F(double y)
{
    const double s = std::sqrt(1.0 + y * y);
    return s - std::log((1.0 + s) / 2.0) - 1.0;
}

inline fixture make_p1(int n, double source = U_EFF)
{
    fixture f;
    f.problem = "P1"; f.n = n; f.nr = 5; f.nc = n;
    f.h = LENGTH / (n - 1); f.source = source; f.bc = "popo";
    const std::size_t sz = static_cast<std::size_t>(f.nr) * f.nc;
    f.initial.assign(sz, 0.0); f.exact.assign(sz, 0.0); f.fixed.assign(sz, 0);
    const double lh = LENGTH / 2.0;
    const double e = 2.0 * source * lh / (K * SC);
    const double scale = K * SC * SC / (2.0 * source);
    for (int r = 0; r < f.nr; ++r)
        for (int c = 0; c < f.nc; ++c)
        {
            const std::size_t i = static_cast<std::size_t>(r) * f.nc + c;
            f.exact[i] = scale * (b1_F(e) - b1_F(e * std::fabs(c * f.h - lh) / lh));
            f.fixed[i] = (c == 0 || c == f.nc - 1) ? 1 : 0;
            if (f.fixed[i]) f.exact[i] = 0.0;
            f.relief = std::max(f.relief, f.exact[i]);
        }
    return f;
}

// Perron eq. B7, before the shift that puts the fixed radius at zero.
inline double b7_raw(double radius, double source)
{
    const double L = K * SC / (2.0 * source);
    const double x = radius / (2.0 * L);
    const double s = std::sqrt(1.0 + x * x);
    return 2.0 * L * SC * (1.0 - std::log(2.0) - s + std::log(1.0 + s));
}

inline fixture make_p2(int n, double source = U_EFF)
{
    fixture f;
    f.problem = "P2"; f.n = n; f.nr = n; f.nc = n;
    f.h = LENGTH / (n - 1); f.source = source; f.bc = "nnnn";
    const std::size_t sz = static_cast<std::size_t>(n) * n;
    f.initial.assign(sz, 0.0); f.exact.assign(sz, 0.0); f.fixed.assign(sz, 0);
    const double base = b7_raw(LENGTH / 2.0, source);
    for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c)
        {
            const std::size_t i = static_cast<std::size_t>(r) * n + c;
            const double radius = std::hypot(c * f.h - LENGTH / 2.0, r * f.h - LENGTH / 2.0);
            f.exact[i] = b7_raw(radius, source) - base;
            f.fixed[i] = radius >= LENGTH / 2.0 ? 1 : 0;
            f.initial[i] = f.fixed[i] ? f.exact[i] : 0.0;
            f.relief = std::max(f.relief, f.exact[i]);
        }
    return f;
}

inline lsdtt::lsdtt_raster_cpu to_raster(int nr, int nc, double h, const std::vector<double>& z)
{
    lsdtt::lsdtt_raster_meta m;
    m.n_rows = nr; m.n_cols = nc; m.cell_size = h; m.no_data_value = -9999.0;
    return lsdtt::lsdtt_raster_cpu(std::vector<float>(z.begin(), z.end()),
                                   std::vector<std::uint8_t>(z.size(), 1), m);
}

inline std::vector<double> to_double(const lsdtt::lsdtt_raster_cpu& r)
{
    const auto& d = r.get_data();
    return std::vector<double>(d.begin(), d.end());
}

} // namespace perron

#endif // LSDTT_TESTS_PERRON_FIXTURES_HPP
