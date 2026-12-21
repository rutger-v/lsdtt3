// sample_basin_fixtures.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Analytic fixtures for the sample-basin tests (test_sample_basins,
// test_sample_basin_characterisation).
//
// V VALLEY. 21 x 60 cells of 100 m, z = c + 5 |r - 10|, routed "nnno" (only
// the west edge open). Every cell of column c drains straight to the valley
// floor (row 10), which drains west, so the floor cell (10, c) has exactly
// 21 (60 - c) contributing pixels and its basin is columns c..59. Only basins
// reaching column 0 touch the open edge. With a channel threshold of 100
// pixels the floor cells c <= 55 are the only channel cells (a hillslope cell
// has at most 10 pixels).
//
// T VALLEY. The V valley with a tributary valley along column 30 north of the
// trunk: z = min(zA, zB), zA = c + 5 |r - 10| (the V valley), zB = 30 +
// 0.5 (10 - r) + 5 |c - 30| for r <= 10 (infinite below the trunk). Each
// surface has a strictly descending path from every cell, so the minimum is
// pit-free. The tributary joins the trunk at (10, 30).
// -----------------------------------------------------------------------------

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_flowinfo_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"

namespace lsdtt_test_fixtures
{

inline constexpr int k_valley_rows = 21, k_valley_cols = 60, k_valley_floor = 10;
inline constexpr double k_valley_dx = 100.0;
inline const std::string k_valley_bc = "nnno";

// Floor cell (10, c) of the V valley: contributing pixels and area.
inline std::uint64_t valley_floor_pixels(int c) { return static_cast<std::uint64_t>(21 * (k_valley_cols - c)); }
inline double valley_floor_area_m2(int c) { return static_cast<double>(valley_floor_pixels(c)) * k_valley_dx * k_valley_dx; }

inline double v_valley_z(int r, int c) { return c + 5.0 * std::abs(r - k_valley_floor); }

inline double t_valley_z(int r, int c)
{
    const double za = v_valley_z(r, c);
    if (r > k_valley_floor) return za;
    const double zb = 30.0 + 0.5 * (k_valley_floor - r) + 5.0 * std::abs(c - 30);
    return std::min(za, zb);
}

// UTM 32N grid with its lower-left corner at (x_min, y_min); `tributary`
// selects the T valley.
inline lsdtt::lsdtt_raster_cpu make_valley(double x_min, double y_min, bool tributary = false)
{
    lsdtt::lsdtt_raster_meta m;
    m.n_rows = k_valley_rows;
    m.n_cols = k_valley_cols;
    m.cell_size = k_valley_dx;
    m.x_min = x_min;
    m.y_min = y_min;
    m.set_crs_from_epsg(32632);
    std::vector<float> z(static_cast<std::size_t>(k_valley_rows * k_valley_cols));
    for (int r = 0; r < k_valley_rows; ++r)
        for (int c = 0; c < k_valley_cols; ++c)
            z[static_cast<std::size_t>(r * k_valley_cols + c)] =
                static_cast<float>(tributary ? t_valley_z(r, c) : v_valley_z(r, c));
    std::vector<std::uint8_t> mask(z.size(), 1);
    return lsdtt::lsdtt_raster_cpu(std::move(z), std::move(mask), m);
}

inline lsdtt::lsdtt_flowinfo valley_flow(const lsdtt::lsdtt_raster_cpu& dem)
{
    lsdtt::lsdtt_flowinfo_options fo;
    fo.boundary_conditions = k_valley_bc;
    fo.n_threads = 1;
    fo.build_topological_order = true;
    fo.build_s_vector = true;
    return lsdtt::lsdtt_flowinfo(dem.get_data_array(), dem.get_mask_array(), dem.get_meta(), fo);
}

} // namespace lsdtt_test_fixtures
