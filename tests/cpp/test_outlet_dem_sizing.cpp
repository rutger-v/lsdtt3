// test_outlet_dem_sizing.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Tests for lsdtt_outlet_dem_sizing_cpu (the box of the basin above an outlet)
// and group_basin_boxes (which basins share a DEM). No network: the "source"
// samples an analytic landscape on whatever box and grid it is asked for, with
// nodata outside the longitude / latitude box as in a warped DEM.
//
// The landscape is a set of parallel valleys draining west, `width` apart, that
// end at a divide `length` east of the outlet:
//     z = 0.002 u + 0.1 v,  u = length - |x - x0 - length|,
//     v = distance to the nearest valley axis.
// Hillslopes are 50 times steeper than the valley, so each cell drains straight
// to its axis and the basin at the outlet is length x width.
// -----------------------------------------------------------------------------

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/core/lsdtt_dem_grouping.hpp"
#include "../../src/core/lsdtt_gdal_init.hpp"
#include "../../src/core/lsdtt_vector_utils.hpp"
#include "../../src/cpu/lsdtt_outlet_dem_sizing_cpu.hpp"

namespace
{
int g_n_checks = 0, g_n_failed = 0;

void check(const std::string& name, bool ok, const std::string& detail = "")
{
    ++g_n_checks;
    if (!ok) ++g_n_failed;
    std::cout << (ok ? "PASS" : "FAIL") << "  " << name;
    if (!ok && !detail.empty()) std::cout << "   [" << detail << "]";
    std::cout << "\n";
}

constexpr double k_x0 = 500000.0, k_y0 = 5150000.0;   // UTM 32N, 46.5 N 9 E

struct valleys
{
    double length = 40000.0, width = 4000.0;
    double sea_x = std::numeric_limits<double>::infinity();   // nodata east of x0 + sea_x
    bool pit = false;                                         // a 100 m deep pit on the axis
};

struct landscape
{
    valleys v;
    std::vector<lsdtt::lsdtt_sizing_dem_request> asked;
    lsdtt::lsdtt_coordinate_transform to_utm = lsdtt::lsdtt_coordinate_transform::from_source_epsg(4326, wkt());
    lsdtt::lsdtt_coordinate_transform to_lonlat = lsdtt::lsdtt_coordinate_transform::from_epsg(wkt(), 4326);

    explicit landscape(const valleys& values) : v(values) {}

    static std::string wkt()
    {
        lsdtt::lsdtt_raster_meta m;
        m.set_crs_from_epsg(32632);
        return m.crs_wkt;
    }

    double z(double x, double y) const
    {
        const double u = v.length - std::fabs(x - k_x0 - v.length);
        const double w = std::fabs(std::remainder(y - k_y0, v.width));
        double out = 5000.0 + 0.002 * u + 0.1 * w;
        if (v.pit && std::fabs(x - k_x0 - 0.3 * v.length) < 400.0 && w < 400.0) out -= 100.0;
        return out;
    }

    lsdtt::lsdtt_raster_cpu operator()(const lsdtt::lsdtt_sizing_dem_request& q)
    {
        asked.push_back(q);
        double x_lo = 1e12, x_hi = -1e12, y_lo = 1e12, y_hi = -1e12;
        for (const double lon : {q.box.west, 0.5 * (q.box.west + q.box.east), q.box.east})
            for (const double lat : {q.box.south, q.box.north})
            {
                double x = lon, y = lat;
                to_utm.transform_in_place(x, y);
                x_lo = std::min(x_lo, x); x_hi = std::max(x_hi, x);
                y_lo = std::min(y_lo, y); y_hi = std::max(y_hi, y);
            }
        const double dx = q.grid_spacing_m;
        lsdtt::lsdtt_raster_meta m;
        m.cell_size = dx;
        // An axis runs through cell centres (x0 and y0 are half-way points).
        m.x_min = k_x0 - dx * (std::ceil((k_x0 - x_lo) / dx) + 0.5);
        m.y_min = k_y0 - dx * (std::ceil((k_y0 - y_lo) / dx) + 0.5);
        m.n_cols = static_cast<int>(std::ceil((x_hi - m.x_min) / dx));
        m.n_rows = static_cast<int>(std::ceil((y_hi - m.y_min) / dx));
        m.set_crs_from_epsg(32632);
        std::vector<float> data(static_cast<std::size_t>(m.n_rows) * m.n_cols, -9999.0f);
        std::vector<std::uint8_t> mask(data.size(), 0);
        for (int r = 0; r < m.n_rows; ++r)
            for (int c = 0; c < m.n_cols; ++c)
            {
                const double x = m.x_min + (c + 0.5) * dx, y = m.y_max() - (r + 0.5) * dx;
                double lon = x, lat = y;
                to_lonlat.transform_in_place(lon, lat);
                if (lon < q.box.west || lon > q.box.east || lat < q.box.south || lat > q.box.north ||
                    x > k_x0 + v.sea_x)
                    continue;
                const std::size_t i = static_cast<std::size_t>(r) * m.n_cols + c;
                data[i] = static_cast<float>(z(x, y));
                mask[i] = 1;
            }
        return lsdtt::lsdtt_raster_cpu(std::move(data), std::move(mask), m);
    }

    lsdtt::lsdtt_sizing_outlet outlet(double reported_km2) const
    {
        lsdtt::lsdtt_sizing_outlet p;
        p.longitude = k_x0;
        p.latitude = k_y0;
        to_lonlat.transform_in_place(p.longitude, p.latitude);
        p.reported_area_km2 = reported_km2;
        return p;
    }
};

// Distances (km) of a box's sides from the outlet: west, south, east, north.
struct reach { double w, s, e, n; };
reach reach_km(const lsdtt::lsdtt_lonlat_box& b, const lsdtt::lsdtt_sizing_outlet& p)
{
    const double ky = 111.32, kx = ky * std::cos(p.latitude * 3.14159265358979 / 180.0);
    return {(p.longitude - b.west) * kx, (p.latitude - b.south) * ky, (b.east - p.longitude) * kx,
            (b.north - p.latitude) * ky};
}
std::string text(const reach& r)
{
    return std::to_string(r.w) + " " + std::to_string(r.s) + " " + std::to_string(r.e) + " " + std::to_string(r.n);
}
bool about(double a, double b, double tol) { return std::fabs(a - b) <= tol; }

lsdtt::lsdtt_outlet_dem_size run(landscape& land, const lsdtt::lsdtt_sizing_outlet& p,
                                 const lsdtt::lsdtt_outlet_dem_sizing_options& o)
{
    return lsdtt::size_dem_for_outlet(p, o, [&](const lsdtt::lsdtt_sizing_dem_request& q) { return land(q); });
}

void test_long_basin_widens_one_side()
{
    landscape land({});
    const auto p = land.outlet(160.0);
    const auto z = run(land, p, {});
    // First half-width 1.5 sqrt(160) + 0.3 = 19.27 km, then 34.7, then 62.4:
    // the 40 km basin fits at the third try.
    check("long basin: complete", z.status == "complete", z.status + " " + z.detail);
    check("long basin: three DEMs, at 90 m",
          z.n_dems == 3 && z.located_grid_spacing_m == 90.0, std::to_string(z.n_dems));
    const reach first = reach_km(z.first_box, p), last = reach_km(land.asked.back().box, p);
    check("long basin: the first box is a square of 19.27 km",
          about(first.e, 19.27, 0.1) && about(first.n, 19.27, 0.1) && about(first.w, 19.27, 0.1), text(first));
    check("long basin: only the east side moved",
          about(last.w, first.w, 1e-6) && about(last.n, first.n, 1e-6) && about(last.s, first.s, 1e-6) &&
              about(last.e, 1.8 * 1.8 * first.e, 1e-6), text(last));
    check("long basin: the area is length x width", about(z.basin.area_ratio, 1.0, 0.03),
          std::to_string(z.basin.area_ratio));
    const reach b = reach_km(z.box, p);
    // Buffer 720 m; the snap radius (300 m) is added around the outlet.
    check("long basin: the final box is the basin and its buffer",
          b.e > 40.0 && b.e < 42.0 && b.n > 2.0 && b.n < 3.5 && b.s > 2.0 && b.s < 3.5 && b.w > 0.3 && b.w < 1.5,
          text(b));
}

void test_coarse_grid()
{
    landscape land({60000.0, 6000.0});
    const auto p = land.outlet(360.0);
    const auto z = run(land, p, {});
    bool all_coarse = true;
    for (const auto& q : land.asked) all_coarse = all_coarse && q.coarse && q.grid_spacing_m == 450.0;
    check("basin above 200 km^2: located on the 450 m grid only", z.status == "complete" && all_coarse,
          z.status + " " + z.detail);
    const reach b = reach_km(z.box, p);
    check("coarse grid: the box holds the basin", b.e > 60.0 && b.n > 3.0 && b.s > 3.0, text(b));

    // A tolerance the coarse grid cannot meet: the final grid decides.
    landscape wrong({60000.0, 6000.0});
    const auto q = wrong.outlet(250.0);
    const auto y = run(wrong, q, {});
    check("no match on the coarse grid: repeated on the final grid",
          wrong.asked.front().coarse && !wrong.asked.back().coarse && y.located_grid_spacing_m == 90.0);

    lsdtt::lsdtt_outlet_dem_sizing_options off;
    off.coarse_min_area_km2 = 0.0;
    landscape fine({60000.0, 6000.0});
    (void)run(fine, fine.outlet(360.0), off);
    check("outlet_coarse_locate_min_area_km2 0: never coarse", !fine.asked.front().coarse);
}

void test_pit_sea_and_areas()
{
    landscape pit({40000.0, 4000.0, std::numeric_limits<double>::infinity(), true});
    const auto with_pit = run(pit, pit.outlet(160.0), {});
    check("a pit on the trunk does not cut the basin short", about(with_pit.basin.area_ratio, 1.0, 0.03),
          std::to_string(with_pit.basin.area_ratio));

    // The sea cuts the basin 6 km from the outlet, well inside the 10 km box.
    landscape sea({40000.0, 4000.0, 6000.0});
    const auto p = sea.outlet(24.0);
    const auto at_sea = run(sea, p, {});
    check("a basin that ends at the sea is complete with one DEM",
          at_sea.status == "complete" && at_sea.n_dems == 1, at_sea.status + " " + at_sea.detail);

    // The channel at the outlet has 160 km^2: nothing near has 60 or 1000.
    landscape small({});
    const auto under = run(small, small.outlet(60.0), {});
    // Its first box (11.92 km) also gives a DEM whose only nodata is the
    // outermost ring, which fill_pits takes for a closed basin on its own.
    check("reported area too small: widened to the whole basin, then area_mismatch",
          under.status == "area_mismatch" && under.usable() && about(under.basin.dem_area_km2, 160.0, 5.0),
          under.status + " " + under.detail);
    landscape large({});
    const auto over = run(large, large.outlet(1000.0), {});
    check("reported area too large: area_mismatch", over.status == "area_mismatch",
          over.status + " " + over.detail);

    lsdtt::lsdtt_outlet_dem_sizing_options o;
    o.no_area_half_width_km = 45.0;
    landscape none({});
    const auto blank = run(none, none.outlet(std::numeric_limits<double>::quiet_NaN()), o);
    check("no reported area: prefetch_initial_radius_km, no area check",
          blank.status == "complete" && about(reach_km(blank.first_box, none.outlet(1.0)).e, 45.0, 0.1) &&
              std::isnan(blank.basin.area_ratio), blank.status + " " + blank.detail);
}

// The outlet is far from any channel of the reported size: widening cannot help.
void test_no_channel()
{
    landscape land({});
    auto p = land.outlet(160.0);
    p.latitude += 1.2 / 111.32;      // 1.2 km up the side of the valley
    const auto z = run(land, p, {});
    check("no channel of that size near the outlet: not_snapped, one DEM",
          z.status == "not_snapped" && z.n_dems == 1 && !z.usable(), z.status + " " + z.detail);

    // 12 km of a 60 km basin: the cut-off channel is below half the reported
    // area, which must widen the box, not give up.
    landscape cut({60000.0, 6000.0});
    lsdtt::lsdtt_outlet_dem_sizing_options o;
    o.area_factor = 0.5;
    const auto c = run(cut, cut.outlet(360.0), o);
    check("a first box far too small is widened to the whole basin",
          c.status == "complete" && about(c.basin.area_ratio, 1.0, 0.03), c.status + " " + c.detail);
}

void test_failures()
{
    lsdtt::lsdtt_outlet_dem_sizing_options one;
    one.max_passes = 1;
    landscape land({});
    const auto short_box = run(land, land.outlet(160.0), one);
    check("out of passes: incomplete, names the side, not usable",
          short_box.status == "incomplete" && !short_box.usable() &&
              short_box.detail.find(" east") != std::string::npos &&
              short_box.detail.find("west") == std::string::npos, short_box.detail);

    int calls = 0;
    const auto failed = lsdtt::size_dem_for_outlet(
        land.outlet(360.0), {}, [&](const lsdtt::lsdtt_sizing_dem_request&) -> lsdtt::lsdtt_raster_cpu
        { ++calls; throw std::runtime_error("no tiles here"); });
    check("a DEM that cannot be had: fetch_failed with the reason, asked for once",
          failed.status == "fetch_failed" && failed.detail == "no tiles here" && calls == 1);

    lsdtt::lsdtt_sizing_outlet bad;
    bad.longitude = 200.0;
    check("a coordinate off the globe: invalid_coordinate, nothing fetched",
          lsdtt::size_dem_for_outlet(bad, {}, [&](const lsdtt::lsdtt_sizing_dem_request& q) { return land(q); })
                  .status == "invalid_coordinate");

    lsdtt::lsdtt_lonlat_box box{170.0, 10.0, 180.0, 20.0};
    lsdtt::lsdtt_outlet_basin_extent e;
    e.reaches_east = true;
    check("a side at the globe's limit cannot move", !lsdtt::widen_reached_sides(box, e, 175.0, 15.0, 1.8));

    std::string message;
    lsdtt::lsdtt_outlet_dem_sizing_options wrong;
    wrong.expand_factor = 1.0;
    try { lsdtt::check_outlet_dem_sizing_options(wrong); }
    catch (const std::invalid_argument& x) { message = x.what(); }
    check("a bad option names its parameter", message.find("prefetch_expand_factor") != std::string::npos, message);
}

// One DEM, two outlets: the nested one is measured on its own basin.
void test_shared_dem()
{
    landscape land({});
    const lsdtt::lsdtt_lonlat_box box = lsdtt::box_around_point(land.outlet(1.0).longitude,
                                                                land.outlet(1.0).latitude, 45.0);
    const lsdtt::lsdtt_outlet_basin_dem dem(land({box, 90.0, 1, false}), box);
    lsdtt::lsdtt_sizing_outlet upper;
    upper.longitude = k_x0 + 30015.0;
    upper.latitude = k_y0;
    land.to_lonlat.transform_in_place(upper.longitude, upper.latitude);
    upper.reported_area_km2 = 40.0;
    const auto whole = dem.measure(land.outlet(160.0), {}), nested = dem.measure(upper, {});
    check("shared DEM: both basins complete with their own areas",
          whole.status == "complete" && nested.status == "complete" && about(whole.area_ratio, 1.0, 0.03) &&
              about(nested.area_ratio, 1.0, 0.05), nested.status + " " + nested.detail);
    check("shared DEM: the nested basin's box starts at its own outlet",
          nested.basin_box.west > whole.basin_box.west + 0.3 &&
              about(nested.basin_box.east, whole.basin_box.east, 0.01));
}

lsdtt::lsdtt_outlet_bounds_record record(int id, double w, double s, double e, double n)
{
    lsdtt::lsdtt_outlet_bounds_record r;
    r.point_id = id;
    r.status = "ok";
    r.west = w; r.south = s; r.east = e; r.north = n;
    return r;
}

void test_grouping()
{
    lsdtt::lsdtt_dem_grouping_options o;
    o.max_final_dem_area_km2 = 5000.0;
    // 1 degree is about 111 km here: record 2 (2 x 2 deg, ~49,000 km^2) is above the limit.
    const std::vector<lsdtt::lsdtt_outlet_bounds_record> records = {
        record(1, 10.5, 0.5, 10.7, 0.7),     // inside record 2
        record(2, 10.0, 0.0, 12.0, 2.0),
        record(3, 20.0, 0.0, 20.3, 0.3),
        record(4, 20.1, 0.1, 20.4, 0.4),     // overlaps 3
        record(5, 21.5, 0.0, 21.7, 0.2),     // far from 3 and 4
        record(6, 10.9, 1.9, 11.1, 2.1)};    // sticks out of 2, which is full
    const auto g = lsdtt::group_basin_boxes(records, o);
    check("grouping: four groups", g.size() == 4, std::to_string(g.size()));
    if (g.size() != 4) return;
    check("grouping: a nested basin shares a DEM above the area limit",
          g[0].record_indices == std::vector<std::size_t>({0, 1}) && g[0].west == 10.0 && g[0].north == 2.0);
    bool pair = false, alone5 = false, alone6 = false;
    for (const auto& x : g)
    {
        pair = pair || (x.record_indices == std::vector<std::size_t>({2, 3}) && x.west == 20.0 && x.east == 20.4);
        alone5 = alone5 || x.record_indices == std::vector<std::size_t>({4});
        alone6 = alone6 || x.record_indices == std::vector<std::size_t>({5});
    }
    check("grouping: overlapping basins share one DEM", pair);
    check("grouping: a distant basin gets its own DEM", alone5);
    check("grouping: a basin that would enlarge a full group gets its own DEM", alone6);

    o.max_basins_per_dem = 1;
    check("grouping: max_basins_per_dem 1 gives one DEM per basin",
          lsdtt::group_basin_boxes(records, o).size() == 6);
    auto partly = records;
    partly[1].status = "not_snapped";
    o.max_basins_per_dem = 0;
    std::size_t n = 0;
    for (const auto& x : lsdtt::group_basin_boxes(partly, o)) n += x.record_indices.size();
    check("grouping: records without a box are left out", n == 5);
}
} // namespace

int main()
{
    lsdtt::gdal_init();
    test_long_basin_widens_one_side();
    test_coarse_grid();
    test_pit_sea_and_areas();
    test_no_channel();
    test_failures();
    test_shared_dem();
    test_grouping();
    std::cout << "\n" << g_n_checks - g_n_failed << " / " << g_n_checks << " checks passed\n";
    return g_n_failed == 0 ? 0 : 1;
}
