// test_sample_basin_characterisation.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Stage S0 of docs/plan_docs/plan_sample_basin_consolidation.md: pin what
// every "point -> snapped outlet -> basin" path does TODAY, before they are
// merged into one sample-basin layer.
//
// WHAT IS PINNED. For each configuration below, on two analytic fixtures
// (sample_basin_fixtures.hpp: the V valley and the T valley), one row per
// input sample: status, outlet row/col, basin pixels, search radius, and
// whether the basin is complete. The rows are compared with a frozen CSV
// (tests/expected/sample_basins/characterisation.csv). The refactor stages
// must leave every row unchanged, except the rows decision D4 (min search
// radius 0 everywhere) is expected to change, which this driver lists.
//
// LIBRARY PATHS are called directly:
//   lib_sample_basins_*     delineate_sample_basins (lsdtt_sample_basins_cpu)
//   lib_outlet_resolution_* resolve_outlet_flats_from_file (CSV written here)
//   lib_basin_stats_*       compute_basin_stats (snapping + outcome only)
// CLI-INLINE PATHS are reproduced by the exact entry point and options each
// CLI uses (taken from the source on 2026-12-11); a CLI-level pin is added
// in front of each CLI's own migration commit (plan S4/S5):
//   basin_outlet_*          snap_pixel_by_method, min 0, max 25 (the
//                           basin_outlet_* defaults: basin-extraction,
//                           basin-surface-metrics, distributed-hydrology,
//                           divide-migration, ridgeline-analysis,
//                           channel-network-analysis)
//   cosmo_tool_prediction   expanding square, min 1, max 8
//   cosmo_landslides        expanding square, min 0, max 25
//   cosmo_storage           expanding square, min 1, max 3
//   py_crn_invert           expanding square, min 0 (radius is an argument;
//                           8 used here, the cosmo-tool default)
//
// ASSERTED (from the V valley's construction, not from the frozen file):
//   * min radius 0 leaves a sample on a channel floor cell where it is;
//     min radius 1 moves it one column downstream (ring-1 tie between the
//     two floor neighbours goes to the larger contributing area), adding 21
//     basin pixels;
//   * on (10, 1) that move lands on (10, 0), whose basin reaches the open
//     edge: complete becomes 0;
//   * a sample 3 rows off the floor snaps with radius >= 3 and fails with 2.
//
// MEASURED (printed, not asserted): per fixture, how many samples change
// outlet between min radius 0 and 1; the same for the cosmo oracle's sample
// (TINY1 on tiny_dem.asc, flow built as lsdtt-cosmo-tool builds it: fill_pits
// at 1e-4, boundary "oooo", threshold 2, radius 3).
//
// Usage: lsdtt-test-sample-basin-characterisation <work_dir> <expected_csv> <test_data_dir>
//        lsdtt-test-sample-basin-characterisation --freeze <work_dir> <expected_csv> <test_data_dir>
// -----------------------------------------------------------------------------

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "../../src/core/lsdtt_data_loader.hpp"
#include "../../src/core/lsdtt_flow_base.hpp"
#include "../../src/core/lsdtt_gdal_init.hpp"
#include "../../src/core/lsdtt_point_input.hpp"
#include "../../src/core/lsdtt_vector_utils.hpp"
#include "../../src/cpu/lsdtt_basin_cpu.hpp"
#include "../../src/cpu/lsdtt_basin_stats_cpu.hpp"
#include "../../src/cpu/lsdtt_flow_snapping_cpu.hpp"
#include "../../src/cpu/lsdtt_outlet_resolution_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_flow_preprocessing_cpu.hpp"
#include "../../src/cpu/lsdtt_sample_basins_cpu.hpp"
#include "sample_basin_fixtures.hpp"

namespace
{

using namespace lsdtt_test_fixtures;

int g_n_checks = 0;
int g_n_failed = 0;

void check(const std::string& name, bool ok, const std::string& detail = "")
{
    ++g_n_checks;
    if (!ok) ++g_n_failed;
    std::cout << (ok ? "PASS" : "FAIL") << "  " << name;
    if (!ok && !detail.empty()) std::cout << "   [" << detail << "]";
    std::cout << "\n";
}

const double k_nan = std::numeric_limits<double>::quiet_NaN();

// ---------------------------------------------------------------------------
// Fixtures and samples
// ---------------------------------------------------------------------------
struct sample_spec
{
    std::string label;
    int row = -1, col = -1;           // row -1: off the grid
    double reported_area_m2 = k_nan;  // NaN: none
};

struct fixture
{
    std::string name;
    int threshold = 100;
    lsdtt::lsdtt_raster_cpu dem;
    lsdtt::lsdtt_flowinfo flow;
    std::vector<sample_spec> samples;
};

const double k_x_min = 500000.0, k_y_min = 5000000.0;

double cell_area_m2(const lsdtt::lsdtt_flowinfo& f, int r, int c)
{
    return static_cast<double>(f.s_vector_size(f.flat_index(r, c))) * k_valley_dx * k_valley_dx;
}

fixture make_v_fixture()
{
    lsdtt::lsdtt_raster_cpu dem = make_valley(k_x_min, k_y_min, false);
    lsdtt::lsdtt_flowinfo flow = valley_flow(dem);
    const int fl = k_valley_floor;
    std::vector<sample_spec> s = {
        {"floor_c20", fl, 20, valley_floor_area_m2(20)},
        {"floor_c1", fl, 1, valley_floor_area_m2(1)},
        {"off1_c20", fl - 1, 20, valley_floor_area_m2(20)},
        {"off3_c30", fl - 3, 30, valley_floor_area_m2(30)},
        {"off8_c30", fl - 8, 30, valley_floor_area_m2(30)},
        {"head_c58", fl, 58, k_nan},
        {"edge_c0", fl, 0, valley_floor_area_m2(0)},
        {"outside", -1, -1, k_nan},
    };
    return {"v_valley", 100, std::move(dem), std::move(flow), std::move(s)};
}

fixture make_t_fixture()
{
    lsdtt::lsdtt_raster_cpu dem = make_valley(k_x_min, k_y_min, true);
    lsdtt::lsdtt_flowinfo flow = valley_flow(dem);
    const int fl = k_valley_floor;
    // Reported areas are those of the intended target cell, read from the
    // routing (the T valley has no closed form for them).
    std::vector<sample_spec> s = {
        {"trunk_c20", fl, 20, cell_area_m2(flow, fl, 20)},
        {"trunk_c40", fl, 40, cell_area_m2(flow, fl, 40)},
        {"trib_r5", 5, 30, cell_area_m2(flow, 5, 30)},
        {"trib_off1_r5", 5, 31, cell_area_m2(flow, 5, 30)},
        {"confluence_r9_c29", fl - 1, 29, cell_area_m2(flow, fl - 1, 30)},
        {"trib_head_r1", 1, 30, cell_area_m2(flow, 1, 30)},
        {"far_r0_c10", 0, 10, k_nan},
        {"outside", -1, -1, k_nan},
    };
    return {"t_valley", 30, std::move(dem), std::move(flow), std::move(s)};
}

lsdtt::lsdtt_input_point input_point(const fixture& f, const sample_spec& s)
{
    lsdtt::lsdtt_input_point p;
    if (s.row < 0)
    {
        p.status = lsdtt::lsdtt_point_input_status::outside_raster_extent;
        return p;
    }
    const auto& m = f.dem.get_meta();
    p.status = lsdtt::lsdtt_point_input_status::success;
    p.row = s.row;
    p.col = s.col;
    p.flat = f.flow.flat_index(s.row, s.col);
    p.x = m.x_min + (s.col + 0.5) * m.cell_size;
    p.y = m.y_min + (m.n_rows - s.row - 0.5) * m.cell_size;
    return p;
}

// ---------------------------------------------------------------------------
// One result row
// ---------------------------------------------------------------------------
struct row_result
{
    std::string fixture, config, sample, status;
    int outlet_row = -1, outlet_col = -1;
    std::int64_t basin_pixels = -1;
    int search_radius = -1;
    int complete = -1;   // -1: no basin
};

std::string row_key(const row_result& r) { return r.fixture + "|" + r.config + "|" + r.sample; }

std::string row_line(const row_result& r)
{
    std::ostringstream o;
    o << r.fixture << "," << r.config << "," << r.sample << "," << r.status << "," << r.outlet_row << ","
      << r.outlet_col << "," << r.basin_pixels << "," << r.search_radius << "," << r.complete;
    return o.str();
}

const char* k_header = "fixture,config,sample,status,outlet_row,outlet_col,basin_pixels,search_radius,complete";

void fill_basin(const fixture& f, std::int64_t flat, row_result& r)
{
    r.outlet_row = static_cast<int>(flat / f.dem.get_meta().n_cols);
    r.outlet_col = static_cast<int>(flat % f.dem.get_meta().n_cols);
    const lsdtt::lsdtt_basin_cpu basin(flat, f.flow);
    r.basin_pixels = static_cast<std::int64_t>(basin.get_number_of_basin_pixels());
    r.complete = basin.check_basin_completeness() ? 1 : 0;
}

// ---------------------------------------------------------------------------
// CLI-inline configurations: the exact entry point and options
// ---------------------------------------------------------------------------
struct inline_config
{
    std::string id;
    bool by_method;        // snap_pixel_by_method (path 9) vs the expanding-square function (cosmo)
    std::string method;    // for by_method
    int min_radius, max_radius;
};

const std::vector<inline_config> k_inline = {
    {"basin_outlet_downstream", true, "downstream", 0, 25},
    {"basin_outlet_expanding_square", true, "expanding_square", 0, 25},
    {"basin_outlet_largest_area", true, "largest_area", 0, 25},
    {"cosmo_tool_prediction", false, "", 1, 8},
    {"cosmo_landslides", false, "", 0, 25},
    {"cosmo_storage", false, "", 1, 3},
    {"py_crn_invert", false, "", 0, 8},
};

row_result run_inline(const fixture& f, const sample_spec& s, const inline_config& c)
{
    row_result r{f.name, c.id, s.label, "", -1, -1, -1, -1, -1};
    if (s.row < 0) { r.status = "outside_dem"; return r; }
    lsdtt::lsdtt_square_snap_options sq;
    sq.contributing_pixels_threshold = static_cast<std::uint64_t>(f.threshold);
    sq.min_search_radius_pixels = c.min_radius;
    sq.max_search_radius_pixels = c.max_radius;
    lsdtt::lsdtt_downstream_snap_options ds;
    ds.contributing_pixels_threshold = static_cast<std::uint64_t>(f.threshold);
    const lsdtt::lsdtt_snap_result sr =
        c.by_method ? lsdtt::snap_pixel_by_method(f.flow, s.row, s.col, c.method, sq, ds)
                    : lsdtt::snap_pixel_to_contributing_pixels_threshold_expanding_square(f.flow, s.row, s.col, sq);
    if (sr.status != lsdtt::lsdtt_snap_status::success || sr.snapped_flat < 0)
    {
        r.status = std::string("snap_failed:") + lsdtt::snap_status_to_string(sr.status);
        return r;
    }
    r.status = "ok";
    r.search_radius = sr.search_radius_pixels;
    fill_basin(f, sr.snapped_flat, r);
    return r;
}

// ---------------------------------------------------------------------------
// Library paths
// ---------------------------------------------------------------------------
std::vector<row_result> run_sample_basins(const fixture& f, const std::string& method)
{
    std::vector<lsdtt::lsdtt_basin_sample> samples;
    for (const auto& s : f.samples)
    {
        lsdtt::lsdtt_basin_sample b;
        b.sample_id = s.label;
        b.id_values = {s.label};
        b.coordinate_decimals = 9;
        b.reported_area_m2 = s.reported_area_m2;
        b.point = input_point(f, s);
        samples.push_back(b);
    }
    lsdtt::lsdtt_sample_basin_options o;   // defaults: 300 m, tolerance 1.25, keep
    o.snapping_method = method;
    o.channel_threshold_pixels = static_cast<std::uint64_t>(f.threshold);
    o.area_mismatch_excludes = false;
    const lsdtt::lsdtt_sample_basins_result res = lsdtt::delineate_sample_basins(f.flow, samples, o, nullptr);
    std::vector<row_result> out;
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        row_result r{f.name, "lib_sample_basins_" + method, f.samples[i].label, samples[i].status,
                     -1, -1, -1, -1, -1};
        const auto& b = res.basins[i];
        if (b.outlet_flat >= 0)
        {
            fill_basin(f, b.outlet_flat, r);
            r.search_radius = b.snap_max_search_radius_pixels;   // the radius allowed, not the ring reached
        }
        out.push_back(r);
    }
    return out;
}

std::vector<row_result> run_outlet_resolution(const fixture& f, const std::string& method, int min_radius,
                                              const std::string& config, const std::string& work_dir,
                                              int max_radius = 25)
{
    // The points as a lat/lon CSV, as a user would supply them.
    const auto& m = f.dem.get_meta();
    const lsdtt::lsdtt_coordinate_transform to_ll = lsdtt::lsdtt_coordinate_transform::from_epsg(m.crs_wkt, 4326);
    const std::string path = work_dir + "/" + f.name + "_outlets.csv";
    {
        std::ofstream o(path);
        o << "label,latitude,longitude\n" << std::setprecision(12);
        for (const auto& s : f.samples)
        {
            if (s.row < 0) { o << s.label << ",0.5,0.5\n"; continue; }
            const lsdtt::lsdtt_lonlat ll = lsdtt::cell_center_to_lonlat(m, s.row, s.col, to_ll);
            o << s.label << "," << ll.latitude << "," << ll.longitude << "\n";
        }
    }
    lsdtt::outlet_resolution_options ro;
    ro.snapping_method = method;
    ro.square_snap.contributing_pixels_threshold = static_cast<std::uint64_t>(f.threshold);
    ro.square_snap.min_search_radius_pixels = min_radius;
    ro.square_snap.max_search_radius_pixels = max_radius;
    ro.downstream_snap.contributing_pixels_threshold = static_cast<std::uint64_t>(f.threshold);
    lsdtt::outlet_resolution_report rep;
    const std::vector<std::int64_t> flats = lsdtt::resolve_outlet_flats_from_file(f.dem, f.flow, path, ro, rep);
    // Kept points come back in input order; the dropped ones are named by point_id.
    const std::vector<lsdtt::lsdtt_input_point> pts = lsdtt::load_points_in_raster_crs(path, m);
    const std::set<std::int32_t> dropped(rep.unsnappable_point_ids.begin(), rep.unsnappable_point_ids.end());
    std::vector<row_result> out;
    std::size_t next = 0;
    for (std::size_t i = 0; i < f.samples.size(); ++i)
    {
        row_result r{f.name, config, f.samples[i].label, "", -1, -1, -1, -1, -1};
        if (i >= pts.size() || dropped.count(pts[i].point_id))
            r.status = "dropped";
        else if (next < flats.size())
        {
            r.status = "ok";
            fill_basin(f, flats[next++], r);
        }
        else
            r.status = "missing";
        out.push_back(r);
    }
    // The report itself: input counts by reason and the dropped point ids, in order.
    std::ostringstream st;
    const auto& is = rep.input_summary;
    st << "transform_failed=" << is.transform_failed << ";unsupported_geom=" << is.unsupported_geom
       << ";outside_raster=" << is.outside_raster << ";empty_geometry=" << is.empty_geometry
       << ";missing_source_crs=" << is.missing_source_crs << ";unsnappable=";
    for (std::size_t k = 0; k < rep.unsnappable_point_ids.size(); ++k)
        st << (k ? ";" : "") << rep.unsnappable_point_ids[k];
    out.push_back(row_result{f.name, config, "__report__", st.str(), -1, -1, static_cast<std::int64_t>(flats.size()),
                             -1, rep.from_file ? 1 : 0});
    return out;
}

const char* outcome_name(lsdtt::basin_stats_outcome o)
{
    switch (o)
    {
        case lsdtt::basin_stats_outcome::success: return "ok";
        case lsdtt::basin_stats_outcome::point_not_mapped: return "point_not_mapped";
        case lsdtt::basin_stats_outcome::snap_failed: return "snap_failed";
        case lsdtt::basin_stats_outcome::invalid_flow_pixel: return "invalid_flow_pixel";
        case lsdtt::basin_stats_outcome::rejected_nodata_edge: return "rejected_nodata_edge";
        case lsdtt::basin_stats_outcome::no_valid_pixels: return "no_valid_pixels";
        case lsdtt::basin_stats_outcome::failed: return "failed";
    }
    return "?";
}

std::vector<row_result> run_basin_stats(const fixture& f, const std::string& method, int min_radius = 0,
                                        int max_radius = 25, const std::string& suffix = "")
{
    std::vector<lsdtt::lsdtt_input_point> pts;
    for (std::size_t i = 0; i < f.samples.size(); ++i)
    {
        lsdtt::lsdtt_input_point p = input_point(f, f.samples[i]);
        p.point_id = static_cast<std::int32_t>(i);
        pts.push_back(p);
    }
    lsdtt::basin_stats_options o;
    o.snapping_method = method;
    o.square_snap.contributing_pixels_threshold = static_cast<std::uint64_t>(f.threshold);
    o.square_snap.min_search_radius_pixels = min_radius;
    o.square_snap.max_search_radius_pixels = max_radius;
    o.downstream_snap.contributing_pixels_threshold = static_cast<std::uint64_t>(f.threshold);
    // Only the snapping and the outcome are pinned: the DEM stands in for
    // the gradient and flow-distance rasters, and there is no transform.
    const lsdtt::lsdtt_coordinate_transform none;
    const auto res = lsdtt::compute_basin_stats(f.flow, f.dem, f.dem, f.dem, nullptr, none, pts, o);
    std::vector<row_result> out;
    for (std::size_t i = 0; i < f.samples.size(); ++i)
    {
        row_result r{f.name, "lib_basin_stats_" + method + suffix, f.samples[i].label, "", -1, -1, -1, -1, -1};
        const auto& b = res.at(i);
        r.status = outcome_name(b.outcome);
        // Everything the CLI reports per outlet, and the record's location fields.
        std::ostringstream d;
        d << std::setprecision(12) << "snap_ran=" << b.snap_ran;
        if (b.snap_ran)
            d << ";snap=" << lsdtt::snap_status_to_string(b.snap.status) << ";steps=" << b.snap.downstream_steps
              << ";contrib=" << b.snap.snapped_contributing_pixels << ";in=" << b.snap.input_row << ","
              << b.snap.input_col;
        if (b.outcome == lsdtt::basin_stats_outcome::success)
            d << ";x=" << b.record.outlet_x << ";y=" << b.record.outlet_y << ";n=" << b.record.n_pixels
              << ";edge=" << b.record.nodata_on_edge << ";cx=" << b.record.centroid_x << ";cy="
              << b.record.centroid_y << ";s50=" << b.record.slope_50th << ";id=" << b.record.basin_id;
        if (!b.message.empty()) d << ";msg=" << (b.outcome == lsdtt::basin_stats_outcome::failed ? "set" : b.message);
        r.status += "|" + d.str();
        std::int64_t flat = -1;
        if (b.outcome == lsdtt::basin_stats_outcome::success) flat = b.record.outlet_flat;
        else if (b.snap_ran && b.snap.status == lsdtt::lsdtt_snap_status::success) flat = b.snap.snapped_flat;
        if (flat >= 0) fill_basin(f, flat, r);
        if (b.snap_ran) r.search_radius = b.snap.search_radius_pixels;
        out.push_back(r);
    }
    return out;
}

// ---------------------------------------------------------------------------
// All rows
// ---------------------------------------------------------------------------
std::vector<row_result> all_rows(const std::vector<const fixture*>& fixtures, const std::string& work_dir)
{
    std::vector<row_result> rows;
    for (const fixture* f : fixtures)
    {
        for (const std::string m : {"reported_area", "expanding_square"})
            for (auto& r : run_sample_basins(*f, m)) rows.push_back(r);
        for (const std::string m : {"downstream", "expanding_square", "largest_area", "none"})
            for (auto& r : run_outlet_resolution(*f, m, 0, "lib_outlet_resolution_" + m, work_dir))
                rows.push_back(r);
        for (auto& r : run_outlet_resolution(*f, "expanding_square", 1, "lib_outlet_resolution_expanding_square_min1",
                                             work_dir))
            rows.push_back(r);
        // A radius of 2 px: snap failures among the dropped ids, in input order.
        for (auto& r : run_outlet_resolution(*f, "expanding_square", 0, "lib_outlet_resolution_expanding_square_r2",
                                             work_dir, 2))
            rows.push_back(r);
        for (const std::string m : {"downstream", "expanding_square", "largest_area", "none"})
            for (auto& r : run_basin_stats(*f, m)) rows.push_back(r);
        for (auto& r : run_basin_stats(*f, "expanding_square", 1, 25, "_min1")) rows.push_back(r);
        for (auto& r : run_basin_stats(*f, "expanding_square", 0, 2, "_r2")) rows.push_back(r);
        for (auto& r : run_basin_stats(*f, "expanding_square", 3, 2, "_min_above_max")) rows.push_back(r);
        for (const auto& c : k_inline)
            for (const auto& s : f->samples) rows.push_back(run_inline(*f, s, c));
    }
    return rows;
}

// ---------------------------------------------------------------------------
// Construction checks (V valley)
// ---------------------------------------------------------------------------
void construction_checks(const fixture& v)
{
    auto snap = [&](int r, int c, int min_r, int max_r) {
        lsdtt::lsdtt_square_snap_options sq;
        sq.contributing_pixels_threshold = 100;
        sq.min_search_radius_pixels = min_r;
        sq.max_search_radius_pixels = max_r;
        return lsdtt::snap_pixel_to_contributing_pixels_threshold_expanding_square(v.flow, r, c, sq);
    };
    const int fl = k_valley_floor;
    const auto s0 = snap(fl, 20, 0, 8), s1 = snap(fl, 20, 1, 8);
    check("V: min radius 0 keeps a floor sample on its own cell (10, 20)",
          s0.status == lsdtt::lsdtt_snap_status::success && s0.snapped_row == fl && s0.snapped_col == 20);
    check("V: min radius 1 moves it one column downstream to (10, 19), +21 basin pixels",
          s1.status == lsdtt::lsdtt_snap_status::success && s1.snapped_row == fl && s1.snapped_col == 19 &&
              v.flow.s_vector_size(s1.snapped_flat) == valley_floor_pixels(20) + 21,
          std::to_string(s1.snapped_row) + "," + std::to_string(s1.snapped_col));
    const auto e1 = snap(fl, 1, 1, 8);
    const bool e1_ok = e1.status == lsdtt::lsdtt_snap_status::success && e1.snapped_col == 0;
    check("V: from (10, 1), min radius 1 lands on (10, 0), whose basin is cut by the open edge", e1_ok &&
          !lsdtt::lsdtt_basin_cpu(e1.snapped_flat, v.flow).check_basin_completeness() &&
          lsdtt::lsdtt_basin_cpu(v.flow.flat_index(fl, 1), v.flow).check_basin_completeness());
    const auto o3 = snap(fl - 3, 30, 0, 3), o2 = snap(fl - 3, 30, 0, 2);
    check("V: 3 rows off the floor snaps to (10, 30) with radius 3 and fails with radius 2",
          o3.status == lsdtt::lsdtt_snap_status::success && o3.snapped_row == fl && o3.snapped_col == 30 &&
              o2.status != lsdtt::lsdtt_snap_status::success);
}

// ---------------------------------------------------------------------------
// resolve_outlet_flats_from_file contract (plan S2)
// ---------------------------------------------------------------------------
void outlet_resolution_checks(const fixture& v, const std::string& work_dir)
{
    (void)run_outlet_resolution(v, "downstream", 0, "contract", work_dir);   // writes the CSV
    const std::string path = work_dir + "/" + v.name + "_outlets.csv";
    auto resolve = [&](const std::string& method, int min_r, int max_r) {
        lsdtt::outlet_resolution_options ro;
        ro.snapping_method = method;
        ro.square_snap.contributing_pixels_threshold = 100;
        ro.square_snap.min_search_radius_pixels = min_r;
        ro.square_snap.max_search_radius_pixels = max_r;
        ro.downstream_snap.contributing_pixels_threshold = 100;
        lsdtt::outlet_resolution_report rep;
        return lsdtt::resolve_outlet_flats_from_file(v.dem, v.flow, path, ro, rep);
    };
    auto message = [&](const std::string& method, int min_r, int max_r) -> std::string {
        try { (void)resolve(method, min_r, max_r); }
        catch (const std::invalid_argument& e) { return e.what(); }
        catch (const std::exception& e) { return std::string("other exception: ") + e.what(); }
        return "";
    };
    check("outlet resolution: an unknown method is refused, naming basin_outlet_snapping_method",
          message("Downstream", 0, 25).find("basin_outlet_snapping_method") != std::string::npos);
    check("outlet resolution: a minimum radius above the maximum is no error for downstream / none / largest_area",
          message("downstream", 5, 2).empty() && message("none", 5, 2).empty() &&
              message("largest_area", 5, 2).empty() && resolve("downstream", 5, 2) == resolve("downstream", 0, 2));
    check("outlet resolution: ... but is refused for expanding_square",
          message("expanding_square", 3, 2).find("below the minimum search radius") != std::string::npos);

    // The per-point snap report (write_basin_outlet_snap_csv, D6).
    std::vector<lsdtt::lsdtt_input_point> pts;
    for (std::size_t i = 0; i < v.samples.size(); ++i)
    {
        pts.push_back(input_point(v, v.samples[i]));
        pts.back().point_id = static_cast<std::int32_t>(i);
    }
    lsdtt::outlet_resolution_options ro;
    ro.snapping_method = "expanding_square";
    ro.square_snap.contributing_pixels_threshold = 100;
    ro.square_snap.max_search_radius_pixels = 2;
    const std::vector<lsdtt::lsdtt_snap_result> snaps = lsdtt::snap_outlet_points(v.flow, pts, ro);
    auto read_rows = [](const std::string& path) {
        std::vector<std::vector<std::string>> rows;
        std::ifstream in(path);
        std::string line;
        while (std::getline(in, line))
        {
            std::vector<std::string> f;
            std::stringstream ss(line);
            std::string c;
            while (std::getline(ss, c, ',')) f.push_back(c);
            if (!line.empty() && line.back() == ',') f.emplace_back();
            rows.push_back(f);
        }
        return rows;
    };
    const std::string rpath = work_dir + "/snap_report.csv";
    lsdtt::write_outlet_snap_csv(rpath, v.flow, pts, snaps, "expanding_square");
    const auto rows = read_rows(rpath);
    bool shape = rows.size() == pts.size() + 1;
    for (const auto& r : rows) shape = shape && r.size() == 21;
    check("snap report: a header and one 21-column row per point", shape);
    bool outcomes = shape;
    bool snapped_ok = shape;
    for (std::size_t i = 0; shape && i < pts.size(); ++i)
    {
        const auto& r = rows[i + 1];
        const std::string want =
            pts[i].status != lsdtt::lsdtt_point_input_status::success ? "not_on_grid"
            : snaps[i].status == lsdtt::lsdtt_snap_status::success  ? "snapped"
                                                                     : "snap_failed";
        outcomes = outcomes && r[0] == std::to_string(i) && r[10] == want &&
                   (want == "snapped") == !r[12].empty() && (want == "not_on_grid") == r[7].empty();
        if (want == "snapped")
        {
            const double sx = v.dem.get_meta().x_min + (snaps[i].snapped_col + 0.5) * 100.0;
            const double sy = v.dem.get_meta().y_min + (v.dem.get_meta().n_rows - snaps[i].snapped_row - 0.5) * 100.0;
            snapped_ok = snapped_ok && std::stoi(r[12]) == snaps[i].snapped_row &&
                         std::stoi(r[13]) == snaps[i].snapped_col &&
                         std::fabs(std::stod(r[16]) - std::hypot(sx - pts[i].x, sy - pts[i].y)) < 1e-6;
        }
    }
    check("snap report: outcome per point (snapped / snap_failed / not_on_grid), snapped cells blank unless snapped",
          outcomes);
    check("snap report: snapped row/col and the distance moved", snapped_ok);
    lsdtt::write_outlet_snap_csv(rpath, v.flow, pts, {}, "none");
    const auto none_rows = read_rows(rpath);
    bool not_snapped = none_rows.size() == pts.size() + 1;
    for (std::size_t i = 0; not_snapped && i < pts.size(); ++i)
        not_snapped = none_rows[i + 1][10] == (pts[i].status == lsdtt::lsdtt_point_input_status::success
                                                   ? "not_snapped" : "not_on_grid");
    check("snap report: no snap results = not_snapped (method none, mapped pixel used)", not_snapped);
    bool threw = false;
    try { lsdtt::write_outlet_snap_csv(rpath, v.flow, pts, {snaps[0]}, "expanding_square"); }
    catch (const std::invalid_argument&) { threw = true; }
    check("snap report: snap results not matching the points are refused", threw);
}

// ---------------------------------------------------------------------------
// D4 measurement
// ---------------------------------------------------------------------------
void measure_min_radius(const fixture& f, int max_radius)
{
    int n = 0, changed = 0;
    std::ostringstream which;
    for (const auto& s : f.samples)
    {
        if (s.row < 0) continue;
        lsdtt::lsdtt_square_snap_options sq;
        sq.contributing_pixels_threshold = static_cast<std::uint64_t>(f.threshold);
        sq.max_search_radius_pixels = max_radius;
        sq.min_search_radius_pixels = 0;
        const auto a = lsdtt::snap_pixel_to_contributing_pixels_threshold_expanding_square(f.flow, s.row, s.col, sq);
        sq.min_search_radius_pixels = 1;
        const auto b = lsdtt::snap_pixel_to_contributing_pixels_threshold_expanding_square(f.flow, s.row, s.col, sq);
        ++n;
        if (a.snapped_flat != b.snapped_flat)
        {
            ++changed;
            which << " " << s.label;
        }
    }
    std::cout << "MEASURED " << f.name << " max radius " << max_radius << ": " << changed << " of " << n
              << " in-grid samples change outlet between min radius 0 and 1:" << which.str() << "\n";
}

void measure_cosmo_oracle(const std::string& data_dir)
{
    lsdtt::lsdtt_data_loader ld;
    ld.open_raster(data_dir + "/tiny_dem.asc");
    const lsdtt::lsdtt_raster_cpu dem(ld);
    const lsdtt::lsdtt_raster_cpu filled = lsdtt::fill_pits(dem, 0.0001f);
    lsdtt::lsdtt_flowinfo_options fo;
    fo.boundary_conditions = "oooo";
    fo.build_s_vector = true;
    const auto flow = lsdtt::make_flow_base(filled.get_data_array(), filled.get_mask_array(), filled.get_meta(), fo);
    const auto pts =
        lsdtt::load_csv_latitude_longitude_points_in_raster_crs(data_dir + "/cosmo_tiny_points.csv", dem.get_meta());
    for (const auto& p : pts)
    {
        if (p.status != lsdtt::lsdtt_point_input_status::success)
        {
            std::cout << "MEASURED cosmo oracle sample " << p.point_id << ": not on the grid\n";
            continue;
        }
        lsdtt::lsdtt_square_snap_options sq;
        sq.contributing_pixels_threshold = 2;
        sq.max_search_radius_pixels = 3;
        sq.min_search_radius_pixels = 0;
        const auto a = lsdtt::snap_pixel_to_contributing_pixels_threshold_expanding_square(*flow, p.row, p.col, sq);
        sq.min_search_radius_pixels = 1;
        const auto b = lsdtt::snap_pixel_to_contributing_pixels_threshold_expanding_square(*flow, p.row, p.col, sq);
        std::cout << "MEASURED cosmo oracle sample " << p.point_id << " at (" << p.row << ", " << p.col
                  << ", contributing " << flow->s_vector_size(flow->flat_index(p.row, p.col))
                  << "): min 0 -> (" << a.snapped_row << ", " << a.snapped_col << ", basin "
                  << a.snapped_contributing_pixels << " px), min 1 -> (" << b.snapped_row << ", " << b.snapped_col
                  << ", basin " << b.snapped_contributing_pixels << " px): "
                  << (a.snapped_flat == b.snapped_flat ? "same outlet" : "DIFFERENT outlet") << "\n";
    }
}

std::map<std::string, std::string> read_expected(const std::string& path, std::string& header)
{
    std::map<std::string, std::string> out;
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::string line;
    while (std::getline(in, line))
    {
        if (line.empty() || line[0] == '#') continue;
        if (header.empty()) { header = line; continue; }
        std::istringstream ss(line);
        std::string a, b, c;
        std::getline(ss, a, ',');
        std::getline(ss, b, ',');
        std::getline(ss, c, ',');
        out[a + "|" + b + "|" + c] = line;
    }
    return out;
}

} // namespace

int main(int argc, char* argv[])
{
    const bool freeze = argc == 5 && std::string(argv[1]) == "--freeze";
    if (!(argc == 4 || freeze))
    {
        std::cerr << "usage: lsdtt-test-sample-basin-characterisation [--freeze] <work_dir> <expected_csv> "
                     "<test_data_dir>\n";
        return 2;
    }
    const int a0 = freeze ? 2 : 1;
    const std::string work_dir = argv[a0], expected = argv[a0 + 1], data_dir = argv[a0 + 2];
    lsdtt::gdal_init();
    std::filesystem::create_directories(work_dir);
    try
    {
        const fixture v = make_v_fixture();
        const fixture t = make_t_fixture();
        std::cout << "MEASURED t_valley contributing pixels: trib (1,30) " << t.flow.s_vector_size(t.flow.flat_index(1, 30))
                  << ", trib (5,30) " << t.flow.s_vector_size(t.flow.flat_index(5, 30)) << ", trib (9,30) "
                  << t.flow.s_vector_size(t.flow.flat_index(9, 30)) << ", trunk (10,31) "
                  << t.flow.s_vector_size(t.flow.flat_index(10, 31)) << ", trunk (10,30) "
                  << t.flow.s_vector_size(t.flow.flat_index(10, 30)) << " (threshold " << t.threshold << ")\n";

        construction_checks(v);
        outlet_resolution_checks(v, work_dir);
        for (const int r : {3, 8, 25}) { measure_min_radius(v, r); measure_min_radius(t, r); }
        measure_cosmo_oracle(data_dir);

        const std::vector<row_result> rows = all_rows({&v, &t}, work_dir);
        if (freeze)
        {
            std::filesystem::create_directories(std::filesystem::path(expected).parent_path());
            std::ofstream o(expected);
            o << "# Sample-basin characterisation (plan_sample_basin_consolidation S0). Frozen\n"
                 "# 2026-12-11 from the code as it stood; regenerate ONLY when a decision changes a\n"
                 "# path's behaviour (D4), and then only the rows that decision names.\n"
              << k_header << "\n";
            for (const auto& r : rows) o << row_line(r) << "\n";
            std::cout << "froze " << rows.size() << " rows to " << expected << "\n";
            return 0;
        }
        std::string header;
        const auto exp = read_expected(expected, header);
        check("characterisation header", header == k_header, header);
        int n_diff = 0;
        std::set<std::string> seen;
        for (const auto& r : rows)
        {
            const std::string k = row_key(r);
            seen.insert(k);
            const auto it = exp.find(k);
            const std::string got = row_line(r);
            if (it == exp.end() || it->second != got)
            {
                ++n_diff;
                std::cout << "  DIFF " << k << "\n    expected: " << (it == exp.end() ? "(none)" : it->second)
                          << "\n    got:      " << got << "\n";
            }
        }
        for (const auto& [k, line] : exp)
            if (!seen.count(k)) { ++n_diff; std::cout << "  DIFF " << k << " expected but not produced\n"; }
        check("every characterisation row matches the frozen file (" + std::to_string(rows.size()) + " rows)",
              n_diff == 0, std::to_string(n_diff) + " row(s) differ");
    }
    catch (const std::exception& e)
    {
        check("characterisation ran", false, e.what());
    }
    std::cout << g_n_checks - g_n_failed << " / " << g_n_checks << " checks passed\n"
              << "RESULT: " << (g_n_failed == 0 ? "PASS" : "FAIL") << "\n";
    return g_n_failed == 0 ? 0 : 1;
}
