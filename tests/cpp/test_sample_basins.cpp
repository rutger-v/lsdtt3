// test_sample_basins.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Tests for the sample-basin machinery (lsdtt_sample_basins_cpu): snapping,
// the too_small_for_dem rule, the per-sample snap radius from coordinate
// precision, the area check, nesting and the next sample downstream, the
// lithologic composition, the sample-points reader and the writers.
//
// The fixture is a V valley whose answers follow from its construction:
// 21 x 60 cells of 100 m, z = c + 5 |r - 10|, routed "nnno" (only the west edge
// open). Every cell of column c drains straight to the valley floor (row 10),
// which drains west, so the floor cell (10, c) has exactly 21 (60 - c)
// contributing pixels (0.21 (60 - c) km^2) and its basin is columns c..59.
// Only basins reaching column 0 touch the open edge. With a channel threshold
// of 100 pixels the floor cells c <= 55 are the only channel cells (a
// hillslope cell has at most 10 pixels).
//
// Usage: lsdtt-test-sample-basins <work_dir>
//        lsdtt-test-sample-basins --write-fixtures <dir>
//        lsdtt-test-sample-basins --check-cli <output_prefix>
// -----------------------------------------------------------------------------

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <ogr_spatialref.h>

#include "../../src/core/lsdtt_csv_table.hpp"
#include "../../src/core/lsdtt_data_loader.hpp"
#include "../../src/core/lsdtt_gdal_init.hpp"
#include "../../src/cpu/lsdtt_flowinfo_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_sample_basins_cpu.hpp"
#include "sample_basin_fixtures.hpp"

namespace
{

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

template <typename F>
std::string thrown_message(F f)
{
    try { f(); }
    catch (const std::exception& e) { return e.what(); }
    return "";
}

bool contains(const std::string& s, const std::string& p) { return s.find(p) != std::string::npos; }
bool rel_close(double a, double b, double tol = 1e-9) { return std::fabs(a - b) <= tol * std::max(1.0, std::fabs(b)); }

// ---------------------------------------------------------------------------
// The V valley (sample_basin_fixtures.hpp)
// ---------------------------------------------------------------------------
using lsdtt_test_fixtures::make_valley;
using lsdtt_test_fixtures::valley_flow;
const int k_nr = lsdtt_test_fixtures::k_valley_rows, k_nc = lsdtt_test_fixtures::k_valley_cols,
          k_floor = lsdtt_test_fixtures::k_valley_floor, k_threshold = 100, k_split = 30;
const double k_dx = lsdtt_test_fixtures::k_valley_dx;

// Floor cell (10, c): contributing pixels and area.
std::uint64_t floor_pixels(int c) { return lsdtt_test_fixtures::valley_floor_pixels(c); }
double floor_area_m2(int c) { return lsdtt_test_fixtures::valley_floor_area_m2(c); }

lsdtt::lsdtt_basin_sample valley_sample(const lsdtt::lsdtt_flowinfo& flow, int r, int c, double area_m2,
                                        int decimals, const std::string& id)
{
    lsdtt::lsdtt_basin_sample s;
    s.sample_id = "t:" + id;
    s.id_values = {"t", id};
    s.coordinate_decimals = decimals;
    s.reported_area_m2 = area_m2;
    const auto& m = flow.meta();
    if (r >= 0)
    {
        s.point.status = lsdtt::lsdtt_point_input_status::success;
        s.point.row = r;
        s.point.col = c;
        s.point.flat = flow.flat_index(r, c);
        s.point.x = m.x_min + (c + 0.5) * m.cell_size;
        s.point.y = m.y_min + (m.n_rows - r - 0.5) * m.cell_size;
    }
    else
        s.point.status = lsdtt::lsdtt_point_input_status::outside_raster_extent;
    return s;
}

// The samples of the in-process test, in this order:
//   0 C5     floor c = 5, exact area            ok, holds every kept sample
//   1 C20    floor c = 20, exact area           ok, nested in C5
//   2 C40    floor c = 40, exact area           ok
//   3 D20    floor c = 20, exact area           duplicate of C20
//   4 TS     floor c = 58, 0.42 km^2            too_small_for_dem (42 px < 100)
//   5 COARSE (3, 30), 2 decimals, A(10,30)      coarse radius 2 km: snaps to (10, 30)
//   6 FINE   (3, 30), 4 decimals, A(10,30)      radius 0: snap_failed
//   7 MIS    floor c = 50, 4 km^2 (A is 2.1)    area_check mismatch (flag: ok)
//   8 OUT    off the grid                       outside_dem
//   9 EDGE   floor c = 0, exact area            incomplete_basin (open west edge)
// Chain on the trunk: C5 > C20 = D20 > COARSE (c 30) > C40 > MIS.
std::vector<lsdtt::lsdtt_basin_sample> valley_samples(const lsdtt::lsdtt_flowinfo& flow)
{
    std::vector<lsdtt::lsdtt_basin_sample> s;
    s.push_back(valley_sample(flow, k_floor, 5, floor_area_m2(5), 9, "C5"));
    s.push_back(valley_sample(flow, k_floor, 20, floor_area_m2(20), 9, "C20"));
    s.push_back(valley_sample(flow, k_floor, 40, floor_area_m2(40), 9, "C40"));
    s.push_back(valley_sample(flow, k_floor, 20, floor_area_m2(20), 9, "D20"));
    s.push_back(valley_sample(flow, k_floor, 58, 0.42e6, 9, "TS"));
    s.push_back(valley_sample(flow, 3, 30, floor_area_m2(30), 2, "COARSE"));
    s.push_back(valley_sample(flow, 3, 30, floor_area_m2(30), 4, "FINE"));
    s.push_back(valley_sample(flow, k_floor, 50, 4.0e6, 9, "MIS"));
    s.push_back(valley_sample(flow, -1, -1, 1.0e6, 9, "OUT"));
    s.push_back(valley_sample(flow, k_floor, 0, floor_area_m2(0), 9, "EDGE"));
    return s;
}

lsdtt::lsdtt_sample_basin_options valley_options()
{
    lsdtt::lsdtt_sample_basin_options o;
    o.snapping_method = "reported_area";
    o.snap_max_distance_m = 0.0;
    o.coarse_coordinate_decimals = 2;
    o.coarse_snap_max_distance_m = 2000.0;
    o.channel_threshold_pixels = k_threshold;
    o.area_ratio_tolerance = 1.25;
    o.area_mismatch_excludes = false;
    o.nested_policy = "keep";
    return o;
}

lsdtt::lsdtt_lithology_units_on_grid valley_units()
{
    lsdtt::lsdtt_lithology_units_on_grid u;
    u.code_of_pixel.resize(static_cast<std::size_t>(k_nr * k_nc));
    for (std::size_t p = 0; p < u.code_of_pixel.size(); ++p)
        u.code_of_pixel[p] = static_cast<int>(p % k_nc) < k_split ? 1 : 2;
    u.units = {{1, "west", {"west"}, 0}, {2, "east", {"east"}, 0}};
    return u;
}

void test_decimals()
{
    check("decimals: 45.10 -> 2, 7 -> 0, -7.123456 -> 6, +0.5 -> 1, ' 12.0 ' -> 1",
          lsdtt::coordinate_text_decimals("45.10") == 2 && lsdtt::coordinate_text_decimals("7") == 0 &&
          lsdtt::coordinate_text_decimals("-7.123456") == 6 && lsdtt::coordinate_text_decimals("+0.5") == 1 &&
          lsdtt::coordinate_text_decimals(" 12.0 ") == 1);
    check("decimals: exponent, empty, letters, a lone point -> -1",
          lsdtt::coordinate_text_decimals("4.5e1") == -1 && lsdtt::coordinate_text_decimals("") == -1 &&
          lsdtt::coordinate_text_decimals("N45.1") == -1 && lsdtt::coordinate_text_decimals(".") == -1);
    check("column list: trimmed, empty items dropped",
          lsdtt::split_sample_column_list(" dataset , gauge_id,,") == std::vector<std::string>{"dataset", "gauge_id"} &&
          lsdtt::split_sample_column_list("").empty());
}

void test_delineation(const std::string& work)
{
    const lsdtt::lsdtt_raster_cpu dem = make_valley(500000.0, 5000000.0);
    const lsdtt::lsdtt_flowinfo flow = valley_flow(dem);
    check("valley: floor (10, c) has 21 (60 - c) contributing pixels",
          flow.s_vector_size(flow.flat_index(k_floor, 5)) == floor_pixels(5) &&
          flow.s_vector_size(flow.flat_index(k_floor, 55)) == floor_pixels(55) &&
          flow.s_vector_size(flow.flat_index(k_floor - 1, 30)) == 10);

    std::vector<lsdtt::lsdtt_basin_sample> s = valley_samples(flow);
    const lsdtt::lsdtt_lithology_units_on_grid units = valley_units();
    const lsdtt::lsdtt_sample_basins_result r =
        lsdtt::delineate_sample_basins(flow, s, valley_options(), &units);
    const auto& b = r.basins;
    auto st = [&](int i) { return s[static_cast<std::size_t>(i)].status; };

    check("status: C5, C20, C40, D20, COARSE, MIS ok",
          st(0) == "ok" && st(1) == "ok" && st(2) == "ok" && st(3) == "ok" && st(5) == "ok" && st(7) == "ok");
    check("status: TS too_small_for_dem, FINE snap_failed, OUT outside_dem, EDGE incomplete_basin",
          st(4) == "too_small_for_dem" && st(6) == "snap_failed" && st(8) == "outside_dem" &&
          st(9) == "incomplete_basin", st(4) + " " + st(6) + " " + st(8) + " " + st(9));
    check("too_small_for_dem: not snapped, reported area kept, DEM area NaN",
          b[4].outlet_flat < 0 && b[4].snapping_method.empty() && std::isnan(b[4].dem_area_m2) &&
          s[4].reported_area_m2 == 0.42e6 && r.n_too_small == 1);
    check("DEM areas are 21 (60 - c) pixels of 1e4 m^2",
          b[0].dem_area_m2 == floor_area_m2(5) && b[1].dem_area_m2 == floor_area_m2(20) &&
          b[2].dem_area_m2 == floor_area_m2(40) && b[3].dem_area_m2 == floor_area_m2(20));
    check("coarse coordinates (2 decimals): radius 2000 m = 20 px, snapped 7 px south onto (10, 30)",
          b[5].snap_max_search_radius_m == 2000.0 && b[5].snap_max_search_radius_pixels == 20 &&
          b[5].outlet_row == k_floor && b[5].outlet_col == 30 && rel_close(b[5].snap_distance_m, 700.0) &&
          b[5].area_check == "ok" && r.n_coarse_radius == 1 && r.coarse_search_radius_pixels == 20);
    check("the same point with 4 decimals uses the normal radius (0 m) and fails to snap",
          b[6].snap_max_search_radius_m == 0.0 && b[6].outlet_flat < 0 &&
          contains(s[6].status_detail, "threshold_not_found_in_search_window"), s[6].status_detail);
    check("area mismatch with flag: ok, area_check mismatch, ratio 2.1 / 4",
          b[7].area_check == "mismatch" && rel_close(b[7].area_ratio, floor_area_m2(50) / 4.0e6) &&
          r.n_area_flagged == 1 && r.n_area_mismatch == 0);

    // Nesting: nested_in lists every enclosing sample (ascending), duplicates
    // the samples on the same outlet; the next downstream is the smallest.
    check("nesting: C5 holds 5 samples and is nested in none",
          b[0].nested_in.empty() && b[0].n_samples_inside == 5);
    check("nesting: C20 / D20 nested in C5, duplicates of each other",
          b[1].nested_in == std::vector<int>{0} && b[1].duplicates == std::vector<int>{3} &&
          b[3].duplicates == std::vector<int>{1});
    check("nesting: COARSE (c 30) in C5, C20, D20; C40 in those and COARSE; MIS in all five",
          b[5].nested_in == (std::vector<int>{0, 1, 3}) && b[2].nested_in == (std::vector<int>{0, 1, 3, 5}) &&
          b[7].nested_in == (std::vector<int>{0, 1, 2, 3, 5}));
    check("next downstream = smallest enclosing: C40 -> COARSE, COARSE -> C20 (first of the duplicates), "
          "MIS -> C40, C20 -> C5, C5 -> none",
          lsdtt::next_downstream_sample(r, 2) == 5 && lsdtt::next_downstream_sample(r, 5) == 1 &&
          lsdtt::next_downstream_sample(r, 7) == 2 && lsdtt::next_downstream_sample(r, 1) == 0 &&
          lsdtt::next_downstream_sample(r, 0) == -1);
    check("one nesting group for the trunk; the incomplete basin has none",
          r.n_groups == 1 && b[0].nesting_group == 0 && b[7].nesting_group == 0 && b[9].nesting_group == -1);

    // Composition of C20: columns 20..59, east (code 2) from column 30.
    check("lithology of C20: east 30 / 40 of the area, 26 / 36 of the channel length, none unmapped",
          b[1].dominant_code == 2 && rel_close(b[1].dominant_area_fraction, 0.75) &&
          rel_close(b[1].dominant_channel_length_fraction, 26.0 / 36.0) && b[1].unmapped_area_fraction == 0.0,
          std::to_string(b[1].dominant_channel_length_fraction));

    // Exclude instead of flag; and the outermost policy.
    {
        std::vector<lsdtt::lsdtt_basin_sample> s2 = valley_samples(flow);
        auto o = valley_options();
        o.area_mismatch_excludes = true;
        o.nested_policy = "outermost";
        const auto r2 = lsdtt::delineate_sample_basins(flow, s2, o, nullptr);
        check("exclude: MIS is area_mismatch; outermost: only C5 ok, the rest nested_excluded",
              s2[7].status == "area_mismatch" && s2[0].status == "ok" && s2[1].status == "nested_excluded" &&
              s2[2].status == "nested_excluded" && s2[3].status == "nested_excluded" &&
              s2[5].status == "nested_excluded" && r2.n_nested_excluded == 4 &&
              contains(s2[1].status_detail, "sample_basin_nesting_policy: outermost"));
    }
    // Coarse radius off: COARSE uses the normal radius too.
    {
        std::vector<lsdtt::lsdtt_basin_sample> s3 = valley_samples(flow);
        auto o = valley_options();
        o.coarse_coordinate_decimals = -1;
        const auto r3 = lsdtt::delineate_sample_basins(flow, s3, o, nullptr);
        check("coarse radius off: COARSE fails to snap like FINE",
              s3[5].status == "snap_failed" && r3.n_coarse_radius == 0 && r3.coarse_search_radius_pixels == -1);
    }
    check("bad options throw naming the sample_basin_* key",
          contains(thrown_message([&] { auto o = valley_options(); o.nested_policy = "all";
                                        lsdtt::check_sample_basin_options(o); }), "sample_basin_nesting_policy") &&
          contains(thrown_message([&] { auto o = valley_options(); o.area_ratio_tolerance = 1.0;
                                        lsdtt::check_sample_basin_options(o); }),
                   "sample_basin_area_mismatch_tolerance"));

    // Writers.
    std::filesystem::create_directories(work);
    const std::vector<std::string> ids{"dataset", "gauge_id"};
    lsdtt::write_sample_basins_csv(work + "/sb_sample_basins.csv", s, r, ids, {}, &units);
    lsdtt::write_sample_basins_nesting_csv(work + "/sb_sample_basins_nesting.csv", s, r, ids);
    const lsdtt::lsdtt_csv_table t = lsdtt::load_csv_table(work + "/sb_sample_basins.csv");
    check("samples CSV: one row per sample, id columns first, lithology columns with a map",
          t.rows.size() == s.size() && t.headers.size() >= 2 && t.headers[0] == "dataset" &&
          t.headers[1] == "gauge_id" && t.headers[2] == "input_row" &&
          lsdtt::csv_has_column(t, "dominant_lith_name") && t.rows[1].at("dominant_lith_name") == "east" &&
          t.rows[5].at("snap_max_search_radius_m") == "2000" && t.rows[5].at("coordinate_decimals") == "2" &&
          t.rows[1].at("duplicate_outlet_of") == "t:D20" && t.rows[4].at("dem_area_km2") == "nan");
    const lsdtt::lsdtt_csv_table n = lsdtt::load_csv_table(work + "/sb_sample_basins_nesting.csv");
    std::map<std::string, lsdtt::lsdtt_csv_row> by;
    for (const auto& row : n.rows) by[row.at("gauge_id")] = row;
    check("nesting CSV: one row per snapped sample (7)", n.rows.size() == 7, std::to_string(n.rows.size()));
    check("nesting CSV: C40 -> COARSE with both areas, relation nested",
          by.count("C40") && by["C40"].at("downstream_gauge_id") == "COARSE" &&
          by["C40"].at("downstream_dataset") == "t" && by["C40"].at("relation") == "nested" &&
          rel_close(std::stod(by["C40"].at("dem_area_km2")), 4.2) &&
          rel_close(std::stod(by["C40"].at("downstream_dem_area_km2")), 6.3) &&
          rel_close(std::stod(by["C40"].at("downstream_reported_area_km2")), 6.3));
    check("nesting CSV: C5 none; EDGE none with no group; D20 duplicate of C20 and downstream C5",
          by["C5"].at("relation") == "none" && by["C5"].at("downstream_gauge_id").empty() &&
          by["EDGE"].at("relation") == "none" && by["EDGE"].at("nesting_group") == "-1" &&
          by["D20"].at("duplicate_of") == "t:C20" && by["D20"].at("downstream_gauge_id") == "C5");
}

// The reader: id columns verbatim, passthrough, decimals, the area column.
// The stages of the core run separately (plan_sample_basin_consolidation S1).
void test_stages()
{
    const lsdtt::lsdtt_raster_cpu dem = make_valley(500000.0, 5000000.0);
    const lsdtt::lsdtt_flowinfo flow = valley_flow(dem);
    const lsdtt::lsdtt_sample_basin_options o = valley_options();
    lsdtt::lsdtt_sample_basin_pass pass;
    pass.mark_too_small_for_dem = true;
    pass.kept_status = "ok";

    // Snap only: the failures of snapping and nothing else.
    std::vector<lsdtt::lsdtt_basin_sample> a = valley_samples(flow);
    const auto pa = lsdtt::basin_sample_pointers(a);
    lsdtt::lsdtt_sample_basins_result ra = lsdtt::snap_sample_basin_outlets(flow, pa, o, pass);
    check("stages: snap alone sets only outside_dem / too_small_for_dem / snap_failed",
          a[8].status == "outside_dem" && a[4].status == "too_small_for_dem" && a[6].status == "snap_failed" &&
              a[0].status.empty() && a[9].status.empty() && a[7].status.empty() && a[3].status.empty());
    check("stages: snap alone gives the outlet and DEM area, no completeness, area check or nesting",
          ra.basins[9].outlet_flat == flow.flat_index(k_floor, 0) &&
              rel_close(ra.basins[9].dem_area_m2, floor_area_m2(0)) && !ra.basins[9].complete &&
              !ra.basins[9].excluded && ra.basins[0].area_check.empty() && ra.basins[0].nesting_group == -1 &&
              ra.outlets.empty() && !ra.completeness_checked);
    check("stages: lithology before the completeness stage throws",
          contains(thrown_message([&] { lsdtt::add_sample_basin_lithology(flow, pa, ra, valley_units()); }),
                   "check_sample_basin_completeness first"));
    std::vector<lsdtt::lsdtt_basin_sample> fewer(a.begin(), a.begin() + 3);
    check("stages: a stage given other samples than the result's throws",
          contains(thrown_message([&] {
                       lsdtt::check_sample_basin_completeness(flow, lsdtt::basin_sample_pointers(fewer), ra);
                   }),
                   "differ in size"));

    // The stages run one by one equal the composite (statuses, groups,
    // outlets, areas, lithology).
    lsdtt::check_sample_basin_completeness(flow, pa, ra);
    lsdtt::exclude_sample_basins_by_entry_status(pa, ra, pass);
    lsdtt::check_sample_basin_areas(pa, ra);
    lsdtt::nest_sample_basins(flow, pa, ra, pass);
    const lsdtt::lsdtt_lithology_units_on_grid units = valley_units();
    lsdtt::add_sample_basin_lithology(flow, pa, ra, units);
    std::vector<lsdtt::lsdtt_basin_sample> b = valley_samples(flow);
    const lsdtt::lsdtt_sample_basins_result rb = lsdtt::delineate_sample_basins(flow, b, o, &units);
    bool same = ra.outlets == rb.outlets && ra.n_groups == rb.n_groups && ra.n_incomplete == rb.n_incomplete &&
                ra.n_area_flagged == rb.n_area_flagged && ra.n_no_reported_area == rb.n_no_reported_area &&
                ra.n_nested == rb.n_nested && ra.n_duplicates == rb.n_duplicates;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        const auto& x = ra.basins[i];
        const auto& y = rb.basins[i];
        same = same && a[i].status == b[i].status && a[i].status_detail == b[i].status_detail &&
               x.outlet_flat == y.outlet_flat && x.complete == y.complete && x.area_check == y.area_check &&
               x.nesting_group == y.nesting_group && x.nested_in == y.nested_in && x.duplicates == y.duplicates &&
               x.dominant_code == y.dominant_code && x.units.size() == y.units.size();
    }
    check("stages: run one by one == delineate_sample_basins (every status, outlet, group, composition)", same);
    check("stages: EDGE becomes incomplete_basin only at the completeness stage", a[9].status == "incomplete_basin");

    // The minimum search radius: 0 keeps a floor sample on its cell, 1 moves
    // it one column downstream (the ring-1 neighbour of larger area).
    lsdtt::lsdtt_sample_basin_options e = o;
    e.snapping_method = "expanding_square";
    e.snap_max_distance_m = 300.0;
    std::vector<lsdtt::lsdtt_basin_sample> c0 = valley_samples(flow), c1 = valley_samples(flow);
    const auto r0 = lsdtt::snap_sample_basin_outlets(flow, lsdtt::basin_sample_pointers(c0), e, pass);
    e.snap_min_search_radius_pixels = 1;
    const auto r1 = lsdtt::snap_sample_basin_outlets(flow, lsdtt::basin_sample_pointers(c1), e, pass);
    check("stages: min search radius 0 keeps C20 at (10, 20); 1 moves it to (10, 19)",
          r0.basins[1].outlet_flat == flow.flat_index(k_floor, 20) &&
              r1.basins[1].outlet_flat == flow.flat_index(k_floor, 19) &&
              rel_close(r1.basins[1].dem_area_m2, floor_area_m2(19)));
    lsdtt::lsdtt_sample_basin_options z = o;   // radius 0 m = 0 px
    z.snap_min_search_radius_pixels = 1;
    std::vector<lsdtt::lsdtt_basin_sample> d = valley_samples(flow);
    check("stages: a snap radius below the minimum search radius throws",
          contains(thrown_message([&] {
                       (void)lsdtt::snap_sample_basin_outlets(flow, lsdtt::basin_sample_pointers(d), z, pass);
                   }),
                   "below the minimum search radius"));
    z.snap_min_search_radius_pixels = -1;
    check("stages: a negative minimum search radius is refused",
          contains(thrown_message([&] { lsdtt::check_sample_basin_options(z); }), "minimum snap search radius"));
}

// sample_basin_point_snap_options (the cosmo CLIs' sample snapping): the
// sample_basin_* keys give the same outlets through snap_outlet_points as
// through the core's snap stage, so one parameter set snaps one way.
void test_point_snap_options()
{
    const lsdtt::lsdtt_raster_cpu dem = make_valley(500000.0, 5000000.0);
    const lsdtt::lsdtt_flowinfo flow = valley_flow(dem);
    const double dx = flow.cell_size();
    lsdtt::lsdtt_sample_basin_options o = valley_options();
    o.snapping_method = "expanding_square";
    o.snap_max_distance_m = 300.0;
    o.coarse_coordinate_decimals = -1;   // the coarse radius is the core's alone
    lsdtt::lsdtt_sample_basin_pass pass;
    std::vector<lsdtt::lsdtt_basin_sample> a = valley_samples(flow);
    const auto core = lsdtt::snap_sample_basin_outlets(flow, lsdtt::basin_sample_pointers(a), o, pass);
    std::vector<lsdtt::lsdtt_input_point> pts;
    for (const auto& smp : a) pts.push_back(smp.point);
    const lsdtt::outlet_resolution_options so =
        lsdtt::sample_basin_point_snap_options("expanding_square", 300.0, -1, dx, o.channel_threshold_pixels);
    const auto snaps = lsdtt::snap_outlet_points(flow, pts, so);
    bool same = snaps.size() == a.size();
    for (std::size_t i = 0; same && i < a.size(); ++i)
    {
        const bool snapped = snaps[i].status == lsdtt::lsdtt_snap_status::success;
        same = snapped ? snaps[i].snapped_flat == core.basins[i].outlet_flat : core.basins[i].outlet_flat < 0;
    }
    check("point snap options: 300 m expanding_square gives the core snap stage's outlets, sample by sample", same);
    const auto ra = lsdtt::sample_basin_point_snap_options("reported_area", 250.0, -1, 100.0, 7);
    check("point snap options: reported_area (no reported area) is expanding_square; 250 m at 100 m = 3 px "
          "(rounded up); ring 0 first; threshold passed",
          ra.snapping_method == "expanding_square" && ra.square_snap.max_search_radius_pixels == 3 &&
              ra.square_snap.min_search_radius_pixels == 0 && ra.square_snap.contributing_pixels_threshold == 7 &&
              ra.downstream_snap.contributing_pixels_threshold == 7);
    check("point snap options: 300 m at 100 m is exactly 3 px; the deprecated pixel radius is used as given",
          lsdtt::sample_basin_point_snap_options("downstream", 300.0, -1, 100.0, 7).square_snap.max_search_radius_pixels == 3 &&
              lsdtt::sample_basin_point_snap_options("largest_area", 300.0, 8, 100.0, 7).square_snap.max_search_radius_pixels == 8);
    check("point snap options: an unknown method and a negative radius are refused",
          contains(thrown_message([&] { (void)lsdtt::sample_basin_point_snap_options("nearest", 300.0, -1, 100.0, 7); }),
                   "sample_basin_snapping_method") &&
              contains(thrown_message([&] { (void)lsdtt::sample_basin_point_snap_options("none", -1.0, -1, 100.0, 7); }),
                       "sample_basin_snap_max_search_radius_metres"));
}

void test_reader(const std::string& work)
{
    std::filesystem::create_directories(work);
    const lsdtt::lsdtt_raster_meta meta = make_valley(500000.0, 5000000.0).get_meta();
    const std::string f = work + "/sb_reader.csv";
    std::ofstream(f) << "dataset,gauge_id,latitude,longitude,reported_area_km2,river\n"
                     << "grdc,00042,45.123456789,3.123456789,11.55,Main\n"
                     << "\n"
                     << "grdc,7,45.12,3.1,,Side\n"
                     << ",,45.1,3.12,0,\n";
    lsdtt::lsdtt_sample_points_input_options o;
    o.path = f;
    o.id_columns = {"dataset", "gauge_id"};
    o.passthrough_columns = {"river"};
    const auto r = lsdtt::read_sample_points(meta, o);
    check("reader: three rows (blank line skipped)", r.samples.size() == 3, std::to_string(r.samples.size()));
    if (r.samples.size() == 3)
    {
        const auto& a = r.samples[0];
        check("reader: id '00042' verbatim, label grdc:00042, passthrough Main, area 11.55 km^2",
              a.id_values == (std::vector<std::string>{"grdc", "00042"}) && a.sample_id == "grdc:00042" &&
              a.passthrough_values == std::vector<std::string>{"Main"} && rel_close(a.reported_area_m2, 11.55e6),
              a.sample_id);
        check("reader: decimals 9; min(2, 1) = 1; min(1, 2) = 1",
              a.coordinate_decimals == 9 && r.samples[1].coordinate_decimals == 1 &&
              r.samples[2].coordinate_decimals == 1);
        check("reader: blank area NaN, zero area NaN, blank ids -> row_<n>",
              std::isnan(r.samples[1].reported_area_m2) && std::isnan(r.samples[2].reported_area_m2) &&
              r.samples[2].sample_id == "row_3" && r.samples[1].input_row == 2);
        check("reader: points outside the DEM are kept",
              r.samples[0].point.status == lsdtt::lsdtt_point_input_status::outside_raster_extent);
    }
    o.id_columns = {"dataset", "nope"};
    check("reader: an id column not in the file throws naming the parameter",
          contains(thrown_message([&] { (void)lsdtt::read_sample_points(meta, o); }),
                   "sample_points_id_columns: 'nope' is not a column"));
    o.id_columns = {"gauge_id"};
    o.passthrough_columns = {"basin"};
    check("reader: a passthrough column not in the file throws",
          contains(thrown_message([&] { (void)lsdtt::read_sample_points(meta, o); }),
                   "sample_points_passthrough_columns: 'basin'"));
    o.path = work + "/does_not_exist.csv";
    check("reader: a missing file throws",
          contains(thrown_message([&] { (void)lsdtt::read_sample_points(meta, o); }),
                   "sample_points_fname does not exist"));
}

// ---------------------------------------------------------------------------
// CLI fixture: the valley in UTM 32N placed so that the 2-decimal point
// (45.12 N, 7.34 E) is the centre of pixel (3, 30), and its sample CSV.
// ---------------------------------------------------------------------------
std::unique_ptr<OGRCoordinateTransformation> make_transform(bool to_utm)
{
    OGRSpatialReference utm, wgs;
    utm.importFromEPSG(32632);
    wgs.importFromEPSG(4326);
    utm.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
    wgs.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
    return std::unique_ptr<OGRCoordinateTransformation>(
        to_utm ? OGRCreateCoordinateTransformation(&wgs, &utm) : OGRCreateCoordinateTransformation(&utm, &wgs));
}

int write_fixtures(const std::string& dir)
{
    std::filesystem::create_directories(dir);
    double x = 7.34, y = 45.12;
    make_transform(true)->Transform(1, &x, &y);
    const double x_min = x - 30.5 * k_dx, y_min = y - (k_nr - 3 - 0.5) * k_dx;
    const lsdtt::lsdtt_raster_cpu dem = make_valley(x_min, y_min);
    lsdtt::lsdtt_data_loader w;
    w.write_full(dem.get_data(), dem.get_meta(), dir + "/sb_valley_dem.tif", lsdtt::raster_output_format::gtiff);
    const auto to_ll = make_transform(false);
    auto centre = [&](int r, int c) {
        double px = x_min + (c + 0.5) * k_dx, py = y_min + (k_nr - r - 0.5) * k_dx;
        to_ll->Transform(1, &px, &py);
        std::ostringstream s;
        s << std::fixed << std::setprecision(10) << py << "," << px;
        return s.str();
    };
    auto km2 = [](double m2) { std::ostringstream s; s << m2 / 1e6; return s.str(); };
    std::ofstream out(dir + "/sb_valley_samples.csv");
    out << "dataset,gauge_id,latitude,longitude,reported_area_km2,river\n"
        << "t,0005," << centre(k_floor, 5) << "," << km2(floor_area_m2(5)) << ",trunk\n"
        << "t,0020," << centre(k_floor, 20) << "," << km2(floor_area_m2(20)) << ",trunk\n"
        << "t,0040," << centre(k_floor, 40) << "," << km2(floor_area_m2(40)) << ",trunk\n"
        << "t,D020," << centre(k_floor, 20) << "," << km2(floor_area_m2(20)) << ",trunk\n"
        << "t,0058," << centre(k_floor, 58) << ",0.42,head\n"
        << "t,0030,45.12,7.34," << km2(floor_area_m2(30)) << ",coarse\n"
        << "t,0031,45.1200000,7.3400000," << km2(floor_area_m2(30)) << ",fine\n"
        << "t,0050," << centre(k_floor, 50) << ",4,mismatch\n"
        << "t,9999,0.5,0.5,1,elsewhere\n"
        << "t,0000," << centre(k_floor, 0) << "," << km2(floor_area_m2(0)) << ",edge\n";
    std::ofstream dams(dir + "/sb_valley_dams.csv");
    dams << "GDW_ID,latitude,longitude,CATCH_SKM,CAP_MCM,TIMELINE\n"
         << "1," << centre(k_floor, 40) << ",4.2,0.42,\n"
         << "2," << centre(k_floor, 45) << ",3.15,500,Planned\n";
    std::cout << "wrote the sample-basin CLI fixtures to " << dir << "\n";
    return 0;
}

// --check-cli <prefix>: the CLI outputs of chi_sample_basins_points.param.in
// (threshold 100, radius 500 m, coarse decimals 2 at 2000 m, flag, m/n 0.45).
int check_cli(const std::string& prefix)
{
    try
    {
        const lsdtt::lsdtt_csv_table t = lsdtt::load_csv_table(prefix + "_sample_basins.csv");
        check("CLI samples: 10 rows in input order, ids verbatim",
              t.rows.size() == 10 && t.rows[0].at("gauge_id") == "0005" && t.rows[9].at("gauge_id") == "0000" &&
              t.headers[0] == "dataset" && t.headers[1] == "gauge_id" && t.headers[2] == "river" &&
              t.rows[0].at("river") == "trunk");
        std::map<std::string, lsdtt::lsdtt_csv_row> by;
        for (const auto& row : t.rows) by[row.at("gauge_id")] = row;
        auto num = [&](const std::string& id, const std::string& col) { return std::stod(by[id].at(col)); };
        check("CLI statuses",
              by["0005"].at("status") == "ok" && by["0020"].at("status") == "ok" && by["0040"].at("status") == "ok" &&
              by["D020"].at("status") == "ok" && by["0058"].at("status") == "too_small_for_dem" &&
              by["0030"].at("status") == "ok" && by["0031"].at("status") == "snap_failed" &&
              by["0050"].at("status") == "ok" && by["9999"].at("status") == "outside_dem" &&
              by["0000"].at("status") == "incomplete_basin");
        check("CLI DEM areas 0.21 (60 - c) km^2",
              rel_close(num("0005", "dem_area_km2"), 11.55) && rel_close(num("0020", "dem_area_km2"), 8.4) &&
              rel_close(num("0040", "dem_area_km2"), 4.2) && rel_close(num("0030", "dem_area_km2"), 6.3));
        check("CLI too_small_for_dem keeps 0.42 km^2, no DEM area",
              by["0058"].at("dem_area_km2") == "nan" && rel_close(num("0058", "reported_area_km2"), 0.42));
        check("CLI coarse row: 2 decimals, 2000 m radius, snapped 700 m",
              by["0030"].at("coordinate_decimals") == "2" && num("0030", "snap_max_search_radius_m") == 2000.0 &&
              rel_close(num("0030", "snap_distance_m"), 700.0, 1e-6));
        check("CLI fine row: 7 decimals, 500 m radius, snap failed",
              by["0031"].at("coordinate_decimals") == "7" && num("0031", "snap_max_search_radius_m") == 500.0);
        check("CLI mismatch row (flag): snapped 5 px west to c 45, 3.15 km^2, ratio 0.7875, ok",
              rel_close(num("0050", "dem_area_km2"), 3.15) && rel_close(num("0050", "area_ratio"), 0.7875) &&
              by["0050"].at("area_check") == "mismatch" && rel_close(num("0050", "snap_distance_m"), 500.0, 1e-6));

        const lsdtt::lsdtt_csv_table n = lsdtt::load_csv_table(prefix + "_sample_basins_nesting.csv");
        std::map<std::string, lsdtt::lsdtt_csv_row> nb;
        for (const auto& row : n.rows) nb[row.at("gauge_id")] = row;
        auto down = [&](const std::string& id) { return nb[id].at("downstream_gauge_id"); };
        check("CLI nesting: 7 snapped rows; chain 0050 -> 0040 -> 0030 -> 0020 -> 0005",
              n.rows.size() == 7 && down("0050") == "0040" && down("0040") == "0030" && down("0030") == "0020" &&
              down("0020") == "0005" && down("D020") == "0005" && down("0005").empty() && down("0000").empty(),
              std::to_string(n.rows.size()));
        check("CLI nesting: areas of the next downstream and the duplicate",
              rel_close(std::stod(nb["0040"].at("downstream_dem_area_km2")), 6.3) &&
              rel_close(std::stod(nb["0040"].at("downstream_reported_area_km2")), 6.3) &&
              nb["0020"].at("duplicate_of") == "t:D020" && nb["0005"].at("relation") == "none" &&
              nb["0040"].at("downstream_dataset") == "t");

        const lsdtt::lsdtt_csv_table k = lsdtt::load_csv_table(prefix + "_sample_basins_ksn_mn_0p450.csv");
        bool one_reach = k.rows.size() == 6;
        for (const auto& row : k.rows)
            one_reach = one_reach && row.at("n_reaches") == "1" && row.at("n_reaches_qualifying") == "1";
        check("CLI k_sn: one row per ok sample (6), each basin a single qualifying reach", one_reach,
              std::to_string(k.rows.size()));

        // Steady-state score (m/n 0.45 only). The channel is the valley floor
        // c..55 of the snapped outlet column c: one source, 56 - c nodes.
        const lsdtt::lsdtt_csv_table ss = lsdtt::load_csv_table(prefix + "_sample_basins_chi_steady_state.csv");
        std::map<std::string, lsdtt::lsdtt_csv_row> sb;
        for (const auto& row : ss.rows) sb[row.at("gauge_id")] = row;
        bool ss_ok = ss.rows.size() == 6 && ss.headers[0] == "dataset" && ss.headers[1] == "gauge_id" &&
                     ss.headers[2] == "A_0" && ss.headers[3] == "status";
        for (const auto& row : ss.rows)
        {
            const double r2 = std::stod(row.at("r2_linear_best"));
            ss_ok = ss_ok && row.at("status") == "ok" && row.at("n_sources") == "1" &&
                    std::stod(row.at("mn_best")) == 0.45 && row.at("mn_at_sweep_edge") == "1" &&
                    std::isfinite(r2) && r2 <= 1.0;
        }
        check("CLI steady state: one ok row per ok sample (6), one source, mn_best = the single m/n (edge)",
              ss_ok, std::to_string(ss.rows.size()));
        check("CLI steady state: channel nodes 56 - c (c 5: 51, c 30: 26, c 45 after the 5 px snap: 11)",
              sb["0005"].at("n_channel_nodes") == "51" && sb["0030"].at("n_channel_nodes") == "26" &&
                  sb["0050"].at("n_channel_nodes") == "11",
              sb["0005"].at("n_channel_nodes") + " " + sb["0030"].at("n_channel_nodes") + " " +
                  sb["0050"].at("n_channel_nodes"));
        check("CLI steady state: the reference m/n 0.45 (a float parameter) matches the swept 0.45, so its R^2 "
              "is the swept one",
              sb["0005"].at("reference_m_over_n") == "0.45" &&
                  sb["0005"].at("r2_linear_at_reference_mn") == sb["0005"].at("r2_linear_best"),
              sb["0005"].at("reference_m_over_n"));
        check("CLI steady state: duplicate samples on one outlet share the scores",
              sb["0020"].at("r2_linear_best") == sb["D020"].at("r2_linear_best") &&
                  sb["0020"].at("ksn_best") == sb["D020"].at("ksn_best"));
        const lsdtt::lsdtt_csv_table sw =
            lsdtt::load_csv_table(prefix + "_sample_basins_chi_steady_state_sweep.csv");
        const lsdtt::lsdtt_csv_table np =
            lsdtt::load_csv_table(prefix + "_sample_basins_chi_steady_state_points.csv");
        std::map<std::string, std::pair<int, double>> points;   // gauge -> nodes, sum of residual^2
        bool np_ok = np.headers.size() == 10 && np.headers[0] == "dataset" && np.headers[2] == "A_0";
        for (const auto& row : np.rows)
        {
            auto& p = points[row.at("gauge_id")];
            ++p.first;
            p.second += std::stod(row.at("residual")) * std::stod(row.at("residual"));
            np_ok = np_ok && row.at("is_trunk") == "1";   // one channel, no tributary
        }
        np_ok = np_ok && points.size() == 6;
        for (const auto& p : points)
            np_ok = np_ok && std::to_string(p.second.first) == sb[p.first].at("n_channel_nodes") &&
                    std::fabs(std::sqrt(p.second.second / p.second.first) -
                              std::stod(sb[p.first].at("rmse_linear_best"))) < 1e-6;
        check("CLI steady-state points: one row per channel node per sample (duplicates too), residuals give "
              "the summary rmse", np_ok, std::to_string(points.size()));
        const lsdtt::lsdtt_csv_table mb =
            lsdtt::load_csv_table(prefix + "_sample_basins_chi_steady_state_misfit_bins.csv");
        std::map<std::string, int> bins;
        for (const auto& row : mb.rows) ++bins[row.at("gauge_id")];
        bool mb_ok = bins.size() == 6;
        for (const auto& b : bins) mb_ok = mb_ok && std::to_string(b.second) == sb[b.first].at("misfit_bins");
        check("CLI steady-state misfit bins: misfit_bins rows per sample", mb_ok, std::to_string(bins.size()));

        bool sw_ok = sw.rows.size() == 6;
        for (const auto& row : sw.rows) sw_ok = sw_ok && std::stod(row.at("m_over_n")) == 0.45;
        check("CLI steady-state sweep: one row per ok sample per m/n (6 x 1)", sw_ok,
              std::to_string(sw.rows.size()));
    }
    catch (const std::exception& e)
    {
        check("CLI outputs readable", false, e.what());
    }
    std::cout << g_n_checks - g_n_failed << " / " << g_n_checks << " checks passed\n"
              << "RESULT: " << (g_n_failed == 0 ? "PASS" : "FAIL") << "\n";
    return g_n_failed == 0 ? 0 : 1;
}

} // namespace

int main(int argc, char* argv[])
{
    if (argc < 2)
    {
        std::cerr << "usage: lsdtt-test-sample-basins <work_dir>\n";
        return 2;
    }
    lsdtt::gdal_init();
    const std::string mode = argv[1];
    if (mode == "--write-fixtures" && argc == 3) return write_fixtures(argv[2]);
    if (mode == "--check-cli" && argc == 3) return check_cli(argv[2]);
    const std::string work = argv[1];
    std::cout << "lsdtt3 sample-basin tests\n";
    test_decimals();
    try { test_delineation(work); }
    catch (const std::exception& e) { check("delineation tests ran without an exception", false, e.what()); }
    try { test_stages(); }
    catch (const std::exception& e) { check("stage tests ran without an exception", false, e.what()); }
    try { test_point_snap_options(); }
    catch (const std::exception& e) { check("point snap option tests ran without an exception", false, e.what()); }
    try { test_reader(work); }
    catch (const std::exception& e) { check("reader tests ran without an exception", false, e.what()); }
    std::cout << g_n_checks - g_n_failed << " / " << g_n_checks << " checks passed\n"
              << "RESULT: " << (g_n_failed == 0 ? "PASS" : "FAIL") << "\n";
    return g_n_failed == 0 ? 0 : 1;
}
