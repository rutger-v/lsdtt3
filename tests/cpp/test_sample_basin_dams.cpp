// test_sample_basin_dams.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Tests for the dams upstream of sample basins (lsdtt_sample_basin_dams_cpu).
//
// On the V valley of sample_basin_fixtures.hpp the floor cell (10, c) drains
// 0.21 (60 - c) km^2, so dammed areas and storage depths follow by hand. The
// gauge is at column 20: 8.4 km^2. The T valley adds a tributary at column 30.
// Channel threshold 100 pixels (1 km^2). All dams here are made up.
//
// Usage: lsdtt-test-sample-basin-dams <work_dir>
// -----------------------------------------------------------------------------

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "../../src/core/lsdtt_csv_table.hpp"
#include "../../src/core/lsdtt_gdal_init.hpp"
#include "../../src/core/lsdtt_vector_utils.hpp"
#include "../../src/cpu/lsdtt_sample_basin_dams_cpu.hpp"
#include "sample_basin_fixtures.hpp"

namespace
{
using namespace lsdtt_test_fixtures;
int g_n_checks = 0, g_n_failed = 0;

void check(const std::string& name, bool ok, const std::string& detail = "")
{
    ++g_n_checks;
    if (!ok) ++g_n_failed;
    std::cout << (ok ? "PASS" : "FAIL") << "  " << name;
    if (!ok && !detail.empty()) std::cout << "   [" << detail << "]";
    std::cout << "\n";
}
bool close(double a, double b) { return std::fabs(a - b) <= 1e-9 * std::max(1.0, std::fabs(b)); }

template <typename F>
std::string thrown_message(F f)
{
    try { f(); }
    catch (const std::exception& e) { return e.what(); }
    return "";
}

lsdtt::lsdtt_dam dam(int row, int col, double catchment_km2, double capacity_mcm, int year = 0)
{
    lsdtt::lsdtt_dam d;
    d.point.status = lsdtt::lsdtt_point_input_status::success;
    d.point.row = row;
    d.point.col = col;
    d.point.x = 500000.0 + (col + 0.5) * k_valley_dx;
    d.point.y = 5000000.0 + (k_valley_rows - row - 0.5) * k_valley_dx;
    d.reported_area_m2 = catchment_km2 * 1e6;
    d.capacity_mcm = capacity_mcm;
    d.year = year;
    return d;
}

struct valley
{
    lsdtt::lsdtt_raster_cpu dem;
    lsdtt::lsdtt_flowinfo flow;
    std::vector<lsdtt::lsdtt_basin_sample> gauges;
    lsdtt::lsdtt_sample_basins_result basins;

    // Gauges on the valley floor at the given columns.
    explicit valley(std::vector<int> columns, bool tributary = false)
        : dem(make_valley(500000.0, 5000000.0, tributary)), flow(valley_flow(dem))
    {
        for (const int c : columns)
        {
            lsdtt::lsdtt_basin_sample s;
            static_cast<lsdtt::lsdtt_basin_sample&>(s) = dam(k_valley_floor, c, 1.0, 1.0);
            s.reported_area_m2 = static_cast<double>(flow.s_vector_size(flow.flat_index(k_valley_floor, c))) * 1e4;
            s.id_values = {"g" + std::to_string(c)};
            gauges.push_back(s);
        }
        lsdtt::lsdtt_sample_basin_options o;
        o.channel_threshold_pixels = 100;
        basins = lsdtt::delineate_sample_basins(flow, gauges, o, nullptr);
    }
    std::vector<lsdtt::lsdtt_basin_dams> measure(std::vector<lsdtt::lsdtt_dam>& dams) const
    {
        lsdtt::lsdtt_dam_matching_options o;
        o.channel_threshold_pixels = 100;
        o.snap_max_distance_m = 500.0;
        return lsdtt::measure_sample_basin_dams(flow, basins, dams, o);
    }
};

double floor_km2(int c) { return valley_floor_area_m2(c) / 1e6; }
const double k_none = std::numeric_limits<double>::quiet_NaN();

void test_storage_and_dammed_area()
{
    const valley v({20, 0});
    {
        std::vector<lsdtt::lsdtt_dam> d = {dam(10, 40, floor_km2(40), 0.42, 1970)};
        const auto r = v.measure(d);
        check("one dam on the trunk: matched where it is", d[0].matched && d[0].snap_distance_m == 0.0);
        check("storage 0.42 Mm^3 over 8.4 km^2 = 50 mm", r[0].dams.size() == 1 && close(r[0].storage_mm, 50.0),
              std::to_string(r[0].storage_mm));
        check("half the basin (20 of 40 columns) is dammed", close(r[0].dammed_area_fraction, 0.5));
        check("largest dam and year", r[0].max_capacity_mcm == 0.42 && r[0].first_year == 1970 && r[0].last_year == 1970);
        check("an incomplete basin is not measured", !r[1].measured && std::isnan(r[1].storage_mm));
    }
    {
        std::vector<lsdtt::lsdtt_dam> d = {dam(10, 50, floor_km2(50), 2.0, 1950), dam(10, 30, floor_km2(30), 1.0, 1990),
                                           dam(10, 30, floor_km2(30), k_none)};
        const auto r = v.measure(d);
        check("two in series and two on one pixel: the dammed area is counted once, 30 of 40 columns",
              close(r[0].dammed_area_fraction, 0.75), std::to_string(r[0].dammed_area_fraction));
        check("capacities add up; a missing one is counted, not assumed",
              r[0].dams.size() == 3 && close(r[0].storage_mm, 3.0 / 8.4 * 1000.0) && r[0].n_unknown_capacity == 1 &&
                  r[0].max_capacity_mcm == 2.0);
        check("years: first 1950, last 1990, one unknown",
              r[0].first_year == 1950 && r[0].last_year == 1990 && r[0].n_unknown_year == 1);
    }
    {
        std::vector<lsdtt::lsdtt_dam> d = {dam(10, 15, floor_km2(15), 5.0)};
        const auto r = v.measure(d);
        check("a dam below the gauge is not in its basin",
              r[0].measured && r[0].dams.empty() && r[0].storage_mm == 0.0 && r[0].dammed_area_fraction == 0.0 &&
                  std::isnan(r[0].max_capacity_mcm));
    }
    {
        std::vector<lsdtt::lsdtt_dam> d = {dam(10, 20, floor_km2(20), 5.0)};
        check("a dam at the gauge is in its basin, all of it dammed",
              close(v.measure(d)[0].dammed_area_fraction, 1.0));
    }
}

void test_tributary()
{
    const valley v({20}, true);
    const auto km2 = [&](int r, int c) { return static_cast<double>(v.flow.s_vector_size(v.flow.flat_index(r, c))) / 100.0; };
    // The tributary at (8, 30) and the trunk at (10, 40) share no catchment.
    std::vector<lsdtt::lsdtt_dam> d = {dam(8, 30, km2(8, 30), 1.0), dam(10, 40, km2(10, 40), 1.0)};
    const auto r = v.measure(d);
    check("dams on the trunk and a tributary: both catchments count",
          d[0].matched && d[1].matched && close(r[0].dammed_area_fraction, (km2(8, 30) + km2(10, 40)) / km2(10, 20)),
          std::to_string(r[0].dammed_area_fraction));
}

void test_position()
{
    const valley v({20});
    {
        // Mapped 3 pixels up the hillside: moved back to the channel.
        std::vector<lsdtt::lsdtt_dam> d = {dam(7, 40, floor_km2(40), 1.0)};
        const auto r = v.measure(d);
        // The channel cell of that column is 300 m away and has the dam's area.
        check("a dam mapped off the channel is moved onto it",
              d[0].matched && close(d[0].snap_distance_m, 300.0) && close(r[0].dammed_area_fraction, 0.5),
              std::to_string(d[0].snap_distance_m));
    }
    {
        // One column above the gauge, but with a catchment only the channel two
        // columns below the gauge comes within the tolerance of.
        std::vector<lsdtt::lsdtt_dam> d = {dam(8, 21, floor_km2(18) * 1.499, 1.0)};
        const auto r = v.measure(d);
        check("a dam mapped just above the gauge, whose catchment fits the river below it: left out",
              d[0].matched && r[0].dams.empty());
    }
    {
        // 200 km^2 upstream in an 8.4 km^2 basin cannot be; nothing to match.
        std::vector<lsdtt::lsdtt_dam> d = {dam(10, 40, 200.0, 900.0)};
        const auto r = v.measure(d);
        check("a dam of a much larger river, with no channel to match: left out", !d[0].matched && r[0].dams.empty());
    }
    {
        // 0.5 km^2: below the channel threshold. No catchment area: not guessed.
        std::vector<lsdtt::lsdtt_dam> d = {dam(5, 50, 0.5, 1.0), dam(5, 51, k_none, 1.0)};
        const auto r = v.measure(d);
        check("small dams and dams without a catchment area are placed by position",
              !d[0].matched && !d[1].matched && r[0].dams.size() == 2 && r[0].n_unmatched == 2 &&
                  r[0].dammed_area_fraction == 0.0 && close(r[0].storage_mm, 2.0 / 8.4 * 1000.0));
    }
    std::vector<lsdtt::lsdtt_dam> none;
    const auto r = v.measure(none);
    check("no dams: measured, zero storage", r[0].measured && r[0].storage_mm == 0.0);
}

void test_reader_and_tables(const std::string& work)
{
    std::filesystem::create_directories(work);
    const valley v({20});
    const lsdtt::lsdtt_raster_meta& meta = v.dem.get_meta();
    const auto to_lonlat = lsdtt::lsdtt_coordinate_transform::from_epsg(meta.crs_wkt, 4326);
    const std::string path = work + "/dams.csv";
    {
        std::ofstream f(path);
        f.precision(12);
        f << "GDW_ID,latitude,longitude,CATCH_SKM,CAP_MCM,TIMELINE,YEAR_DAM,PRE_YEAR,DOR_PC\n";
        const auto row = [&](int id, int c, const std::string& rest)
        {
            double x = meta.x_min + (c + 0.5) * k_valley_dx, y = meta.y_min + 10.5 * k_valley_dx;
            to_lonlat.transform_in_place(x, y);
            f << id << "," << y << "," << x << "," << rest << "\n";
        };
        row(1, 40, "4.2,0.42,,1970,-99,12.5");
        row(2, 45, "3.15,-99,Modified,-99,2001,-99");
        int id = 3;
        for (const char* t : {"Planned", "Under construction", "Removed", "Destroyed", "Replaced", "Subsumed"})
            row(id++, 40, std::string("4.2,50,") + t + ",1970,-99,0");
        f << "9,0.5,0.5,4.2,50,,1970,-99,0\n";
    }
    lsdtt::lsdtt_dams_input_options o;
    o.path = path;
    auto read = lsdtt::read_dams(meta, o);
    check("reader: 9 rows, 1 off the DEM, 6 not standing, 2 kept",
          read.n_in_file == 9 && read.n_outside_dem == 1 && read.n_not_standing == 6 && read.dams.size() == 2);
    if (read.dams.size() != 2) return;
    check("reader: values, and -99 is missing",
          read.dams[0].sample_id == "1" && close(read.dams[0].reported_area_m2, 4.2e6) &&
              read.dams[0].capacity_mcm == 0.42 && read.dams[0].year == 1970 &&
              read.dams[0].degree_of_regulation_pc == 12.5 && std::isnan(read.dams[1].capacity_mcm) &&
              read.dams[1].year == 2001 && std::isnan(read.dams[1].degree_of_regulation_pc));

    const auto basin_dams = v.measure(read.dams);
    lsdtt::write_sample_basins_csv(work + "/basins.csv", v.gauges, v.basins, {"id"}, {}, nullptr, &basin_dams);
    const auto t = lsdtt::load_csv_table(work + "/basins.csv");
    const auto& b = t.rows.at(0);
    check("basin table: the dam columns",
          b.at("n_dams") == "2" && b.at("n_dams_unmatched") == "0" && b.at("n_dams_unknown_capacity") == "1" &&
              b.at("n_dams_unknown_year") == "0" && close(std::stod(b.at("dam_storage_mm")), 50.0) &&
              b.at("max_dam_capacity_mcm") == "0.42" && b.at("max_dam_dor_pc") == "12.5" &&
              b.at("dammed_area_fraction") == "0.5" && b.at("first_dam_year") == "1970" &&
              b.at("last_dam_year") == "2001");
    lsdtt::write_sample_basins_csv(work + "/plain.csv", v.gauges, v.basins, {"id"}, {}, nullptr);
    check("basin table: no dam columns without a dams file",
          !lsdtt::csv_has_column(lsdtt::load_csv_table(work + "/plain.csv"), "n_dams"));
    lsdtt::write_sample_basins_dams_csv(work + "/list.csv", v.gauges, basin_dams, read.dams, {"id"});
    const auto l = lsdtt::load_csv_table(work + "/list.csv");
    check("dam table: one row per dam in the basin",
          l.rows.size() == 2 && l.rows[0].at("id") == "g20" && l.rows[0].at("dam_id") == "1" &&
              l.rows[0].at("dam_position") == "matched" && l.rows[1].at("dam_capacity_mcm") == "nan");

    const auto message_with = [&](auto change) { auto p = o; change(p); return thrown_message([&] { (void)lsdtt::read_dams(meta, p); }); };
    check("reader: errors name their parameter",
          message_with([](auto& p) { p.path += "x"; }).find("dams_fname") == 0 &&
              message_with([](auto& p) { p.capacity_column = "VOL"; }).find("dams_capacity_column: 'VOL'") == 0 &&
              message_with([](auto& p) { p.catchment_area_column = "A"; }).find("dams_catchment_area_column: 'A'") == 0);
    lsdtt::lsdtt_dam_matching_options bad;
    bad.area_ratio_tolerance = 1.0;
    check("a bad tolerance names its parameter",
          thrown_message([&] { lsdtt::check_dam_matching_options(bad); }).find("dams_area_mismatch_tolerance") == 0);
}
} // namespace

int main(int argc, char** argv)
{
    lsdtt::gdal_init();
    test_storage_and_dammed_area();
    test_tributary();
    test_position();
    test_reader_and_tables(argc > 1 ? argv[1] : "sample_basin_dams_work");
    std::cout << "\n" << g_n_checks - g_n_failed << " / " << g_n_checks << " checks passed\n";
    return g_n_failed == 0 ? 0 : 1;
}
