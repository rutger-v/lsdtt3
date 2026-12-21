// test_cosmo_storage_coupling.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// End-to-end coupling of lsdtt-cosmo-storage (analysis_mode: network) to
// lsdtt-cosmo-prediction by file (T-V4). Three CTest stages use this driver:
//
//   --write-fixture <dir>  a projected 65 x 65 diamond-square DEM (30 m,
//                          synthetic georeference), two sample points, and
//                          the parameter files of both CLIs (and a second
//                          storage run: well_mixed_lauer_willenbring, no
//                          sample points; and a third: geometric hollows with
//                          no channel storage, failing often; a fourth:
//                          storage_model hollow_network; a fifth and sixth:
//                          storage_model event_fill with no hollows and no
//                          events, and with prescribed hollows plus one
//                          500 m^3 landslide on the trunk in year 100)
//   (lsdtt-cosmo-prediction, then lsdtt-cosmo-storage, run on them)
//   --compare <dir>        T-V4: the storage run's instantaneous rasters equal
//                          lsdtt-cosmo-prediction's accumulated rasters
//                          (quartz-weighted, multi-isotope step change) at
//                          every pixel, bit for bit, with the same nodata
//                          mask; plus the outputs are present and sane
//                          (stored fraction in [0, 1], profile rows, both
//                          samples snapped and inverted)        (metamorphic)
//                          The hollow run: hollows placed, fill fractions in
//                          [0, 1], failures recorded, failure counts in the CSV
//                          equal to the summary, the patch raster written, and
//                          stored fraction > 0 at the outlet       (property)
//                          The hollow_network run (Benda & Dunne): segments
//                          and yearly depths written, upland and routing mass
//                          balances close (1e-9), the routing takes what the
//                          upland delivers, hollows fail        (property)
//                          The event_fill runs: with no events the full
//                          concentration rasters equal the reference rasters
//                          at every pixel (float equality) and the storage
//                          signal rasters are 0 wherever finite (metamorphic);
//                          with events, event_fill_prescribed_g = 500 x 1800
//                          x 1e3 g (1e-6, the float parameter), balance
//                          relative error < 1e-9, one landslide, hollow
//                          failures delivered as debris flows, model_status
//                          hybrid, a row per link                (property)
// -----------------------------------------------------------------------------

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "../../src/core/lsdtt_data_loader.hpp"
#include "../../src/core/lsdtt_vector_utils.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_synthetic_surfaces_cpu.hpp"

using namespace lsdtt;

namespace
{

int g_checks = 0, g_failures = 0;

void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok) { ++g_failures; std::cerr << "FAIL: " << what << "\n"; }
}

int write_fixture(const std::string& dir)
{
    const int nr = 65, nc = 65;
    lsdtt_raster_cpu ds = generate_diamond_square_surface(nr, nc, 30.0, 11, 0.55, 1.0, 0.0, 20.0);
    auto& z = ds.get_data_array();
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c) z(r, c) += static_cast<float>(300.0 + 0.08 * 30.0 * (nr - r));
    lsdtt_data_loader w;
    w.write_full(ds.get_data(), ds.get_meta(), dir + "/cstore_dem.tif", raster_output_format::gtiff);

    // Two sample points on the main valley axis.
    const lsdtt_raster_meta& m = ds.get_meta();
    const lsdtt_coordinate_transform t = lsdtt_coordinate_transform::from_epsg(m.crs_wkt, 4326);
    std::ofstream pts(dir + "/cstore_points.csv");
    pts.precision(12);
    pts << "sample_name,latitude,longitude\n";
    for (int r : {nr - 4, nr / 2})
    {
        const lsdtt_lonlat ll = cell_center_to_lonlat(m, r, nc / 2, t);
        pts << "S" << r << "," << ll.latitude << "," << ll.longitude << "\n";
    }

    std::ofstream p(dir + "/cpred.param");
    p << "read_path: " << dir << "/\nread_fname: cstore_dem.tif\nwrite_path: " << dir
      << "/\nwrite_fname: cpred\n"
         "calculate_multi_isotope_step_change: true\n"
         "calculate_accumulated_crn_concentration: true\n"
         "step_change_eff_erate_old_g_cm2_yr: 0.002\n"
         "step_change_eff_erate_new_g_cm2_yr: 0.02\n"
         "time_since_change_yr: 8000\n"
         "effective_erosion_rate: 0.01\n"
         "quartz_fertility: 0.7\n"
         "write_quartz_weight_raster: true\n"
         "threshold_contributing_pixels: 20\n"
         "write_output_format: gtiff\n";
    std::ofstream s(dir + "/cstore.param");
    s << "read_path: " << dir << "/\nread_fname: cstore_dem.tif\nwrite_path: " << dir
      << "/\nwrite_fname: cstore\n"
         "analysis_mode: network\n"
         "be10_concentration_raster_prefix: cpred_Be10_step_crn_conc\n"
         "al26_concentration_raster_prefix: cpred_Al26_step_crn_conc\n"
         "c14_concentration_raster_prefix: cpred_C14_step_crn_conc\n"
         "quartz_weight_raster_prefix: cpred_QUARTZ_WEIGHT\n"
         "effective_erosion_rate: 0.01\n"
         "threshold_contributing_pixels: 20\n"
         "spin_up_yr: 300\n"
         "report_window_yr: 200\n"
         "sample_points_fname: cstore_points.csv\n"
         "sample_snap_max_search_radius_pixels: 10\n"
         "single_sample_mixing_lengths_metres: 130,26000\n"
         "write_output_format: gtiff\n";
    std::ofstream s2(dir + "/cstore_lw.param");
    s2 << "read_path: " << dir << "/\nread_fname: cstore_dem.tif\nwrite_path: " << dir
       << "/\nwrite_fname: cstore_lw\n"
          "analysis_mode: network\n"
          "storage_model: well_mixed_lauer_willenbring\n"
          "be10_concentration_raster_prefix: cpred_Be10_step_crn_conc\n"
          "c14_concentration_raster_prefix: cpred_C14_step_crn_conc\n"
          "quartz_weight_raster_prefix: cpred_QUARTZ_WEIGHT\n"
          "effective_erosion_rate: 0.01\n"
          "threshold_contributing_pixels: 20\n"
          "spin_up_yr: 300\n"
          "report_window_yr: 200\n"
          "write_output_format: gtiff\n";
    std::ofstream s3(dir + "/cstore_hollow.param");
    s3 << "read_path: " << dir << "/\nread_fname: cstore_dem.tif\nwrite_path: " << dir
       << "/\nwrite_fname: cstore_hollow\n"
          "analysis_mode: network\n"
          "storage_model: none\n"
          "hollow_model: geometric\n"
          "hollow_critical_gradient: 0.05\n"
          "hollow_trigger_return_period_yr: 5\n"
          "hollow_mean_recurrence_yr: 50\n"
          "be10_concentration_raster_prefix: cpred_Be10_step_crn_conc\n"
          "c14_concentration_raster_prefix: cpred_C14_step_crn_conc\n"
          "quartz_weight_raster_prefix: cpred_QUARTZ_WEIGHT\n"
          "effective_erosion_rate: 0.01\n"
          "threshold_contributing_pixels: 20\n"
          "spin_up_yr: 300\n"
          "report_window_yr: 200\n"
          "write_output_format: gtiff\n";
    std::ofstream s4(dir + "/cstore_hn.param");
    s4 << "read_path: " << dir << "/\nread_fname: cstore_dem.tif\nwrite_path: " << dir
       << "/\nwrite_fname: cstore_hn\n"
          "analysis_mode: network\n"
          "storage_model: hollow_network\n"
          "hollow_network_supply_spin_up_yr: 400\n"
          "depth_series_drainage_areas_km2: 0.1,1\n"
          "be10_concentration_raster_prefix: cpred_Be10_step_crn_conc\n"
          "c14_concentration_raster_prefix: cpred_C14_step_crn_conc\n"
          "quartz_weight_raster_prefix: cpred_QUARTZ_WEIGHT\n"
          "effective_erosion_rate: 0.01\n"
          "threshold_contributing_pixels: 20\n"
          "spin_up_yr: 300\n"
          "report_window_yr: 200\n"
          "write_output_format: gtiff\n";
    const std::string ef_common =
        "analysis_mode: network\n"
        "storage_model: event_fill\n"
        "be10_concentration_raster_prefix: cpred_Be10_step_crn_conc\n"
        "al26_concentration_raster_prefix: cpred_Al26_step_crn_conc\n"
        "c14_concentration_raster_prefix: cpred_C14_step_crn_conc\n"
        "quartz_weight_raster_prefix: cpred_QUARTZ_WEIGHT\n"
        "effective_erosion_rate: 0.01\n"
        "threshold_contributing_pixels: 20\n"
        "spin_up_yr: 300\n"
        "report_window_yr: 200\n"
        "write_output_format: gtiff\n";
    std::ofstream s5(dir + "/cstore_ef.param");
    s5 << "read_path: " << dir << "/\nread_fname: cstore_dem.tif\nwrite_path: " << dir
       << "/\nwrite_fname: cstore_ef\n" << ef_common;
    std::ofstream s6(dir + "/cstore_ef_events.param");
    s6 << "read_path: " << dir << "/\nread_fname: cstore_dem.tif\nwrite_path: " << dir
       << "/\nwrite_fname: cstore_ef_events\n" << ef_common
       << "hollow_model: prescribed\n"
          "hollow_trigger_return_period_yr: 5\n"
          "hollow_mean_recurrence_yr: 50\n"
          "event_fill_events_fname: ef_events.csv\n"
          "event_fill_events_snap_max_search_radius_pixels: 10\n"
          "event_fill_statistics_bands: 0,0.5,0,1;0.5,100,0,1\n"
          "write_event_fill_inventory_csv: true\n";
    // One landslide on the trunk (the lower sample point), year 100.
    {
        std::ofstream ev(dir + "/ef_events.csv");
        ev.precision(12);
        const lsdtt_lonlat ll = cell_center_to_lonlat(m, nr - 4, nc / 2, t);
        ev << "year,latitude,longitude,volume_m3,event_type\n100," << ll.latitude << "," << ll.longitude
           << ",500,landslide\n";
    }
    // grain_history (no DEM): Po samples of Ben-Israel et al. (2022), as in
    // SedRes's BeAlResTime_father.m; and a forward run with Torres durations.
    {
        std::ofstream gs(dir + "/cgh_samples.csv");
        gs << "sample_name,be10_atoms_g,be10_uncertainty_atoms_g,al26_atoms_g,al26_uncertainty_atoms_g\n"
              "P1,33000,1600,202000,21000\nP3-1,36600,1900,236000,27000\nP6-2,29800,2500,174000,21000\n";
        std::ofstream g1(dir + "/cgh_sedres.param");
        g1 << "read_path: " << dir << "/\nwrite_path: " << dir << "/\nwrite_fname: cgh_sedres\n"
              "analysis_mode: grain_history\n"
              "grain_history_mode: sedres_match\n"
              "grain_samples_fname: cgh_samples.csv\n"
              "grain_site_latitude_degrees: 45\n"
              "grain_site_elevation_metres: 50\n"
              "grain_mean_depth_metres: 6\n"
              "grain_duration_yr: 20\n"
              "n_grains: 200\n";
        std::ofstream g2(dir + "/cgh_forward.param");
        g2 << "read_path: " << dir << "/\nwrite_path: " << dir << "/\nwrite_fname: cgh_forward\n"
              "analysis_mode: grain_history\n"
              "grain_history_mode: forward\n"
              "grain_duration_distribution: tempered_pareto\n"
              "torres_t_cut_yr: 350\n"
              "grain_n_episodes: 5\n"
              "grain_mean_depth_metres: 6\n"
              "grain_initial_be10_atoms_g: 20000\n"
              "grain_initial_al26_atoms_g: 135000\n"
              "n_grains: 500\n";
    }
    std::cout << "wrote the coupling fixture in " << dir << "\n";
    return 0;
}

// grain_history CLI outputs (smoke_cosmo_storage_grain_history_*).
int compare_grain_history(const std::string& dir)
{
    auto table = [](const std::string& path) {
        std::ifstream in(path);
        std::string l, h;
        std::getline(in, h);
        std::vector<std::map<std::string, std::string>> rows;
        while (std::getline(in, l))
        {
            std::stringstream ss(l), hs(h);
            std::string c, n;
            std::map<std::string, std::string> row;
            while (std::getline(ss, c, ',') && std::getline(hs, n, ',')) row[n] = c;
            rows.push_back(row);
        }
        return rows;
    };
    const auto sum = table(dir + "/cgh_sedres_grain_history_summary.csv");
    const auto grains = table(dir + "/cgh_sedres_grain_history_grains.csv");
    check(sum.size() == 3, "sedres_match: a summary row per sample");
    check(grains.size() == 600, "sedres_match: a row per grain (3 x 200)");
    bool ordered = true, inh = true;
    for (const auto& r : sum)
    {
        const double sp = std::stod(r.at("success_percent"));
        const double f = std::stod(r.at("first_match_median_yr")), m = std::stod(r.at("residence_median_yr")),
                     l = std::stod(r.at("last_match_median_yr"));
        ordered = ordered && sp >= 0.0 && sp <= 100.0 && (sp == 0.0 || (f == m && f <= l && f > 0.0));
        // SedRes rule: max inherited Be-10 = min(Be - unc) = 29800 - 2500.
        inh = inh && std::fabs(std::stod(r.at("max_inherited_be10_atoms_g")) - 27300.0) < 1e-6;
    }
    check(ordered, "sedres_match: success in [0, 100] %, residence median = first-match median <= last");
    check(inh, "sedres_match: maximum inherited Be-10 = min over samples of (Be-10 - uncertainty)");
    bool grain_ok = true;
    for (const auto& g : grains)
        if (g.at("success") == "1")
            grain_ok = grain_ok && std::stod(g.at("residence_yr")) == std::stod(g.at("t_first_yr"));
    check(grain_ok, "sedres_match: each grain's residence = its first match (default)");

    const auto fg = table(dir + "/cgh_forward_grain_history_grains.csv");
    check(fg.size() == 500, "forward: a row per grain");
    bool fw = true;
    for (const auto& g : fg)
        fw = fw && std::stod(g.at("transit_yr")) > 0.0 && std::stod(g.at("be10_atoms_g")) > 0.0 &&
             std::stod(g.at("al26_atoms_g")) > 0.0;
    check(fw, "forward: transit times and concentrations positive");
    std::cout << g_checks << " checks, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}

lsdtt_raster_cpu read(const std::string& path)
{
    lsdtt_data_loader ld;
    ld.open_raster(path);
    return lsdtt_raster_cpu(ld);
}

int count_lines(const std::string& path)
{
    std::ifstream f(path);
    int n = 0;
    std::string line;
    while (std::getline(f, line)) ++n;
    return n;
}

int compare(const std::string& dir)
{
    long n_cmp = 0, n_bad = 0;
    for (const char* nuc : {"Be10", "Al26", "C14"})
    {
        const lsdtt_raster_cpu a = read(dir + "/cpred_" + nuc + "_crn_acc.tif");
        const lsdtt_raster_cpu b = read(dir + "/cstore_storage_inst_" + nuc + "_conc.tif");
        const int nr = a.get_meta().n_rows, nc = a.get_meta().n_cols;
        check(b.get_meta().n_rows == nr && b.get_meta().n_cols == nc, std::string("grids match ") + nuc);
        for (int r = 0; r < nr; ++r)
            for (int c = 0; c < nc; ++c)
            {
                const bool va = a.get_mask_array()(r, c) != 0, vb = b.get_mask_array()(r, c) != 0;
                if (va != vb) { ++n_bad; continue; }
                if (!va) continue;
                ++n_cmp;
                if (a.get_data_array()(r, c) != b.get_data_array()(r, c)) ++n_bad;
            }
    }
    std::cout << "T-V4: " << n_cmp << " pixel-nuclides compared, " << n_bad << " differ\n";
    check(n_bad == 0 && n_cmp > 3 * 3000, "T-V4 instantaneous run = lsdtt-cosmo-prediction accumulation, bit for bit");

    const lsdtt_raster_cpu sfr = read(dir + "/cstore_storage_stored_fraction.tif");
    double lo = 1e300, hi = -1e300;
    long nv = 0;
    for (int r = 0; r < sfr.get_meta().n_rows; ++r)
        for (int c = 0; c < sfr.get_meta().n_cols; ++c)
            if (sfr.get_mask_array()(r, c))
            {
                const double v = sfr.get_data_array()(r, c);
                lo = std::min(lo, v); hi = std::max(hi, v); ++nv;
            }
    std::cout << "stored fraction: " << nv << " pixels, " << lo << " .. " << hi << "\n";
    check(nv > 0 && lo >= 0.0 && hi <= 1.0 && hi > 0.0, "stored fraction in [0, 1] and non-zero somewhere");
    const int prof = count_lines(dir + "/cstore_storage_profile.csv");
    const int samp = count_lines(dir + "/cstore_storage_samples.csv");
    std::cout << "profile rows " << prof - 1 << ", sample rows " << samp - 1 << "\n";
    check(prof > 10, "profile written");
    check(samp == 3, "both samples snapped and written");
    // Every apparent erosion rate in the samples file is finite and positive.
    std::ifstream f(dir + "/cstore_storage_samples.csv");
    std::string line, header;
    std::getline(f, header);
    bool finite = true;
    while (std::getline(f, line))
    {
        std::stringstream ss(line), hs(header);
        std::string cell, name;
        while (std::getline(ss, cell, ',') && std::getline(hs, name, ','))
            if (name.find("apparent_erate") != std::string::npos)
                finite = finite && std::isfinite(std::stod(cell)) && std::stod(cell) > 0.0;
    }
    check(finite, "apparent erosion rates finite and positive in every run");

    // Single-sample model (Phase 4). Mixing lengths 130 m and 26 000 m at the
    // default 130 m/yr give windows of 1 yr and 200 yr = the report window. A
    // window as long as the report window gives one sample, and it must equal
    // the reported mean concentration (the same sum); a 1-yr window gives one
    // sample per year.
    {
        auto table = [](const std::string& path) {
            std::ifstream in(path);
            std::string l, h;
            std::getline(in, h);
            std::vector<std::map<std::string, std::string>> rows;
            while (std::getline(in, l))
            {
                std::stringstream ss(l), hs(h);
                std::string c, n;
                std::map<std::string, std::string> row;
                while (std::getline(ss, c, ',') && std::getline(hs, n, ',')) row[n] = c;
                rows.push_back(row);
            }
            return rows;
        };
        const auto ss = table(dir + "/cstore_storage_single_samples.csv");
        const auto sm = table(dir + "/cstore_storage_samples.csv");
        check(ss.size() == 6, "single samples: outlet + 2 points x 2 mixing lengths = 6 rows (" +
                              std::to_string(ss.size()) + ")");
        double worst = 0.0;
        bool counts = true, ens = true;
        for (const auto& row : ss)
        {
            const int w = std::stoi(row.at("window_yr"));
            const long n = std::stol(row.at("n_samples"));
            if (w == 200)
            {
                counts = counts && n == 1;
                for (const char* a : {"Be10", "R1410"})
                {
                    const std::string med = std::string(a) + "_median";
                    const std::string full = a == std::string("Be10") ? "full_Be10_conc" : "full_R1410";
                    const double x = std::stod(row.at(med)), y = std::stod(row.at(full));
                    worst = std::max(worst, std::fabs(x - y) / std::fabs(y));
                }
            }
            else
                counts = counts && w == 1 && n == 200;
            // A sample point's ensemble value is the samples file's.
            const int pid = std::stoi(row.at("point_id"));
            if (pid >= 0)
                for (const auto& srow : sm)
                    if (std::stoi(srow.at("point_id")) == pid)
                        ens = ens && std::fabs(std::stod(srow.at("full_Be10_conc")) - std::stod(row.at("full_Be10_conc")))
                                     <= 1e-9 * std::fabs(std::stod(row.at("full_Be10_conc")));
        }
        std::cout << "single samples: worst rel (report-window sample vs reported mean) " << worst << "\n";
        check(counts, "single samples: 1 sample for the 200-yr window, 200 for the 1-yr window");
        check(worst < 1e-12, "single samples: a report-window sample equals the reported mean (Be-10, C-14/Be-10)");
        check(ens, "single samples: ensemble concentrations match the samples file");
    }

    // Hollow run.
    {
        std::ifstream hf(dir + "/cstore_hollow_storage_hollows.csv");
        std::string hl, hh;
        std::getline(hf, hh);
        long rows = 0, fails = 0;
        bool fill_ok = true;
        while (std::getline(hf, hl))
        {
            std::stringstream ss(hl), hs(hh);
            std::string cell, name;
            while (std::getline(ss, cell, ',') && std::getline(hs, name, ','))
            {
                if (name == "final_fill_fraction")
                    fill_ok = fill_ok && std::stod(cell) >= 0.0 && std::stod(cell) <= 1.0;
                if (name == "n_failures") fails += std::stol(cell);
            }
            ++rows;
        }
        std::ifstream sm(dir + "/cstore_hollow_storage_summary.csv");
        long summary_fails = -1, summary_hollows = -1;
        double outlet_fs = -1.0;
        while (std::getline(sm, hl))
        {
            const auto c = hl.find(',');
            const std::string k = hl.substr(0, c), v = hl.substr(c + 1);
            if (k == "hollow_failures") summary_fails = std::stol(v);
            if (k == "hollows") summary_hollows = std::stol(v);
            if (k == "outlet_stored_fraction") outlet_fs = std::stod(v);
        }
        const lsdtt_raster_cpu patch = read(dir + "/cstore_hollow_storage_hollow_patch.tif");
        long patch_px = 0;
        for (int r = 0; r < patch.get_meta().n_rows; ++r)
            for (int c = 0; c < patch.get_meta().n_cols; ++c) patch_px += patch.get_mask_array()(r, c) != 0;
        std::cout << "hollows: " << rows << " (summary " << summary_hollows << "), " << fails << " failures (summary "
                  << summary_fails << "), " << patch_px << " patch pixels, outlet stored fraction " << outlet_fs << "\n";
        check(rows > 0 && rows == summary_hollows && fill_ok, "hollows placed, fill fractions in [0, 1]");
        check(fails > 0 && fails == summary_fails, "hollow failures recorded, CSV = summary");
        check(patch_px >= rows && outlet_fs > 0.0 && outlet_fs < 1.0, "patch raster written; outlet stored fraction in (0, 1)");
    }
    // hollow_network run.
    {
        std::ifstream sm(dir + "/cstore_hn_storage_summary.csv");
        std::map<std::string, double> v;
        std::string l;
        std::getline(sm, l);
        while (std::getline(sm, l))
        {
            const auto c = l.find(',');
            try { v[l.substr(0, c)] = std::stod(l.substr(c + 1)); } catch (...) {}
        }
        std::ifstream sg(dir + "/cstore_hn_storage_segments.csv");
        long segs = -1;
        bool depth_ok = true;
        while (std::getline(sg, l))
        {
            if (segs >= 0)
            {
                std::stringstream ss(l);
                std::string cell;
                for (int k = 0; k < 10 && std::getline(ss, cell, ','); ++k)
                    if (k == 9) depth_ok = depth_ok && std::stod(cell) >= 0.0;
            }
            ++segs;
        }
        std::ifstream ds(dir + "/cstore_hn_storage_segment_depth_series.csv");
        long years = -1;
        while (std::getline(ds, l)) ++years;
        const double bal = std::fabs(v["upland_budget_g"] + v["upland_initial_stock_g"] - v["upland_delivered_g"]
                                     - v["upland_stock_g"]) / v["upland_budget_g"];
        const double rbal = std::fabs(v["routing_lateral_g"] - v["routing_out_g"] - v["routing_stock_g"])
                            / v["routing_lateral_g"];
        std::cout << "hollow_network: " << v["hollow_network_cells"] << " cells, " << segs << " segments (summary "
                  << v["routing_segments"] << "), " << v["hollow_failures"] << " failures, " << years
                  << " years of depths; upland balance " << bal << ", routing balance " << rbal
                  << ", outlet stored fraction " << v["outlet_stored_fraction"] << "\n";
        check(segs > 0 && segs == static_cast<long>(v["routing_segments"]) && depth_ok,
              "hollow_network: segments written, depths >= 0");
        check(years == 200, "hollow_network: a depth for every reported year");
        check(bal < 1e-9 && rbal < 1e-9 && std::fabs(v["routing_lateral_g"] / v["upland_delivered_g"] - 1.0) < 1e-12,
              "hollow_network: upland and routing mass balances; routing takes what the upland delivers");
        check(v["hollow_failures"] > 0 && v["outlet_stored_fraction"] > 0.0 && v["outlet_stored_fraction"] <= 1.0,
              "hollow_network: hollows fail; outlet stored fraction in (0, 1]");
    }
    // event_fill, no hollows and no events: full = reference.
    {
        long n_cmp = 0, n_bad = 0, n_sig = 0, n_sig_bad = 0;
        for (const char* nuc : {"Be10", "Al26", "C14"})
        {
            const lsdtt_raster_cpu a = read(dir + "/cstore_ef_storage_full_" + nuc + "_conc.tif");
            const lsdtt_raster_cpu b = read(dir + "/cstore_ef_storage_ref_" + nuc + "_conc.tif");
            for (int r = 0; r < a.get_meta().n_rows; ++r)
                for (int c = 0; c < a.get_meta().n_cols; ++c)
                {
                    const bool va = a.get_mask_array()(r, c) != 0, vb = b.get_mask_array()(r, c) != 0;
                    if (va != vb) { ++n_bad; continue; }
                    if (!va) continue;
                    ++n_cmp;
                    if (a.get_data_array()(r, c) != b.get_data_array()(r, c)) ++n_bad;
                }
        }
        for (const char* sg : {"Be10", "C14", "R1410"})
        {
            const lsdtt_raster_cpu a = read(dir + "/cstore_ef_storage_signal_" + std::string(sg) + ".tif");
            for (int r = 0; r < a.get_meta().n_rows; ++r)
                for (int c = 0; c < a.get_meta().n_cols; ++c)
                    if (a.get_mask_array()(r, c) && std::isfinite(a.get_data_array()(r, c)))
                    {
                        ++n_sig;
                        if (a.get_data_array()(r, c) != 0.0f) ++n_sig_bad;
                    }
        }
        std::cout << "event_fill, no events: " << n_cmp << " pixel-nuclides full vs reference, " << n_bad
                  << " differ; " << n_sig << " finite signal pixels, " << n_sig_bad << " non-zero\n";
        check(n_bad == 0 && n_cmp > 3 * 3000, "event_fill no events: full rasters = reference rasters at every pixel");
        check(n_sig > 3000 && n_sig_bad == 0, "event_fill no events: storage signal rasters 0 wherever finite");
    }
    // event_fill with hollows and one landslide.
    {
        std::ifstream sm(dir + "/cstore_ef_events_storage_summary.csv");
        std::map<std::string, std::string> v;
        std::string l;
        std::getline(sm, l);
        while (std::getline(sm, l))
        {
            const auto c = l.find(',');
            v[l.substr(0, c)] = l.substr(c + 1);
        }
        auto d = [&](const char* k) { return v.count(k) ? std::stod(v[k]) : std::nan(""); };
        const double want = 500.0 * 1800.0 * 1.0e3;
        const double e = std::fabs(d("event_fill_prescribed_g") - want) / want;
        const int links = count_lines(dir + "/cstore_ef_events_storage_event_fill_links.csv") - 1;
        const int bands = count_lines(dir + "/cstore_ef_events_storage_event_fill_bands.csv") - 1;
        const int inv = count_lines(dir + "/cstore_ef_events_storage_event_fill_inventory.csv") - 1;
        std::cout << "event_fill, events: prescribed " << d("event_fill_prescribed_g") << " g (rel error " << e
                  << "), balance " << d("event_fill_balance_relative_error") << ", landslides " << d("n_landslides")
                  << ", debris flows " << d("n_debris_flows") << " (hollow failures " << d("hollow_failures")
                  << "), status " << v["model_status"] << ", " << links << " link rows (summary " << d("links")
                  << "), " << bands << " bands, " << inv << " inventory rows, outlet stored fraction "
                  << d("outlet_stored_fraction") << "\n";
        check(e < 1e-6, "event_fill events: event_fill_prescribed_g = 500 x 1800 x 1e3 g (1e-6)");
        check(d("event_fill_balance_relative_error") < 1e-9, "event_fill events: balance relative error < 1e-9");
        check(d("n_landslides") == 1.0, "event_fill events: one landslide");
        check(d("hollow_failures") > 0 && d("n_debris_flows") == d("hollow_failures"),
              "event_fill events: every hollow failure delivered as a debris flow");
        check(v["model_status"] == "hybrid", "event_fill: summary model_status hybrid");
        check(links == static_cast<int>(d("links")) && bands == 2, "event_fill: a row per link, a row per band");
    }
    std::cout << g_checks << " checks, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}

}  // namespace

int main(int argc, char* argv[])
{
    if (argc != 3)
    {
        std::cerr << "Usage: lsdtt-test-cosmo-storage-coupling --write-fixture|--compare <dir>\n";
        return 2;
    }
    try
    {
        const std::string mode = argv[1], dir = argv[2];
        if (mode == "--write-fixture") return write_fixture(dir);
        if (mode == "--compare") return compare(dir);
        if (mode == "--compare-grain-history") return compare_grain_history(dir);
    }
    catch (const std::exception& e)
    {
        std::cerr << "FAIL: unexpected exception: " << e.what() << "\n";
        return 1;
    }
    std::cerr << "unknown mode\n";
    return 2;
}
