// test_cosmo_storage_ensemble_cli.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// lsdtt-cosmo-storage analysis_mode ensemble and attribution, end to end on
// the coupling fixture (test_cosmo_storage_coupling.cpp writes the DEM and the
// sample points; lsdtt-cosmo-prediction writes the source rasters; the
// coupling network run writes the trunk profile). Two CTest stages use this
// driver:
//
//   --write-fixture <dir>  three sample points (cens_points.csv): the
//                          network outlet and the trunk pixel nearest half its
//                          drainage area, from the coupling run's
//                          _storage_profile.csv, where reach_capacity stores
//                          sand, and the upper coupling point (a channel
//                          head, where nothing is stored); then parameter,
//                          factor and list files, prefix cens_:
//                          two plain network runs (random_seed 33, 34); a
//                          seeds ensemble (33, 34); Morris (3 factors, one an
//                          int, r = 2, p = 4, seeds 33, 34); Sobol (2 factors,
//                          N = 4); a list (storage_model none / 0.5 and
//                          reach_capacity / 0.3 target fill); a no-storage list
//                          (storage_model none, two virtual velocities); a
//                          relaxed-mode list (cens_drift: target fill drift
//                          0 at the base run's settings, then 0, +0.2 and
//                          -0.2 per kyr with a 20 yr controller window,
//                          1000 + 1000 yr); an attribution over the seeds and
//                          no-storage ensembles; and five refusals.
//   (lsdtt-cosmo-storage runs them)
//   --compare <dir>        E1 every seeds-ensemble row equals the plain
//                             network run with the same parameters, for every
//                             column both files carry (relative 1e-9: the
//                             plain _storage_samples.csv prints 10 significant
//                             digits)                            (metamorphic)
//                          E2 the Morris design written equals the design
//                             rebuilt from its seed and size (exact), and the
//                             Morris table equals estimate_morris on the
//                             written rows (relative 1e-12); likewise the
//                             Sobol design and table (estimate_sobol, same
//                             bootstrap seed)                    (metamorphic)
//                          E3 the list rows carry their overrides: the
//                             storage_model none row has a storage signal of
//                             exactly 0 and no stored mass, the
//                             reach_capacity row a fill fraction and a nonzero
//                             signal; an int factor is written whole (property)
//                          E4 the attribution grid and detectable fractions
//                             equal direct calls of the attribution module on
//                             the same CSV rows (exact)          (metamorphic)
//                          E5 relaxed mode acts from the CLI: with drift 0
//                             at the base settings the rows equal the seeds
//                             ensemble's seed-33 rows (exact; columns from the
//                             apparent-erosion inversion relative 1e-12), and
//                             a drift of
//                             +0.2 / -0.2 per kyr after spin-up raises / lowers
//                             final_fill_fraction against drift 0 by more than
//                             0.1 (half the 0.2 shift of the target over the
//                             1000 yr report window). Measured 2026-12-09:
//                             0.5192 (0), 0.7493 (+0.2), 0.2799 (-0.2). Before
//                             the CLI called start_relaxed all three were equal.
//                                                         (metamorphic)
// The refusals (unknown factor, string factor, random_seed as a factor, no
// sample points, design larger than ensemble_max_runs) are separate CTest
// failure_* cases on their FATAL messages.                      (negative)
// -----------------------------------------------------------------------------

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "../../src/core/lsdtt_csv_table.hpp"
#include "../../src/core/lsdtt_data_loader.hpp"
#include "../../src/core/lsdtt_vector_utils.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_attribution_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/utils/lsdtt_sensitivity.hpp"

using namespace lsdtt;

namespace
{

int g_checks = 0, g_failures = 0;

void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok) { ++g_failures; std::cerr << "FAIL: " << what << "\n"; }
    else std::cout << "ok: " << what << "\n";
}

double to_d(const std::string& s)
{
    const char* c = s.c_str();
    char* e = nullptr;
    const double x = std::strtod(c, &e);
    if (e == c) throw std::runtime_error("not a number: \"" + s + "\"");
    return x;
}

// Relative difference, 0 for two NaNs or two equal values.
double rel_diff(double a, double b)
{
    if (std::isnan(a) && std::isnan(b)) return 0.0;
    if (a == b) return 0.0;
    if (!std::isfinite(a) || !std::isfinite(b)) return std::numeric_limits<double>::infinity();
    return std::fabs(a - b) / std::max(std::fabs(a), std::fabs(b));
}

bool same_or_both_nan(double a, double b) { return (std::isnan(a) && std::isnan(b)) || a == b; }

// -----------------------------------------------------------------------------
// Fixture
// -----------------------------------------------------------------------------
int write_fixture(const std::string& dir)
{
    // Sample points: outlet (one pixel in from the edge), mid-trunk, and a head.
    {
        const lsdtt_csv_table prof = load_csv_table(dir + "/cstore_storage_profile.csv");
        double a_out = 0.0;
        for (const auto& r : prof.rows)
            if (r.at("on_trunk") == "1") a_out = std::max(a_out, to_d(r.at("drainage_area_m2")));
        const lsdtt_csv_row* outlet = nullptr;
        const lsdtt_csv_row* mid = nullptr;
        double best_out = 0.0, best_mid = std::numeric_limits<double>::infinity();
        for (const auto& r : prof.rows)
        {
            if (r.at("on_trunk") != "1") continue;
            const double a = to_d(r.at("drainage_area_m2"));
            if (a < a_out && a > best_out) { best_out = a; outlet = &r; }
            if (std::fabs(a - 0.5 * a_out) < best_mid) { best_mid = std::fabs(a - 0.5 * a_out); mid = &r; }
        }
        if (!outlet || !mid) throw std::runtime_error("no trunk in cstore_storage_profile.csv");
        lsdtt_data_loader ld;
        ld.open_raster(dir + "/cstore_dem.tif");
        const lsdtt_raster_cpu dem(ld);
        const lsdtt_raster_meta& m = dem.get_meta();
        const lsdtt_coordinate_transform t = lsdtt_coordinate_transform::from_epsg(m.crs_wkt, 4326);
        std::ofstream pts(dir + "/cens_points.csv");
        pts.precision(12);
        pts << "sample_name,latitude,longitude\n";
        const auto put_point = [&](const std::string& name, int r, int c) {
            const lsdtt_lonlat ll = cell_center_to_lonlat(m, r, c, t);
            pts << name << "," << ll.latitude << "," << ll.longitude << "\n";
        };
        put_point("outlet", std::stoi(outlet->at("row")), std::stoi(outlet->at("col")));
        put_point("mid_trunk", std::stoi(mid->at("row")), std::stoi(mid->at("col")));
        put_point("head", m.n_rows / 2, m.n_cols / 2);   // the upper coupling point

        // For cens_left_out: the outlet, the grid corner, and a point one
        // degree north of the corner.
        std::ofstream left(dir + "/cens_left_out_points.csv");
        left.precision(12);
        const lsdtt_lonlat lo = cell_center_to_lonlat(m, std::stoi(outlet->at("row")), std::stoi(outlet->at("col")), t);
        const lsdtt_lonlat co = cell_center_to_lonlat(m, 0, 0, t);
        left << "sample_name,latitude,longitude\n"
             << "outlet," << lo.latitude << "," << lo.longitude << "\n"
             << "corner," << co.latitude << "," << co.longitude << "\n"
             << "off_dem," << co.latitude + 1.0 << "," << co.longitude << "\n";
    }
    const auto head = [&](const std::string& fname) {
        return "read_path: " + dir + "/\nread_fname: cstore_dem.tif\nwrite_path: " + dir + "/\nwrite_fname: " + fname +
               "\n";
    };
    // The network base of every run: short (150 + 100 yr), rasters off.
    const std::string net =
        "be10_concentration_raster_prefix: cpred_Be10_step_crn_conc\n"
        "al26_concentration_raster_prefix: cpred_Al26_step_crn_conc\n"
        "c14_concentration_raster_prefix: cpred_C14_step_crn_conc\n"
        "quartz_weight_raster_prefix: cpred_QUARTZ_WEIGHT\n"
        "effective_erosion_rate: 0.01\n"
        "threshold_contributing_pixels: 20\n"
        "spin_up_yr: 150\n"
        "report_window_yr: 100\n"
        "sample_points_fname: cens_points.csv\n"
        "sample_snap_max_search_radius_pixels: 10\n"
        "sample_basin_keep_incomplete: true\n"
        "single_sample_mixing_lengths_metres: 130,26000\n"
        "write_run_concentration_rasters: false\n"
        "write_storage_signal_rasters: false\n"
        "write_stored_fraction_raster: false\n"
        "write_output_format: gtiff\n";
    const auto put = [&](const std::string& name, const std::string& text) {
        std::ofstream o(dir + "/" + name);
        o << text;
    };
    put("cens_plain33.param", head("cens_plain33") + "analysis_mode: network\nrandom_seed: 33\n" + net);
    put("cens_plain34.param", head("cens_plain34") + "analysis_mode: network\nrandom_seed: 34\n" + net);
    put("cens_seeds.param", head("cens_seeds") + net +
                                "analysis_mode: ensemble\nensemble_design: seeds\nensemble_random_seeds: 33,34\n"
                                "ensemble_process_name: storage_reach_capacity\n");
    put("cens_factors.csv",
        "factor,low,high,scale\ntarget_fill_fraction,0.2,0.8,linear\nmax_storage_thickness_metres,0.5,5,log10\n"
        "spin_up_yr,100,200,linear\n");
    put("cens_morris.param", head("cens_morris") + net +
                                 "analysis_mode: ensemble\nensemble_design: morris\nensemble_random_seeds: 33,34\n"
                                 "ensemble_factors_fname: cens_factors.csv\nmorris_trajectories: 2\nmorris_levels: 4\n"
                                 "ensemble_design_seed: 7\n");
    put("cens_sobol_factors.csv",
        "factor,low,high,scale\ntarget_fill_fraction,0.2,0.8,linear\nvirtual_velocity_m_yr,50,500,log10\n");
    put("cens_sobol.param", head("cens_sobol") + net +
                                "analysis_mode: ensemble\nensemble_design: sobol\nensemble_random_seeds: 33\n"
                                "ensemble_factors_fname: cens_sobol_factors.csv\nsobol_base_samples: 4\n"
                                "sobol_bootstrap_samples: 50\nensemble_design_seed: 3\n");
    put("cens_list.csv", "storage_model,target_fill_fraction\nnone,0.5\nreach_capacity,0.3\n");
    put("cens_list.param", head("cens_list") + net +
                               "analysis_mode: ensemble\nensemble_design: list\nensemble_list_fname: cens_list.csv\n");
    // Relaxed mode: row 0 is the base run (drift 0, default window and
    // durations); rows 1-3 run long enough with a short controller window
    // for the drifting target to move the network fill.
    put("cens_drift.csv", "target_fill_drift_per_kyr,controller_window_yr,spin_up_yr,report_window_yr\n"
                          "0,200,150,100\n0,20,1000,1000\n0.2,20,1000,1000\n-0.2,20,1000,1000\n");
    put("cens_drift.param", head("cens_drift") + net +
                                "analysis_mode: ensemble\nensemble_design: list\nensemble_list_fname: cens_drift.csv\n");
    put("cens_none_list.csv", "storage_model,virtual_velocity_m_yr\nnone,130\nnone,200\n");
    put("cens_none.param", head("cens_none") + net +
                               "analysis_mode: ensemble\nensemble_design: list\nensemble_list_fname: cens_none_list.csv\n"
                               "ensemble_process_name: no_storage\n");
    put("cens_attr.param",
        "read_path: " + dir + "/\nwrite_path: " + dir +
            "/\nwrite_fname: cens_attr\nanalysis_mode: attribution\n"
            "attribution_ensembles: storage:cens_seeds_ensemble_runs.csv;no_storage:cens_none_ensemble_runs.csv:2\n"
            "attribution_baseline_fname: cens_none_ensemble_runs.csv\n"
            "attribution_apparent_x_nodes: 11\nattribution_apparent_y_nodes: 11\n"
            "attribution_two_isotope_dbe10_nodes: 11\nattribution_two_isotope_dr1410_nodes: 11\n"
            "attribution_apparent_min_x: -0.2\nattribution_apparent_max_x: 0.2\n"
            "attribution_apparent_min_y: -0.2\nattribution_apparent_max_y: 0.2\n"
            "attribution_two_isotope_min_dbe10: -0.1\nattribution_two_isotope_max_dbe10: 0.1\n"
            "attribution_two_isotope_min_dr1410: -0.1\nattribution_two_isotope_max_dr1410: 0.1\n");
    // Refusals.
    const std::string morris = "analysis_mode: ensemble\nensemble_design: morris\n";
    put("cens_bad_unknown.csv", "factor,low,high,scale\nnot_a_parameter,0,1,linear\n");
    put("cens_bad_unknown.param", head("cens_bad_unknown") + net + morris + "ensemble_factors_fname: cens_bad_unknown.csv\n");
    put("cens_bad_string.csv", "factor,low,high,scale\nstorage_model,0,1,linear\n");
    put("cens_bad_string.param", head("cens_bad_string") + net + morris + "ensemble_factors_fname: cens_bad_string.csv\n");
    put("cens_bad_seed.csv", "factor,low,high,scale\nrandom_seed,1,100,linear\n");
    put("cens_bad_seed.param", head("cens_bad_seed") + net + morris + "ensemble_factors_fname: cens_bad_seed.csv\n");
    // Samples left out are named: of three points searched within radius 0, the
    // grid corner has too few contributing pixels, and one is off the DEM.
    {
        const auto with = [](std::string t, const std::string& from, const std::string& to) {
            const std::size_t at = t.find(from);
            if (at == std::string::npos) throw std::runtime_error("fixture text not found: " + from);
            return t.replace(at, from.size(), to);
        };
        put("cens_left_out.param",
            head("cens_left_out") + "analysis_mode: network\nrandom_seed: 33\n" +
                with(with(net, "cens_points.csv", "cens_left_out_points.csv"),
                     "sample_snap_max_search_radius_pixels: 10\n", "sample_basin_snap_max_search_radius_metres: 0\n"));
    }
    std::string no_points = net;
    no_points.replace(no_points.find("sample_points_fname: cens_points.csv\n"),
                      std::string("sample_points_fname: cens_points.csv\n").size(), "");
    put("cens_bad_nopoints.param", head("cens_bad_nopoints") + no_points + "analysis_mode: ensemble\n");
    put("cens_bad_maxruns.param", head("cens_bad_maxruns") + net + morris +
                                      "ensemble_factors_fname: cens_factors.csv\nensemble_max_runs: 5\n");
    std::cout << "wrote the ensemble fixture in " << dir << "\n";
    return 0;
}

// -----------------------------------------------------------------------------
// Checks
// -----------------------------------------------------------------------------
lsdtt_csv_table load(const std::string& path)
{
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path);
    return load_csv_table(path);
}

std::vector<sensitivity::factor> load_factors(const std::string& path)
{
    std::vector<sensitivity::factor> fs;
    for (const auto& r : load(path).rows)
    {
        sensitivity::factor f;
        f.name = r.at("factor");
        f.low = to_d(r.at("low"));
        f.high = to_d(r.at("high"));
        f.scale = r.at("scale") == "log10" ? sensitivity::factor_scale::log10 : sensitivity::factor_scale::linear;
        fs.push_back(f);
    }
    return fs;
}

const char* const k_outputs[] = {"storage_Be10", "storage_R1410", "x_full", "y_full", "stored_fraction"};

// Output series (design-row order) of one seed and point from an ensemble_runs table.
std::vector<double> series(const lsdtt_csv_table& t, int seed, int pid, const std::string& out, std::size_t n_rows)
{
    std::vector<double> y(n_rows, std::numeric_limits<double>::quiet_NaN());
    for (const auto& r : t.rows)
        if (std::stoi(r.at("model_seed")) == seed && std::stoi(r.at("point_id")) == pid)
            y[static_cast<std::size_t>(std::stoi(r.at("design_row")))] = to_d(r.at(out));
    return y;
}

void check_seeds_vs_plain(const std::string& dir)
{
    const lsdtt_csv_table ens = load(dir + "/cens_seeds_ensemble_runs.csv");
    double max_rel = 0.0;
    std::size_t n_values = 0, n_cols = 0, n_rows = 0;
    bool all_found = true;
    for (int seed : {33, 34})
    {
        const lsdtt_csv_table plain = load(dir + "/cens_plain" + std::to_string(seed) + "_storage_samples.csv");
        for (const auto& pr : plain.rows)
        {
            const lsdtt_csv_row* er = nullptr;
            for (const auto& r : ens.rows)
                if (std::stoi(r.at("model_seed")) == seed && r.at("point_id") == pr.at("point_id")) er = &r;
            if (!er) { all_found = false; continue; }
            ++n_rows;
            n_cols = 0;
            for (const auto& col : plain.headers)
            {
                if (!csv_has_column(ens, col)) continue;
                ++n_cols;
                ++n_values;
                max_rel = std::max(max_rel, rel_diff(to_d(pr.at(col)), to_d(er->at(col))));
            }
        }
    }
    std::cout << "E1: " << n_rows << " rows, " << n_cols << " shared columns, " << n_values
              << " values; max relative difference " << max_rel << "\n";
    check(all_found && n_rows == 6, "E1: every plain-run sample has an ensemble row (2 seeds x 3 points)");
    check(n_cols == 21, "E1: the ensemble rows carry all 21 columns of _storage_samples.csv");
    check(max_rel <= 1e-9, "E1: seeds-ensemble rows equal the plain network runs (relative 1e-9)");
}

void check_morris(const std::string& dir)
{
    const auto factors = load_factors(dir + "/cens_factors.csv");
    const sensitivity::morris_design md = sensitivity::make_morris_design(factors.size(), 2, 4, 7);
    const lsdtt_csv_table dz = load(dir + "/cens_morris_ensemble_design.csv");
    bool design_ok = dz.rows.size() == md.n_rows();
    for (std::size_t row = 0; design_ok && row < md.n_rows(); ++row)
    {
        const auto& r = dz.rows[row];
        design_ok = design_ok && std::stoul(r.at("design_row")) == row;
        const std::size_t cf = md.changed_factor[row];
        design_ok = design_ok && r.at("changed_factor") == (cf == sensitivity::morris_design::k_no_factor
                                                                ? std::string("none")
                                                                : factors[cf].name);
        design_ok = design_ok && std::stoi(r.at("step_sign")) == md.step_sign[row];
        for (std::size_t j = 0; j < factors.size(); ++j)
        {
            design_ok = design_ok && to_d(r.at("u_" + factors[j].name)) == md.unit(row, j);
            const double x = sensitivity::factor_value_from_unit(factors[j], md.unit(row, j));
            const double used = factors[j].name == "spin_up_yr" ? static_cast<double>(std::llround(x))
                                                                : static_cast<double>(static_cast<float>(x));
            design_ok = design_ok && to_d(r.at(factors[j].name)) == used;
        }
    }
    check(design_ok, "E2: the Morris design written equals make_morris_design(3, 2, 4, seed 7), values as used");

    const lsdtt_csv_table runs = load(dir + "/cens_morris_ensemble_runs.csv");
    bool whole = runs.rows.size() == 2 * md.n_rows() * 3;
    for (const auto& r : runs.rows)
        whole = whole && to_d(r.at("spin_up_yr")) == std::floor(to_d(r.at("spin_up_yr")));
    check(whole, "E3: 48 Morris rows (16 runs x 3 points); the int factor spin_up_yr is written whole");

    const lsdtt_csv_table mt = load(dir + "/cens_morris_ensemble_morris.csv");
    double max_rel = 0.0;
    bool counts_ok = true;
    std::size_t n = 0;
    for (const auto& r : mt.rows)
    {
        const int seed = std::stoi(r.at("model_seed")), pid = std::stoi(r.at("point_id"));
        const auto y = series(runs, seed, pid, r.at("output"), md.n_rows());
        const auto res = sensitivity::estimate_morris(md, y, factors);
        std::size_t j = 0;
        while (j < factors.size() && factors[j].name != r.at("factor")) ++j;
        if (j == factors.size()) { counts_ok = false; continue; }
        const auto& m = res[j];
        for (const auto& kv : std::vector<std::pair<const char*, double>>{{"mu", m.mu},
                                                                          {"mu_star", m.mu_star},
                                                                          {"sigma", m.sigma},
                                                                          {"mu_scaled", m.mu_scaled},
                                                                          {"mu_star_scaled", m.mu_star_scaled},
                                                                          {"sigma_scaled", m.sigma_scaled}})
            max_rel = std::max(max_rel, rel_diff(to_d(r.at(kv.first)), kv.second));
        counts_ok = counts_ok && std::stoul(r.at("n_effects")) == m.n_effects &&
                    std::stoul(r.at("n_skipped")) == m.n_skipped;
        ++n;
    }
    std::cout << "E2: " << n << " Morris rows recomputed; max relative difference " << max_rel << "\n";
    check(n == 2 * 3 * 5 * 3 && counts_ok, "E2: a Morris row per seed x point x output x factor (90), counts equal");
    check(max_rel <= 1e-12, "E2: Morris table equals estimate_morris on the written rows (relative 1e-12)");
    check(load(dir + "/cens_morris_ensemble_morris_summary.csv").rows.size() == 3 * 5 * 3,
          "E2: a Morris summary row per point x output x factor (45)");

    // Sobol.
    const auto sf = load_factors(dir + "/cens_sobol_factors.csv");
    const sensitivity::saltelli_design sd = sensitivity::make_saltelli_design(sf.size(), 4, 3);
    const lsdtt_csv_table sdz = load(dir + "/cens_sobol_ensemble_design.csv");
    bool sdesign = sdz.rows.size() == sd.n_rows();
    for (std::size_t row = 0; sdesign && row < sd.n_rows(); ++row)
        for (std::size_t j = 0; j < sf.size(); ++j)
            sdesign = sdesign && to_d(sdz.rows[row].at("u_" + sf[j].name)) == sd.unit(row, j);
    check(sdesign, "E2: the Saltelli design written equals make_saltelli_design(2, 4, seed 3)");
    const lsdtt_csv_table sruns = load(dir + "/cens_sobol_ensemble_runs.csv");
    const lsdtt_csv_table st = load(dir + "/cens_sobol_ensemble_sobol.csv");
    double smax = 0.0;
    std::size_t sn = 0;
    for (const auto& r : st.rows)
    {
        const auto y = series(sruns, std::stoi(r.at("model_seed")), std::stoi(r.at("point_id")), r.at("output"),
                              sd.n_rows());
        const auto res = sensitivity::estimate_sobol(sd, y, 50, 4);
        std::size_t j = r.at("factor") == sf[0].name ? 0 : 1;
        const auto& s1 = res.factors[j].first_order;
        const auto& t = res.factors[j].total;
        for (const auto& kv : std::vector<std::pair<const char*, double>>{{"S1", s1.estimate},
                                                                          {"S1_bootstrap_se", s1.bootstrap_se},
                                                                          {"S1_ci_low", s1.ci_low},
                                                                          {"S1_ci_high", s1.ci_high},
                                                                          {"ST", t.estimate},
                                                                          {"ST_bootstrap_se", t.bootstrap_se},
                                                                          {"ST_ci_low", t.ci_low},
                                                                          {"ST_ci_high", t.ci_high}})
            smax = std::max(smax, rel_diff(to_d(r.at(kv.first)), kv.second));
        ++sn;
    }
    std::cout << "E2: " << sn << " Sobol rows recomputed; max relative difference " << smax << "\n";
    check(sn == 1 * 3 * 5 * 2, "E2: a Sobol row per seed x point x output x factor (30)");
    check(smax <= 1e-12, "E2: Sobol table equals estimate_sobol on the written rows (relative 1e-12)");
}

void check_list(const std::string& dir)
{
    // Point 1 is the network outlet (cens_points.csv), where reach_capacity stores sand.
    const lsdtt_csv_table t = load(dir + "/cens_list_ensemble_runs.csv");
    bool none_ok = true, rc_ok = true, outlet_signal = false;
    std::size_t n0 = 0, n1 = 0;
    for (const auto& r : t.rows)
    {
        if (r.at("run") == "0")
        {
            ++n0;
            none_ok = none_ok && r.at("storage_model") == "none" && to_d(r.at("target_fill_fraction")) == 0.5 &&
                      to_d(r.at("storage_Be10")) == 0.0 && to_d(r.at("storage_R1410")) == 0.0 &&
                      to_d(r.at("stored_fraction")) == 0.0 && to_d(r.at("network_stored_mass_g")) == 0.0 &&
                      std::isnan(to_d(r.at("final_fill_fraction")));
        }
        else
        {
            ++n1;
            const double ff = to_d(r.at("final_fill_fraction"));
            rc_ok = rc_ok && r.at("storage_model") == "reach_capacity" && to_d(r.at("target_fill_fraction")) == 0.3 &&
                    ff > 0.0 && ff <= 1.0 && to_d(r.at("network_stored_mass_g")) > 0.0;
            if (r.at("point_id") == "1")
                outlet_signal = to_d(r.at("stored_fraction")) > 0.0 && to_d(r.at("storage_Be10")) != 0.0 &&
                                to_d(r.at("storage_R1410")) != 0.0;
        }
    }
    check(n0 == 3 && n1 == 3, "E3: two list runs x three points");
    check(none_ok, "E3: list row storage_model none: storage signal and stored fraction exactly 0, no stored mass, "
                   "no fill fraction");
    check(rc_ok && outlet_signal, "E3: list row reach_capacity / 0.3: fill fraction in (0, 1], stored mass; at the "
                                  "outlet stored fraction > 0 and storage signals != 0");
}

void check_drift(const std::string& dir)
{
    const lsdtt_csv_table t = load(dir + "/cens_drift_ensemble_runs.csv");
    const lsdtt_csv_table seeds = load(dir + "/cens_seeds_ensemble_runs.csv");
    // Row 0 against the seeds ensemble's seed-33 rows: every column from
    // point_id to final_fill_fraction (the seeds file's order). Exact, except
    // the columns derived from the apparent-erosion-rate inversion
    // (*_apparent_erate_*, x_*, y_*), which differ in the last bits between
    // two ensembles of identical parameters (measured 2026-12-09: relative
    // <= 1.4e-15 on drift 0; concentrations, stored fraction and fill exact):
    // those to relative 1e-12.
    std::vector<std::string> cols;
    bool in = false;
    for (const auto& c : seeds.headers)
    {
        if (c == "point_id") in = true;
        if (in) cols.push_back(c);
        if (c == "final_fill_fraction") break;
    }
    std::size_t n_base = 0, n_diff = 0;
    double max_rel_inv = 0.0;
    const auto inversion_derived = [](const std::string& c) {
        return c.find("apparent_erate") != std::string::npos || c.rfind("x_", 0) == 0 || c.rfind("y_", 0) == 0;
    };
    for (const auto& r : t.rows)
    {
        if (r.at("run") != "0") continue;
        for (const auto& sr : seeds.rows)
        {
            if (sr.at("model_seed") != "33" || sr.at("point_id") != r.at("point_id")) continue;
            ++n_base;
            for (const auto& c : cols)
            {
                const double a = to_d(r.at(c)), b = to_d(sr.at(c));
                if (inversion_derived(c))
                {
                    max_rel_inv = std::max(max_rel_inv, rel_diff(a, b));
                    if (rel_diff(a, b) > 1e-12) ++n_diff;
                }
                else if (!same_or_both_nan(a, b)) ++n_diff;
            }
        }
    }
    std::cout << "E5: " << n_base << " base rows x " << cols.size() << " columns, " << n_diff
              << " differ; inversion-derived columns max relative difference " << max_rel_inv << "\n";
    check(n_base == 3 && cols.size() == 34 && n_diff == 0,
          "E5: drift 0 at the base settings equals the seeds ensemble, seed 33 (34 columns; exact, inversion-derived "
          "columns relative 1e-12)");

    std::map<std::string, double> fill;   // run -> final_fill_fraction (network-wide, same on every point)
    bool same_on_points = true;
    for (const auto& r : t.rows)
    {
        const double ff = to_d(r.at("final_fill_fraction"));
        auto it = fill.find(r.at("run"));
        if (it == fill.end()) fill[r.at("run")] = ff;
        else same_on_points = same_on_points && it->second == ff;
    }
    check(fill.size() == 4 && same_on_points, "E5: four drift runs, one final fill per run");
    const double f0 = fill.count("1") ? fill.at("1") : 0.0;
    const double fp = fill.count("2") ? fill.at("2") : 0.0;
    const double fm = fill.count("3") ? fill.at("3") : 0.0;
    std::cout << std::setprecision(6) << "E5: final_fill_fraction drift 0 " << f0 << ", +0.2/kyr " << fp
              << ", -0.2/kyr " << fm << "\n";
    check(fp - f0 > 0.1, "E5: target_fill_drift_per_kyr +0.2 raises the final fill by > 0.1 over drift 0");
    check(f0 - fm > 0.1, "E5: target_fill_drift_per_kyr -0.2 lowers the final fill by > 0.1 below drift 0");
}

void check_attribution(const std::string& dir)
{
    using namespace lsdtt::cosmo_storage;
    std::map<std::string, double> summ;
    for (const auto& r : load(dir + "/cens_attr_attribution_summary.csv").rows)
    {
        double x = 0.0;
        try { x = to_d(r.at("value")); } catch (...) { x = std::numeric_limits<double>::quiet_NaN(); }
        summ[r.at("quantity")] = x;
    }
    AttributionLimits lim;
    lim.sigma_be10 = summ.at("sigma_be10");
    lim.sigma_c14 = summ.at("sigma_c14");
    lim.buffer = summ.at("buffer");
    check(lim.sigma_be10 == static_cast<double>(0.03f) && lim.buffer == 0.0, "E4: limits as given (0.03 as float, 0)");

    struct Src { std::string name; std::string file; double prior; };
    const std::vector<Src> srcs = {{"storage", "cens_seeds_ensemble_runs.csv", 1.0},
                                   {"no_storage", "cens_none_ensemble_runs.csv", 2.0}};
    std::vector<lsdtt_csv_table> tabs;
    for (const auto& s : srcs) tabs.push_back(load(dir + "/" + s.file));
    // Baseline: mean reference values per point of the no-storage file, in row order.
    std::map<int, std::array<double, 3>> acc;
    for (const auto& r : tabs[1].rows)
    {
        auto& a = acc[std::stoi(r.at("point_id"))];
        a[0] += to_d(r.at("ref_Be10_conc"));
        a[1] += to_d(r.at("ref_R1410"));
        a[2] += 1.0;
    }
    const auto build = [&](int pid, const std::string& view) {
        std::vector<ProcessEnsemble> ens;
        for (std::size_t k = 0; k < srcs.size(); ++k)
        {
            ProcessEnsemble pe;
            pe.name = srcs[k].name;
            pe.prior = srcs[k].prior;
            for (const auto& r : tabs[k].rows)
            {
                if (std::stoi(r.at("point_id")) != pid) continue;
                if (view == "apparent")
                {
                    pe.a.push_back(to_d(r.at("x_full")));
                    pe.b.push_back(to_d(r.at("y_full")));
                }
                else
                {
                    const auto& a = acc.at(pid);
                    pe.a.push_back(to_d(r.at("full_Be10_conc")) / (a[0] / a[2]) - 1.0);
                    pe.b.push_back(to_d(r.at("full_R1410")) / (a[1] / a[2]) - 1.0);
                }
            }
            ens.push_back(pe);
        }
        return ens;
    };
    const auto reading_of = [](const std::string& s) {
        return s == "pair" ? AttributionReading::pair
                           : s == "be10_only" ? AttributionReading::be10_only : AttributionReading::ratio_only;
    };

    const lsdtt_csv_table g = load(dir + "/cens_attr_attribution_grid.csv");
    std::size_t checked = 0, mismatches = 0, sums_bad = 0, produced = 0;
    std::set<std::string> combos;
    for (std::size_t idx = 0; idx < g.rows.size(); ++idx)
    {
        const auto& r = g.rows[idx];
        combos.insert(r.at("point_id") + "/" + r.at("view") + "/" + r.at("reading"));
        // Every 7th node, plus every node with a process producing it.
        const bool np = r.at("no_process") == "1";
        if (idx % 7 != 0 && np) continue;
        const auto ens = build(std::stoi(r.at("point_id")), r.at("view"));
        const AttributionResult res =
            cosmo_storage_attribute(to_d(r.at("o_a")), to_d(r.at("o_b")), ens, lim, reading_of(r.at("reading")));
        bool same = (res.no_process_produces ? 1 : 0) == (np ? 1 : 0);
        double psum = 0.0;
        for (const auto& pa : res.processes)
        {
            same = same && same_or_both_nan(to_d(r.at("f_" + pa.name)), pa.f) &&
                   same_or_both_nan(to_d(r.at("posterior_" + pa.name)), pa.posterior);
            psum += pa.posterior;
        }
        if (!np) { ++produced; if (std::fabs(psum - 1.0) > 1e-12) ++sums_bad; }
        ++checked;
        if (!same) ++mismatches;
    }
    std::cout << "E4: " << g.rows.size() << " grid rows, " << checked << " recomputed (" << produced
              << " with a producing process), " << mismatches << " mismatches\n";
    check(combos.size() == 3 * 2 * 3 && g.rows.size() == 3 * 2 * 3 * 121,
          "E4: grid rows for 3 points x 2 views x 3 readings x 11 x 11 nodes");
    check(checked > 0 && produced > 0 && mismatches == 0,
          "E4: grid f and posteriors equal cosmo_storage_attribute on the same CSV rows (exact)");
    check(sums_bad == 0, "E4: posteriors sum to 1 where a process produces the observation (1e-12)");

    std::size_t dmis = 0, dn = 0;
    for (const auto& r : load(dir + "/cens_attr_attribution_detectable.csv").rows)
    {
        const auto ens = build(std::stoi(r.at("point_id")), r.at("view"));
        for (const auto& pe : ens)
        {
            if (pe.name != r.at("process")) continue;
            const DetectableFraction df = cosmo_storage_detectable_fraction(pe, lim, reading_of(r.at("reading")));
            ++dn;
            if (std::stoul(r.at("n_members")) != df.n_members || std::stoul(r.at("n_detectable")) != df.n_detectable ||
                to_d(r.at("fraction")) != df.fraction || to_d(r.at("prior")) != pe.prior)
                ++dmis;
        }
    }
    check(dn == 3 * 2 * 3 * 2 && dmis == 0,
          "E4: detectable fractions (36 rows) equal cosmo_storage_detectable_fraction (exact), priors as given");
}

int compare(const std::string& dir)
{
    check_seeds_vs_plain(dir);
    check_morris(dir);
    check_list(dir);
    check_drift(dir);
    check_attribution(dir);
    std::cout << g_checks << " checks, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}

}  // namespace

int main(int argc, char* argv[])
{
    if (argc != 3)
    {
        std::cerr << "Usage: lsdtt-test-cosmo-storage-ensemble-cli --write-fixture|--compare <dir>\n";
        return 2;
    }
    try
    {
        const std::string mode = argv[1], dir = argv[2];
        if (mode == "--write-fixture") return write_fixture(dir);
        if (mode == "--compare") return compare(dir);
    }
    catch (const std::exception& e)
    {
        std::cerr << "FAIL: unexpected exception: " << e.what() << "\n";
        return 1;
    }
    std::cerr << "unknown mode\n";
    return 2;
}
