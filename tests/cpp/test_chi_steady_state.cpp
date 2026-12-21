// test_chi_steady_state.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// The chi-elevation steady-state score (lsdtt_chi_steady_state_cpu) and its
// regression primitive (compute_linear_regression_through_origin).
//
//   R    the through-origin regression on hand arrays: an exact line, a known
//        residual set (slope, R^2, RMSE, max |residual| by hand), a negative
//        R^2, degenerate input.
//   P    the pure fit and the m/n selection: exact line; known residuals with
//        both fits; the through-origin R^2 equals the erodibility calibration's
//        chi_z_r_squared formula; ties to the lower m/n; the near-best range;
//        the sweep edge; the upper-network mask; option validation.
//   S1   a steady-state branching network built so z = z0 + k_sn chi exactly
//        at m/n = 0.5 (chi from the same extraction the module uses): R^2 best
//        >= 0.999, mn_best within one sweep step of 0.5, k_sn_best = the
//        construction, not on the sweep edge.
//   S2   the same network with a knickpoint at chi_f = 0.4 chi_max (k_sn twice
//        as high below it): R^2 best below S1, max residual / relief larger,
//        and at m/n = 0.5 the max residual at least the two-node minimax bound
//        computed from the construction. R^2 at that m/n equals the
//        calibration's chi_z formula applied to the network fit's nodes.
//   S3   two lithologies (k_sn doubled east of the network's median column):
//        R^2 best below S1.
//   S4   a short network (the S1 DEM at a threshold leaving <= 2 channel
//        heads): the near-best m/n range wider than S1's.
//   S5   the reference m/n (0.45) when it is not in the sweep; a basin whose
//        outlet is below the threshold; several outlets; the CSV writers.
//
//   M    the misfit shape: the Durbin-Watson statistic by hand; bins, bend
//        share and both statistics by hand on 6 nodes; an alternating misfit
//        gives a higher statistic than an arch; offset parallel tributaries
//        give a bend share of 0; on S2 (a shared knickpoint) the bend share is
//        near 1 and the network points reproduce the summary.
//
// No segment fitting or knickpoint detection is run (plan D31): S2-S4 are
// distinguished from S1 by R^2 and the residuals alone.
//
// Fixture: red-noise surface (160 x 240 at 30 m, sd 3 m, 6 blur passes) with a
// tent tilt towards the north and south edges, pit-filled and routed "oooo"
// (as the erodibility-calibration fixtures). The basin is the largest one
// whose every pixel is at least 4 px from the grid edge. The test DEMs are
// built on that routing (flow object fixed; elevations rise strictly along
// every flow path), so chi at m/n = 0.5 is the module's chi exactly.
//
// Usage: lsdtt-test-chi-steady-state
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

#include "../../src/cpu/lsdtt_chi_extraction_cpu.hpp"
#include "../../src/cpu/lsdtt_chi_network_analysis_cpu.hpp"
#include "../../src/cpu/lsdtt_chi_steady_state_cpu.hpp"
#include "../../src/cpu/lsdtt_flowinfo_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_flow_preprocessing_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_synthetic_surfaces_cpu.hpp"
#include "../../src/utils/lsdtt_regression.hpp"

namespace
{

int g_n = 0, g_fail = 0;

void check(const std::string& name, bool ok, const std::string& detail = "")
{
    ++g_n;
    if (!ok) ++g_fail;
    std::cout << (ok ? "PASS" : "FAIL") << "  " << name;
    if (!ok && !detail.empty()) std::cout << "   [" << detail << "]";
    std::cout << "\n";
}

bool near(double a, double b, double tol) { return std::fabs(a - b) <= tol; }

std::string fmt(double v)
{
    std::ostringstream s;
    s << std::setprecision(10) << v;
    return s.str();
}

template <typename F>
bool throws(F f)
{
    try { f(); }
    catch (const std::exception&) { return true; }
    return false;
}

// The erodibility calibration's chi_z_slope / chi_z_r_squared, transcribed
// from lsdtt_erodibility_calibration_cpu.cpp (OLS through the origin, R^2
// about the centred mean).
double calibration_chi_z_r2(const std::vector<double>& chi, const std::vector<double>& z, double z0)
{
    double sxz = 0.0, sxx = 0.0, sz = 0.0;
    for (std::size_t i = 0; i < chi.size(); ++i)
    {
        const double c = chi[i], dz = z[i] - z0;
        sxz += c * dz;
        sxx += c * c;
        sz += dz;
    }
    const double slope = sxz / sxx;
    const double mz = sz / static_cast<double>(chi.size());
    double ssr = 0.0, sst = 0.0;
    for (std::size_t i = 0; i < chi.size(); ++i)
    {
        const double dz = z[i] - z0;
        const double r = dz - slope * chi[i];
        ssr += r * r;
        sst += (dz - mz) * (dz - mz);
    }
    return 1.0 - ssr / sst;
}

// ---------------------------------------------------------------------------
// R: the regression primitive
// ---------------------------------------------------------------------------
void test_regression_primitive()
{
    using lsdtt::compute_linear_regression_through_origin;
    {
        const auto r = compute_linear_regression_through_origin({0.0, 1.0, 2.0, 4.0}, {0.0, 2.5, 5.0, 10.0});
        check("R1: exact line y = 2.5 x: slope 2.5, R^2 1, sse / rmse / max residual 0",
              r.has_finite_slope && r.n_points == 4 && near(r.slope, 2.5, 1e-15) && near(r.r_squared, 1.0, 1e-15) &&
                  r.sse == 0.0 && r.rmse == 0.0 && r.max_abs_residual == 0.0,
              fmt(r.slope) + " " + fmt(r.r_squared));
    }
    {
        // x = 0..3, y = 0, 1, 3, 3: slope = 16/14 = 8/7; residuals 0, -1/7,
        // 5/7, -3/7; sse = 35/49 = 5/7; mean y 7/4, sst = 27/4; R^2 = 1 -
        // (5/7)/(27/4) = 169/189; rmse = sqrt(5/28); max |r| = 5/7.
        const auto r = compute_linear_regression_through_origin({0.0, 1.0, 2.0, 3.0}, {0.0, 1.0, 3.0, 3.0});
        check("R2: known residuals: slope 8/7, sse 5/7, sst 27/4, R^2 169/189, rmse sqrt(5/28), max 5/7",
              near(r.slope, 8.0 / 7.0, 1e-14) && near(r.sse, 5.0 / 7.0, 1e-14) && near(r.sst, 6.75, 1e-14) &&
                  near(r.r_squared, 169.0 / 189.0, 1e-14) && near(r.rmse, std::sqrt(5.0 / 28.0), 1e-14) &&
                  near(r.max_abs_residual, 5.0 / 7.0, 1e-14) && near(r.y_mean, 1.75, 1e-15),
              fmt(r.slope) + " " + fmt(r.r_squared) + " " + fmt(r.rmse) + " " + fmt(r.max_abs_residual));
    }
    {
        // y nearly constant away from the origin: the line through the origin
        // fits worse than the mean. x = 1, 2, y = 5, 5: slope = 15/5 = 3,
        // residuals 2, -1, sse 5, sst 0 -> R^2 NaN; add a third point to make
        // sst > 0: x = 1, 2, 3, y = 5, 5, 6: slope = (5+10+18)/14 = 33/14,
        // residuals 37/14, 4/14, -15/14, sse = (1369+16+225)/196 = 1610/196,
        // mean 16/3, sst = 2/3, R^2 = 1 - (1610/196)/(2/3) = 1 - 2415/196.
        const auto r = compute_linear_regression_through_origin({1.0, 2.0, 3.0}, {5.0, 5.0, 6.0});
        check("R3: a negative R^2 is kept, not clamped (1 - 2415/196)",
              near(r.r_squared, 1.0 - 2415.0 / 196.0, 1e-12) && r.r_squared < 0.0, fmt(r.r_squared));
        const auto c = compute_linear_regression_through_origin({1.0, 2.0}, {5.0, 5.0});
        check("R3: constant y: slope finite, R^2 NaN", c.has_finite_slope && std::isnan(c.r_squared));
    }
    {
        const auto z = compute_linear_regression_through_origin({0.0, 0.0}, {1.0, 2.0});
        const auto e = compute_linear_regression_through_origin({}, {});
        check("R4: all x = 0 or no points: no slope, NaN, no exception",
              !z.has_finite_slope && std::isnan(z.slope) && std::isnan(z.r_squared) && e.empty() &&
                  !e.has_finite_slope);
        check("R4: mismatched lengths throw",
              throws([] { (void)lsdtt::compute_linear_regression_through_origin({1.0, 2.0}, {1.0}); }));
    }
}

// ---------------------------------------------------------------------------
// P: the pure fit and the selection
// ---------------------------------------------------------------------------
void test_pure()
{
    using namespace lsdtt;
    {
        const std::vector<double> chi{0.0, 1.0, 2.0, 3.0, 4.0};
        std::vector<double> z;
        for (double c : chi) z.push_back(100.0 + 2.5 * c);
        const auto f = fit_chi_linearity(chi, z, 100.0);
        check("P1: exact line: r2_linear 1, k_sn 2.5 exact, free-intercept R^2 1, residuals 0",
              near(f.r2_linear, 1.0, 1e-15) && near(f.k_sn_linear, 2.5, 1e-14) &&
                  near(f.r2_free_intercept, 1.0, 1e-12) && near(f.k_sn_free_intercept, 2.5, 1e-12) &&
                  near(f.intercept_free_intercept, 100.0, 1e-12) && f.rmse_linear == 0.0 &&
                  f.max_abs_residual_linear == 0.0 && f.n_nodes == 5 && f.chi_max == 4.0 && f.relief == 10.0,
              fmt(f.r2_linear) + " " + fmt(f.k_sn_linear));
    }
    {
        // As R2 with z_outlet = 10. Free intercept on (x, z): x mean 1.5, z
        // mean 11.75, sxx 5, sxy 5.5 -> slope 1.1, intercept 10.1, sse =
        // 6.75 - 1.1 * 5.5 = 0.7, R^2 = 1 - 0.7/6.75.
        const std::vector<double> chi{0.0, 1.0, 2.0, 3.0}, z{10.0, 11.0, 13.0, 13.0};
        const auto f = fit_chi_linearity(chi, z, 10.0);
        check("P2: known residuals: through-outlet R^2 169/189, rmse sqrt(5/28), max 5/7, relief 3",
              near(f.r2_linear, 169.0 / 189.0, 1e-14) && near(f.rmse_linear, std::sqrt(5.0 / 28.0), 1e-14) &&
                  near(f.max_abs_residual_linear, 5.0 / 7.0, 1e-14) && near(f.relief, 3.0, 0.0),
              fmt(f.r2_linear));
        check("P2: free intercept slope 1.1, intercept 10.1, R^2 1 - 0.7/6.75",
              near(f.k_sn_free_intercept, 1.1, 1e-12) && near(f.intercept_free_intercept, 10.1, 1e-12) &&
                  near(f.r2_free_intercept, 1.0 - 0.7 / 6.75, 1e-12),
              fmt(f.k_sn_free_intercept) + " " + fmt(f.r2_free_intercept));
        // the mask drops the last node: chi 0..2, dz 0, 1, 3 -> slope 7/5.
        const auto m = fit_chi_linearity(chi, z, 10.0, {1, 1, 1, 0});
        check("P2: the mask selects the fitted nodes (slope 7/5 on the first three)",
              m.n_nodes == 3 && near(m.k_sn_linear, 1.4, 1e-14) && m.chi_max == 2.0, fmt(m.k_sn_linear));
    }
    {
        const std::vector<double> chi{0.0, 0.7, 1.3, 2.2, 2.9, 3.4, 4.8, 5.1};
        const std::vector<double> z{250.0, 262.0, 271.5, 290.0, 296.2, 309.9, 330.0, 338.1};
        const auto f = fit_chi_linearity(chi, z, 250.0);
        const double cal = calibration_chi_z_r2(chi, z, 250.0);
        check("P3: through-outlet R^2 equals the calibration's chi_z_r_squared formula",
              near(f.r2_linear, cal, 1e-13), fmt(f.r2_linear) + " vs " + fmt(cal));
    }
    {
        const auto s = select_chi_best_m_over_n({0.6, 0.3, 0.45, 0.2}, {0.9, 0.95, 0.95, std::nan("")}, 0.01);
        check("P4: tie in R^2 -> the lower m/n; NaN skipped",
              s.best_index == 1 && s.mn_best == 0.3 && s.r2_best == 0.95, fmt(s.mn_best));
    }
    {
        const auto s = select_chi_best_m_over_n({0.1, 0.2, 0.3, 0.4, 0.5}, {0.5, 0.94, 0.95, 0.945, 0.93}, 0.01);
        check("P5: near-best range: R^2 >= best - 0.01 -> m/n 0.2 to 0.4 (3 values), not at the edge",
              s.mn_best == 0.3 && s.mn_near_best_min == 0.2 && s.mn_near_best_max == 0.4 && s.n_near_best == 3 &&
                  !s.at_sweep_edge);
        const auto e = select_chi_best_m_over_n({0.1, 0.2, 0.3}, {0.99, 0.9, 0.8}, 0.01);
        const auto e2 = select_chi_best_m_over_n({0.3, 0.1, 0.2}, {0.99, 0.9, 0.8}, 0.01);
        check("P5: best at the first or last m/n (in value, any order) is on the sweep edge",
              e.at_sweep_edge && e2.at_sweep_edge && e2.mn_best == 0.3);
        const auto none = select_chi_best_m_over_n({0.1, 0.2}, {std::nan(""), std::nan("")}, 0.01);
        check("P5: no finite R^2 -> best_index -1", none.best_index == -1 && std::isnan(none.mn_best));
    }
    {
        const std::vector<double> chi{0.0, 0.5, 1.0, 5.0, 10.0};
        const auto u = chi_upper_network_mask(chi, {}, 0.1);
        const auto um = chi_upper_network_mask(chi, {1, 1, 1, 1, 0}, 0.1);
        check("P6: upper mask: chi > 0.1 chi_max (strict) -> 0 0 0 1 1",
              u == std::vector<std::uint8_t>{0, 0, 0, 1, 1});
        check("P6: upper mask within a mask: chi_max 5, cut 0.5 -> 0 0 1 1 0",
              um == std::vector<std::uint8_t>{0, 0, 1, 1, 0});
        // upper fit: nodes chi 5, 10 with z = 20 + 3 chi + offset -> free fit exact.
        const std::vector<double> z{0.0, 1.0, 2.0, 35.0, 50.0};
        const auto f = fit_chi_linearity(chi, z, 0.0, {}, 0.1);
        check("P6: the upper network is fitted with a free intercept (2 nodes, slope 3, R^2 1)",
              f.n_nodes_upper == 2 && near(f.k_sn_upper, 3.0, 1e-12) && near(f.r2_linear_upper, 1.0, 1e-12),
              fmt(f.k_sn_upper));
        check("P6: a fraction outside [0, 1) throws",
              throws([&] { (void)chi_upper_network_mask(chi, {}, 1.0); }) &&
                  throws([&] { (void)fit_chi_linearity(chi, z, 0.0, {}, -0.1); }));
    }
    {
        const auto d = chi_steady_state_default_m_over_n_values();
        check("P7: default sweep 0.1-1.0 step 0.025, 37 values, 0.45 and 0.5 exact members",
              d.size() == 37 && d.front() == 0.1 && d.back() == 1.0 &&
                  std::find(d.begin(), d.end(), 0.45) != d.end() && std::find(d.begin(), d.end(), 0.5) != d.end());
        lsdtt_chi_steady_state_options o;
        bool ok = true;
        o.m_over_n_values = {};
        ok = ok && throws([&] { validate_chi_steady_state_options(o); });
        o = {};
        o.m_over_n_values = {0.4, -0.1};
        ok = ok && throws([&] { validate_chi_steady_state_options(o); });
        o = {};
        o.upper_network_fraction = 1.0;
        ok = ok && throws([&] { validate_chi_steady_state_options(o); });
        o = {};
        o.A_0 = 0.0;
        ok = ok && throws([&] { validate_chi_steady_state_options(o); });
        o = {};
        validate_chi_steady_state_options(o);
        check("P7: bad options throw, the defaults validate", ok);
    }
}

void test_misfit_shape()
{
    using namespace lsdtt;
    // r = 1, -1, 2: differences -2, 3 -> 13; squares 1 + 1 + 4 = 6.
    check("M1: Durbin-Watson of 1, -1, 2 is 13/6", near(compute_durbin_watson({1.0, -1.0, 2.0}), 13.0 / 6.0, 1e-15));
    check("M1: fewer than 2 values, or all 0 -> NaN",
          std::isnan(compute_durbin_watson({1.0})) && std::isnan(compute_durbin_watson({0.0, 0.0, 0.0})));
    {
        // chi_max 6, 3 bins of width 2: {0, 1}, {2, 3}, {4, 6}; residuals give
        // means 1, 4, 1 (centred -1, 2, -1): DW = (9 + 9)/6 = 3. Overall mean
        // 2; between = 2 (1 + 4 + 1) = 12; total = 4+0+1+9+4+0 = 18; share 2/3.
        // Trunk = nodes 0, 2, 4: 0, 3, 0 -> centred -1, 2, -1: DW 3.
        const auto s = compute_chi_misfit_shape({0.0, 1.0, 2.0, 3.0, 4.0, 6.0}, {0.0, 2.0, 3.0, 5.0, 0.0, 2.0},
                                                {1, 0, 1, 0, 1, 0}, 3);
        check("M2: bins, means and centres by hand",
              s.bins.size() == 3 && s.bins[0].mean_residual == 1.0 && s.bins[1].mean_residual == 4.0 &&
                  s.bins[2].mean_residual == 1.0 && s.bins[1].chi_centre == 3.0 && s.bins[2].n_nodes == 2 &&
                  s.bins[1].n_trunk_nodes == 1 && s.bins[1].mean_residual_trunk == 3.0);
        check("M2: Durbin-Watson 3 (network and trunk), bend share 2/3",
              near(s.durbin_watson, 3.0, 1e-14) && near(s.durbin_watson_trunk, 3.0, 1e-14) &&
                  near(s.bend_share, 2.0 / 3.0, 1e-14),
              fmt(s.durbin_watson) + " " + fmt(s.durbin_watson_trunk) + " " + fmt(s.bend_share));
        const auto g = compute_chi_misfit_shape({0.0, 1.0, 9.0, 10.0}, {1.0, 1.0, 2.0, 2.0}, {}, 10);
        check("M2: empty bins are skipped (bins 0, 1, 9); no trunk -> NaN",
              g.bins.size() == 3 && g.bins[2].bin == 9 && std::isnan(g.durbin_watson_trunk));
        check("M2: two occupied bins, mismatched sizes and n_bins < 3",
              std::isnan(compute_chi_misfit_shape({0.0, 10.0}, {1.0, 2.0}, {}, 10).durbin_watson) &&
                  throws([] { (void)compute_chi_misfit_shape({0.0, 1.0}, {1.0}, {}, 5); }) &&
                  throws([] { (void)compute_chi_misfit_shape({0.0, 1.0}, {1.0, 1.0}, {}, 2); }));
    }
    {
        std::vector<double> chi, arch, lumps, fan;
        for (int i = 0; i < 200; ++i)
        {
            const double c = (i + 0.5) / 200.0;
            for (const double side : {-1.0, 1.0})
            {
                chi.push_back(c);
                arch.push_back(c * (1.0 - c));
                lumps.push_back((i / 10) % 2 ? 1.0 : -1.0);
                fan.push_back(side);
            }
        }
        const auto a = compute_chi_misfit_shape(chi, arch, {}, 20);
        const auto l = compute_chi_misfit_shape(chi, lumps, {}, 20);
        const auto f = compute_chi_misfit_shape(chi, fan, {}, 20);
        check("M3: an arch has a low Durbin-Watson (< 0.25), lumps one bin long a high one (> 3)",
              a.durbin_watson < 0.25 && l.durbin_watson > 3.0, fmt(a.durbin_watson) + " " + fmt(l.durbin_watson));
        check("M3: an arch shared by every branch has a bend share > 0.95; two offset branches have 0",
              a.bend_share > 0.95 && f.bend_share == 0.0, fmt(a.bend_share) + " " + fmt(f.bend_share));
    }
}

// ---------------------------------------------------------------------------
// Synthetic basin fixture
// ---------------------------------------------------------------------------
const int k_nr = 160, k_nc = 240, k_margin = 4, k_threshold = 50;
const double k_dx = 30.0, k_tilt = 0.02, k_z0 = 100.0, k_ksn = 30.0, k_mn_true = 0.5;

lsdtt::lsdtt_flowinfo make_flow(const lsdtt::lsdtt_raster_cpu& dem)
{
    lsdtt::lsdtt_flowinfo_options fo;
    fo.boundary_conditions = "oooo";
    fo.n_threads = 1;
    fo.build_topological_order = true;
    fo.build_s_vector = true;
    return lsdtt::lsdtt_flowinfo(dem.get_data_array(), dem.get_mask_array(), dem.get_meta(), fo);
}

struct fixture
{
    lsdtt::lsdtt_raster_cpu surface;
    lsdtt::lsdtt_flowinfo flow;
    std::int64_t outlet = -1;
    std::vector<float> chi_true;   // zero-base chi at m/n 0.5, A0 = 1, flat order
    double chi_max_channel = 0.0;  // over the channel nodes at the threshold
    std::vector<std::int64_t> channel_flats;
};

fixture make_fixture()
{
    fixture f;
    lsdtt::lsdtt_raster_cpu z = lsdtt::generate_red_noise_surface(k_nr, k_nc, k_dx, 11, 0.0, 3.0, 6, 1);
    std::vector<float> d = z.get_data();
    for (int r = 0; r < k_nr; ++r)
        for (int c = 0; c < k_nc; ++c)
            d[static_cast<std::size_t>(r) * k_nc + c] += static_cast<float>(k_tilt * k_dx * std::min(r, k_nr - 1 - r));
    f.surface = lsdtt::fill_pits(
        lsdtt::lsdtt_raster_cpu(std::move(d), std::vector<std::uint8_t>(z.get_mask()), z.get_meta()), 1e-4f,
        "oooo", 1);
    f.flow = make_flow(f.surface);

    // the largest basin whose every pixel is >= k_margin px from the edge
    std::vector<std::int64_t> cand;
    for (std::int64_t i = 0; i < static_cast<std::int64_t>(f.flow.full_grid_size()); ++i)
        if (f.flow.is_valid_cell(i) && !f.flow.is_outlet(i) && f.flow.s_vector_size(i) >= 500) cand.push_back(i);
    std::stable_sort(cand.begin(), cand.end(), [&](std::int64_t a, std::int64_t b)
                     { return f.flow.s_vector_size(a) > f.flow.s_vector_size(b); });
    for (const std::int64_t c : cand)
    {
        bool near_edge = false;
        for (const std::int64_t p : f.flow.upslope_nodes(c))
        {
            const int r = f.flow.row_from_flat(p), cc = f.flow.col_from_flat(p);
            if (r < k_margin || cc < k_margin || r >= k_nr - k_margin || cc >= k_nc - k_margin)
            { near_edge = true; break; }
        }
        if (!near_edge) { f.outlet = c; break; }
    }
    lsdtt::lsdtt_chi_options co;
    co.m_over_n = k_mn_true;
    co.A_0 = 1.0;
    f.chi_true = lsdtt::get_chi_raster_from_outlets_zero_base(f.flow, {f.outlet}, co).get_data();
    const auto ch = lsdtt::get_chi_from_outlet_zero_base_threshold(f.flow, f.outlet, k_threshold, co);
    f.channel_flats = ch.flats;
    for (float c : ch.chi) f.chi_max_channel = std::max(f.chi_max_channel, static_cast<double>(c));
    return f;
}

// A DEM on the fixture's routing: outside the basin the surface; inside,
// z[outlet] = z0 and z[p] = z[receiver] + dz(p), walked root first.
template <typename DzFn>
lsdtt::lsdtt_raster_cpu build_dem(const fixture& f, DzFn dz)
{
    std::vector<double> zd(f.surface.get_data().begin(), f.surface.get_data().end());
    for (const std::int64_t p : f.flow.upslope_nodes(f.outlet))
    {
        if (p == f.outlet) { zd[static_cast<std::size_t>(p)] = k_z0; continue; }
        const std::int64_t rec = f.flow.receiver_of(p);
        zd[static_cast<std::size_t>(p)] = zd[static_cast<std::size_t>(rec)] + dz(p, rec);
    }
    std::vector<float> zf(zd.begin(), zd.end());
    return lsdtt::lsdtt_raster_cpu(std::move(zf), std::vector<std::uint8_t>(f.surface.get_mask()),
                                   f.surface.get_meta());
}

const lsdtt::lsdtt_chi_steady_state_sweep_row* row_at(const lsdtt::lsdtt_chi_steady_state_result& r, double mn)
{
    for (const auto& row : r.sweep)
        if (std::fabs(row.m_over_n - mn) < 1e-9) return &row;
    return nullptr;
}

void print_measured(const std::string& tag, const lsdtt::lsdtt_chi_steady_state_basin_summary& b)
{
    std::cout << std::setprecision(8) << "MEASURED " << tag << ": status " << b.status << ", n_channel_nodes "
              << b.n_channel_nodes << ", n_sources " << b.n_sources << ", mn_best " << b.mn_best
              << ", r2_linear_best " << b.r2_linear_best << ", ksn_best " << b.ksn_best << ", near-best "
              << b.mn_near_best_min << "-" << b.mn_near_best_max << " (" << b.n_mn_near_best << ")"
              << ", at_edge " << b.mn_at_sweep_edge << ", r2_at_0.45 " << b.r2_linear_at_reference_mn
              << ", r2_free_at_best " << b.r2_free_intercept_at_mn_best << ", nrmse " << b.nrmse_linear_best
              << ", max_abs_residual_over_relief " << b.max_abs_residual_over_relief << ", mn_best_upper "
              << b.mn_best_upper << ", r2_best_upper " << b.r2_linear_best_upper << "\n";
}

std::int32_t count_sources(const fixture& f, int threshold)
{
    lsdtt::lsdtt_chi_options co;
    const auto c = lsdtt::get_chi_from_outlet_zero_base_threshold(f.flow, f.outlet, threshold, co);
    std::unordered_set<std::int64_t> rec(c.receiver_flats.begin(), c.receiver_flats.end());
    std::int32_t n = 0;
    for (const std::int64_t p : c.flats)
        if (!rec.count(p)) ++n;
    return n;
}

void test_synthetic()
{
    using namespace lsdtt;
    const fixture f = make_fixture();
    check("fixture: a basin was found", f.outlet >= 0);
    if (f.outlet < 0) return;
    std::cout << "fixture: outlet " << f.outlet << ", basin " << f.flow.s_vector_size(f.outlet) << " px, "
              << f.channel_flats.size() << " channel nodes, channel chi_max " << fmt(f.chi_max_channel) << "\n";
    const double step = 0.025 + 1e-9;
    const lsdtt_chi_steady_state_options opts;   // D20 sweep, A0 1, p95, 5 m

    auto chi_d = [&](std::int64_t p) { return static_cast<double>(f.chi_true[static_cast<std::size_t>(p)]); };

    // ---- S1: steady state ---------------------------------------------------
    const lsdtt_raster_cpu dem_ss = build_dem(f, [&](std::int64_t p, std::int64_t rec)
                                              { return k_ksn * (chi_d(p) - chi_d(rec)); });
    const auto r1 = score_chi_steady_state_basin(f.flow, dem_ss, f.outlet, k_threshold, opts);
    const auto& b1 = r1.basins.front();
    print_measured("S1 steady state", b1);
    check("S1: status ok, 37 sweep rows, a branching network (>= 5 heads)",
          b1.status == "ok" && r1.sweep.size() == 37 && b1.n_sources >= 5,
          b1.status + " " + std::to_string(r1.sweep.size()) + " " + std::to_string(b1.n_sources));
    check("S1: r2_linear_best >= 0.999", b1.r2_linear_best >= 0.999, fmt(b1.r2_linear_best));
    check("S1: mn_best within one sweep step of 0.5", std::fabs(b1.mn_best - k_mn_true) <= step, fmt(b1.mn_best));
    check("S1: ksn_best = 30 within 1e-4 relative", std::fabs(b1.ksn_best / k_ksn - 1.0) <= 1e-4, fmt(b1.ksn_best));
    check("S1: not on the sweep edge", !b1.mn_at_sweep_edge);
    check("S1: upper network: mn_best_upper within one step of 0.5, R^2 >= 0.999",
          std::fabs(b1.mn_best_upper - k_mn_true) <= step && b1.r2_linear_best_upper >= 0.999,
          fmt(b1.mn_best_upper) + " " + fmt(b1.r2_linear_best_upper));
    {
        const auto* r045 = row_at(r1, 0.45);
        check("S1: r2_linear_at_reference_mn is the 0.45 sweep row's R^2",
              r045 && b1.r2_linear_at_reference_mn == r045->fit.r2_linear && b1.reference_m_over_n == 0.45);
    }

    // ---- S2: knickpoint at chi_f = 0.4 chi_max, k_sn 2x below --------------
    const double chi_f = 0.4 * f.chi_max_channel;
    auto g = [&](double c) { return c < chi_f ? 2.0 * k_ksn * c : 2.0 * k_ksn * chi_f + k_ksn * (c - chi_f); };
    const lsdtt_raster_cpu dem_kp = build_dem(f, [&](std::int64_t p, std::int64_t rec)
                                              { return g(chi_d(p)) - g(chi_d(rec)); });
    const auto r2 = score_chi_steady_state_basin(f.flow, dem_kp, f.outlet, k_threshold, opts);
    const auto& b2 = r2.basins.front();
    print_measured("S2 knickpoint", b2);
    check("S2: R^2 best clearly below S1 (by > 0.005)", b2.r2_linear_best < b1.r2_linear_best - 0.005,
          fmt(b2.r2_linear_best) + " vs " + fmt(b1.r2_linear_best));
    check("S2: max |residual| / relief larger than S1 (by > 0.02)",
          b2.max_abs_residual_over_relief > b1.max_abs_residual_over_relief + 0.02,
          fmt(b2.max_abs_residual_over_relief) + " vs " + fmt(b1.max_abs_residual_over_relief));
    {
        // Two-node minimax bound at m/n 0.5: any line through the origin has
        // max |residual| >= the equal-ripple value on the node nearest chi_f
        // and the node at chi_max, |g1 - s c1| with s = (g1 + g2)/(c1 + c2).
        double c1 = 0.0, best_d = 1e300, c2 = 0.0;
        for (const std::int64_t p : f.channel_flats)
        {
            const double c = chi_d(p);
            if (std::fabs(c - chi_f) < best_d) { best_d = std::fabs(c - chi_f); c1 = c; }
            c2 = std::max(c2, c);
        }
        const double s = (g(c1) + g(c2)) / (c1 + c2);
        const double bound = std::fabs(g(c1) - s * c1);
        const auto* row = row_at(r2, k_mn_true);
        std::cout << "MEASURED S2 at m/n 0.5: max_abs_residual " << (row ? fmt(row->fit.max_abs_residual_linear) : "-")
                  << " (minimax bound " << fmt(bound) << "), R^2 " << (row ? fmt(row->fit.r2_linear) : "-") << "\n";
        check("S2: at m/n 0.5 the max |residual| >= the two-node minimax bound from the construction",
              row && row->fit.max_abs_residual_linear >= bound * (1.0 - 1e-5),
              row ? fmt(row->fit.max_abs_residual_linear) + " < " + fmt(bound) : "no row");

        // the calibration's chi_z formula on the network fit's nodes at mn_best
        lsdtt_chi_options co;
        co.m_over_n = b2.mn_best;
        const auto ch = get_chi_from_outlet_zero_base_threshold(f.flow, f.outlet, k_threshold, co);
        const auto fit = fit_chi_network(ch, dem_kp);
        std::vector<double> cc(fit.chi.begin(), fit.chi.end()), zz(fit.observed_elevation.begin(),
                                                                   fit.observed_elevation.end());
        double z0 = std::nan("");
        for (std::size_t i = 0; i < fit.flats.size(); ++i)
            if (fit.flats[i] == fit.outlet_flat) z0 = zz[i];
        const double cal = calibration_chi_z_r2(cc, zz, z0);
        check("S2: r2_linear_best equals the calibration's chi_z_r_squared on the same nodes",
              near(b2.r2_linear_best, cal, 1e-9), fmt(b2.r2_linear_best) + " vs " + fmt(cal));
    }

    // ---- M4: the misfit shape and the network points on S2 -------------------
    {
        lsdtt_chi_steady_state_options o = opts;
        o.m_over_n_values = {k_mn_true};
        check("M4: no network points unless asked for", r2.networks.empty());
        o.keep_network_points = true;
        const auto k = score_chi_steady_state_basin(f.flow, dem_kp, f.outlet, k_threshold, o);
        const auto& kb = k.basins.front();
        std::cout << "MEASURED M4 knickpoint at m/n 0.5: durbin_watson " << fmt(kb.durbin_watson) << ", trunk "
                  << fmt(kb.durbin_watson_trunk) << ", bend_share " << fmt(kb.bend_share) << "\n";
        check("M4: a knickpoint shared by the network: bend share > 0.95, Durbin-Watson < 0.25 (network, trunk)",
              kb.bend_share > 0.95 && kb.durbin_watson < 0.25 && kb.durbin_watson_trunk < 0.25);
        check("M4: one network, every channel node, outlet first",
              k.networks.size() == 1 && k.networks[0].chi.size() == f.channel_flats.size() &&
                  k.networks[0].flats[0] == f.outlet && k.networks[0].chi[0] == 0.0);
        if (k.networks.size() == 1)
        {
            const auto& n = k.networks[0];
            double sse = 0.0, mx = 0.0;
            for (const double r : n.residual) { sse += r * r; mx = std::max(mx, std::fabs(r)); }
            check("M4: the residuals give the summary's rmse and largest misfit",
                  near(std::sqrt(sse / static_cast<double>(n.residual.size())), kb.rmse_linear_best, 1e-9) &&
                      near(mx, kb.max_abs_residual_over_relief * kb.channel_relief, 1e-9));
            // the trunk is one path: from a channel head to the outlet, each
            // node the largest donor of the next
            std::unordered_set<std::int64_t> trunk;
            for (std::size_t i = 0; i < n.flats.size(); ++i) if (n.is_trunk[i]) trunk.insert(n.flats[i]);
            bool path = trunk.count(f.outlet) == 1;
            for (std::size_t i = 0; i < n.flats.size(); ++i)
            {
                const std::int64_t p = n.flats[i];
                if (p == f.outlet) continue;
                const std::int64_t rec = f.flow.receiver_of(p);
                if (trunk.count(p)) { path = path && trunk.count(rec); continue; }
                if (!trunk.count(rec)) continue;
                bool larger = false;   // a side branch joins below a larger trunk donor
                for (const std::int64_t q : trunk)
                    if (q != f.outlet && f.flow.receiver_of(q) == rec &&
                        f.flow.s_vector_size(q) >= f.flow.s_vector_size(p)) larger = true;
                path = path && larger;
            }
            check("M4: the trunk is the path of largest contributing area", path && trunk.size() > 10);
        }
    }

    // ---- S3: two lithologies ------------------------------------------------
    std::vector<int> cols;
    for (const std::int64_t p : f.channel_flats) cols.push_back(static_cast<int>(p % k_nc));
    std::nth_element(cols.begin(), cols.begin() + static_cast<std::ptrdiff_t>(cols.size() / 2), cols.end());
    const int split = cols[cols.size() / 2];
    const lsdtt_raster_cpu dem_lith = build_dem(f, [&](std::int64_t p, std::int64_t rec)
    {
        const double k = static_cast<int>(p % k_nc) < split ? k_ksn : 2.0 * k_ksn;
        return k * (chi_d(p) - chi_d(rec));
    });
    const auto r3 = score_chi_steady_state_basin(f.flow, dem_lith, f.outlet, k_threshold, opts);
    const auto& b3 = r3.basins.front();
    print_measured("S3 two lithologies (split column " + std::to_string(split) + ")", b3);
    check("S3: R^2 best clearly below S1 (by > 0.005)", b3.r2_linear_best < b1.r2_linear_best - 0.005,
          fmt(b3.r2_linear_best) + " vs " + fmt(b1.r2_linear_best));

    // ---- S4: a short network -------------------------------------------------
    const auto area = static_cast<double>(f.flow.s_vector_size(f.outlet));
    int t4 = -1;
    for (const double frac : {0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4})
    {
        const int t = static_cast<int>(frac * area);
        if (t > k_threshold && count_sources(f, t) <= 2) { t4 = t; break; }
    }
    check("S4: a threshold leaving <= 2 channel heads exists", t4 > 0);
    if (t4 > 0)
    {
        const auto r4 = score_chi_steady_state_basin(f.flow, dem_ss, f.outlet, t4, opts);
        const auto& b4 = r4.basins.front();
        print_measured("S4 short network (threshold " + std::to_string(t4) + " px)", b4);
        const double w1 = b1.mn_near_best_max - b1.mn_near_best_min;
        const double w4 = b4.mn_near_best_max - b4.mn_near_best_min;
        check("S4: <= 2 heads, still an exact line at 0.5 (R^2 best >= 0.999)",
              b4.n_sources <= 2 && b4.r2_linear_best >= 0.999, fmt(b4.r2_linear_best));
        check("S4: near-best m/n range wider than S1's", w4 > w1, fmt(w4) + " vs " + fmt(w1));
    }

    // ---- S5: reference m/n absent, a bad outlet, several outlets, CSV -------
    {
        lsdtt_chi_steady_state_options o = opts;
        o.m_over_n_values = {0.6, 0.3, 0.5, 0.4};   // unsorted, no 0.45
        const auto a = score_chi_steady_state_basin(f.flow, dem_kp, f.outlet, k_threshold, o);
        const auto* ref = row_at(r2, 0.45);
        check("S5: the reference 0.45 is computed when absent from the sweep (equals the swept value)",
              ref && a.basins.front().r2_linear_at_reference_mn == ref->fit.r2_linear && !row_at(a, 0.45),
              fmt(a.basins.front().r2_linear_at_reference_mn));
        check("S5: the sweep runs ascending",
              a.sweep.size() == 4 && a.sweep[0].m_over_n == 0.3 && a.sweep[3].m_over_n == 0.6);
    }
    std::int64_t hill = -1;
    for (const std::int64_t p : f.flow.upslope_nodes(f.outlet))
        if (f.flow.s_vector_size(p) < static_cast<std::uint64_t>(k_threshold)) { hill = p; break; }
    {
        lsdtt_chi_steady_state_options o = opts;
        o.m_over_n_values = {0.4, 0.5};
        const auto m = score_chi_steady_state_basins(f.flow, dem_ss, {f.outlet, hill}, k_threshold, o);
        check("S5: several outlets: one summary each, keyed by position; a sub-threshold outlet gets a "
              "status, no sweep rows, and does not throw",
              m.basins.size() == 2 && m.basins[0].basin_index == 0 && m.basins[1].basin_index == 1 &&
                  m.basins[0].status == "ok" && m.basins[1].status.rfind("chi_extraction_failed", 0) == 0 &&
                  m.sweep.size() == 2 && std::isnan(m.basins[1].r2_linear_best),
              m.basins.size() == 2 ? m.basins[1].status : "");

        const std::filesystem::path dir =
            std::filesystem::temp_directory_path() / "lsdtt_test_chi_steady_state";
        std::filesystem::create_directories(dir);
        const std::string fs = (dir / "sweep.csv").string(), fb = (dir / "summary.csv").string();
        write_chi_steady_state_sweep_csv(fs, m.sweep);
        write_chi_steady_state_summary_csv(fb, m.basins);
        auto lines = [](const std::string& p)
        {
            std::ifstream in(p);
            std::vector<std::string> v;
            for (std::string l; std::getline(in, l);) v.push_back(l);
            return v;
        };
        const auto ls = lines(fs), lb = lines(fb);
        auto n_fields = [](const std::string& l) { return std::count(l.begin(), l.end(), ',') + 1; };
        check("S5: sweep CSV: header + 2 rows, equal field counts",
              ls.size() == 3 && ls[0].rfind("basin_index,outlet_flat,m_over_n,", 0) == 0 &&
                  n_fields(ls[1]) == n_fields(ls[0]) && n_fields(ls[2]) == n_fields(ls[0]));
        check("S5: summary CSV: header + 2 rows, equal field counts (the failed basin's status has no comma)",
              lb.size() == 3 && lb[0].rfind("basin_index,outlet_flat,status,", 0) == 0 &&
                  lb[0].find("knickpoint") == std::string::npos &&
                  n_fields(lb[1]) == n_fields(lb[0]) && n_fields(lb[2]) == n_fields(lb[0]));
        std::filesystem::remove_all(dir);
    }
}

} // namespace

int main()
{
    test_regression_primitive();
    test_pure();
    test_misfit_shape();
    test_synthetic();
    std::cout << "\n" << (g_n - g_fail) << " / " << g_n << " checks passed\n";
    return g_fail == 0 ? 0 : 1;
}
