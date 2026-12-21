// test_sensitivity_design.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Unit test for src/utils/lsdtt_sensitivity (global sensitivity designs and
// estimators).
//
//   1. Morris design properties (Morris 1991): k + 1 rows per trajectory,
//      consecutive rows differ in one factor by +-Delta, each factor changes
//      once per trajectory, every value on the grid {0, 1/(p-1), ..., 1};
//      determinism by seed.
//   2. Linear model y = sum a_i x_i in factor units (linear and log10
//      factors): elementary effects of linear factors equal a_i (high - low)
//      exactly (to rounding), so mu* is exact and sigma = 0; a factor with a
//      zero coefficient has mu* = 0 exactly. Sobol indices of a linear model
//      with uniform factors: S1 = ST = a_i^2 w_i^2 / sum_j a_j^2 w_j^2.
//   3. Ishigami function (Ishigami, T. and Homma, T. (1990) An importance
//      quantification technique in uncertainty analysis for computer models.
//      Proc. ISUMA '90, 398-403, doi:10.1109/ISUMA.1990.151285), a = 7,
//      b = 0.1, x_i uniform on [-pi, pi]: S1 and ST from the closed forms,
//      estimated with Saltelli et al. (2010) S1 and Jansen (1999) ST and
//      compared within 4 bootstrap SE and 0.03 absolute.
//   4. Morris on Ishigami: with p = 4 every factor is uniform over the 4 grid
//      levels at every row, so E[|EE_i|] (the expected mu*) is a finite
//      average over levels, computed here exactly by enumeration. The
//      estimate is compared with it, and the ranking it implies is checked.
//   5. Non-finite outputs are skipped and counted; determinism of the
//      Saltelli design and bootstrap; refusals.
//
// Usage: lsdtt-test-sensitivity-design
// Prints one line per check and a final "RESULT: PASS|FAIL".
// -----------------------------------------------------------------------------

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../../src/utils/lsdtt_sensitivity.hpp"

using namespace lsdtt::sensitivity;

namespace
{

int n_checks = 0;
int n_failures = 0;

const double k_pi = 3.14159265358979323846;

// measured <= tolerance
void check_le(const std::string& name, double measured, double tolerance)
{
    ++n_checks;
    const bool ok = measured <= tolerance;
    if (!ok)
    {
        ++n_failures;
    }
    std::cout << (ok ? "PASS " : "FAIL ") << name << ": measured "
              << std::setprecision(6) << measured << " tolerance <= " << tolerance
              << "\n";
}

void check_true(const std::string& name, bool ok, const std::string& detail)
{
    ++n_checks;
    if (!ok)
    {
        ++n_failures;
    }
    std::cout << (ok ? "PASS " : "FAIL ") << name << ": " << detail << "\n";
}

void check_throws(const std::string& name, const std::function<void()>& f)
{
    bool threw = false;
    try
    {
        f();
    }
    catch (const std::invalid_argument&)
    {
        threw = true;
    }
    check_true("refuses " + name, threw, threw ? "threw std::invalid_argument" : "did not throw");
}

std::vector<double> run_model(const std::vector<double>& unit_points, std::size_t k,
                              const std::vector<factor>& factors,
                              const std::function<double(const std::vector<double>&)>& model)
{
    const std::size_t n_rows = unit_points.size() / k;
    std::vector<double> y(n_rows);
    std::vector<double> u(k);
    for (std::size_t r = 0; r < n_rows; ++r)
    {
        for (std::size_t j = 0; j < k; ++j)
        {
            u[j] = unit_points[r * k + j];
        }
        y[r] = model(factor_values_from_unit(factors, u));
    }
    return y;
}

double ishigami(const std::vector<double>& x)
{
    const double a = 7.0;
    const double b = 0.1;
    const double s2 = std::sin(x[1]);
    return std::sin(x[0]) + a * s2 * s2 + b * std::pow(x[2], 4) * std::sin(x[0]);
}

// ----------------------------------------------------------------------------
// 1. Morris design properties
// ----------------------------------------------------------------------------
void test_morris_design_properties()
{
    std::cout << "\n--- Morris design properties ---\n";
    struct config { std::size_t k, r, p; std::uint64_t seed; };
    const std::vector<config> configs = {{5, 50, 4, 1}, {9, 30, 6, 2}, {3, 20, 2, 3}, {1, 10, 8, 4}};
    for (const config& c : configs)
    {
        const morris_design d = make_morris_design(c.k, c.r, c.p, c.seed);
        const std::string tag = "k=" + std::to_string(c.k) + " r=" + std::to_string(c.r) +
                                " p=" + std::to_string(c.p);
        const double expected_delta = static_cast<double>(c.p) / (2.0 * static_cast<double>(c.p - 1));

        check_true("Morris " + tag + " row count",
                   d.n_rows() == c.r * (c.k + 1) && d.unit_points.size() == d.n_rows() * c.k,
                   std::to_string(d.n_rows()) + " rows, expected " + std::to_string(c.r * (c.k + 1)));

        double max_step_error = 0.0;   // | |du| - Delta |
        double max_grid_error = 0.0;   // distance of u (p-1) from an integer
        std::size_t bad_rows = 0;      // rows changing != 1 factor, or metadata mismatch
        std::size_t bad_trajectories = 0; // factor not changed exactly once
        bool in_range = true;
        for (std::size_t t = 0; t < c.r; ++t)
        {
            std::vector<int> times_changed(c.k, 0);
            const std::size_t row0 = t * (c.k + 1);
            if (d.changed_factor[row0] != morris_design::k_no_factor || d.step_sign[row0] != 0)
            {
                ++bad_rows;
            }
            for (std::size_t m = 0; m <= c.k; ++m)
            {
                const std::size_t row = row0 + m;
                for (std::size_t j = 0; j < c.k; ++j)
                {
                    const double u = d.unit(row, j);
                    in_range = in_range && u >= 0.0 && u <= 1.0;
                    const double scaled = u * static_cast<double>(c.p - 1);
                    max_grid_error = std::max(max_grid_error, std::fabs(scaled - std::round(scaled)));
                }
                if (m == 0)
                {
                    continue;
                }
                std::size_t n_diff = 0;
                std::size_t which = 0;
                for (std::size_t j = 0; j < c.k; ++j)
                {
                    if (d.unit(row, j) != d.unit(row - 1, j))
                    {
                        ++n_diff;
                        which = j;
                    }
                }
                if (n_diff != 1 || which != d.changed_factor[row])
                {
                    ++bad_rows;
                    continue;
                }
                const double du = d.unit(row, which) - d.unit(row - 1, which);
                if ((du > 0.0) != (d.step_sign[row] > 0))
                {
                    ++bad_rows;
                }
                max_step_error = std::max(max_step_error, std::fabs(std::fabs(du) - expected_delta));
                ++times_changed[which];
            }
            for (int n : times_changed)
            {
                if (n != 1)
                {
                    ++bad_trajectories;
                    break;
                }
            }
        }
        check_le("Morris " + tag + " |Delta - p/(2(p-1))|", std::fabs(d.delta - expected_delta), 0.0);
        check_true("Morris " + tag + " one factor per step, metadata consistent", bad_rows == 0,
                   std::to_string(bad_rows) + " bad rows");
        check_le("Morris " + tag + " max | |du| - Delta |", max_step_error, 1e-15);
        check_true("Morris " + tag + " each factor changes once per trajectory",
                   bad_trajectories == 0, std::to_string(bad_trajectories) + " bad trajectories");
        check_le("Morris " + tag + " max grid error |u(p-1) - round|", max_grid_error, 1e-12);
        check_true("Morris " + tag + " all u in [0, 1]", in_range, in_range ? "yes" : "no");
    }

    // Determinism.
    const morris_design a = make_morris_design(6, 25, 4, 12345);
    const morris_design b = make_morris_design(6, 25, 4, 12345);
    const morris_design c = make_morris_design(6, 25, 4, 12346);
    check_true("Morris same seed -> identical design",
               a.unit_points == b.unit_points && a.changed_factor == b.changed_factor &&
                   a.step_sign == b.step_sign,
               "compared element by element");
    check_true("Morris different seed -> different design", a.unit_points != c.unit_points,
               "compared element by element");
}

// ----------------------------------------------------------------------------
// 2. Linear model
// ----------------------------------------------------------------------------
void test_linear_model()
{
    std::cout << "\n--- Linear model y = sum a_i x_i ---\n";
    const std::vector<factor> factors = {
        {"lin_a", 0.0, 10.0, factor_scale::linear},
        {"log_b", 1e-3, 10.0, factor_scale::log10},
        {"lin_zero", -5.0, 5.0, factor_scale::linear},
        {"lin_c", 100.0, 200.0, factor_scale::linear},
        {"log_zero", 0.1, 10.0, factor_scale::log10},
    };
    const std::vector<double> coef = {2.0, 0.5, 0.0, -0.3, 0.0};
    const std::size_t k = factors.size();
    auto model = [&](const std::vector<double>& x) {
        double y = 0.0;
        for (std::size_t i = 0; i < x.size(); ++i)
        {
            y += coef[i] * x[i];
        }
        return y;
    };

    // Factor mapping.
    check_le("log10 mapping u=0.5 of [1e-3, 10] vs 10^-1",
             std::fabs(factor_value_from_unit(factors[1], 0.5) - 0.1) / 0.1, 1e-14);
    check_le("linear mapping u=0.25 of [100, 200] vs 125",
             std::fabs(factor_value_from_unit(factors[3], 0.25) - 125.0), 0.0);

    const morris_design d = make_morris_design(k, 40, 4, 7);
    const std::vector<double> y = run_model(d.unit_points, k, factors, model);
    const std::vector<double> ee = compute_morris_elementary_effects(d, y);
    const std::vector<morris_factor_result> res = estimate_morris(d, y, factors);

    for (std::size_t i : {std::size_t{0}, std::size_t{3}})
    {
        const double exact = coef[i] * (factors[i].high - factors[i].low);
        double max_err = 0.0;
        for (std::size_t t = 0; t < d.n_trajectories; ++t)
        {
            max_err = std::max(max_err, std::fabs(ee[t * k + i] - exact));
        }
        check_le("linear " + factors[i].name + " max |EE - a(high-low)| (exact " +
                     std::to_string(exact) + ")",
                 max_err, 1e-12);
        check_le("linear " + factors[i].name + " |mu* - |a|(high-low)|",
                 std::fabs(res[i].mu_star - std::fabs(exact)), 1e-12);
        check_le("linear " + factors[i].name + " |mu_star_scaled - |a||",
                 std::fabs(res[i].mu_star_scaled - std::fabs(coef[i])), 1e-12);
        check_le("linear " + factors[i].name + " sigma", res[i].sigma, 1e-12);
        check_true("linear " + factors[i].name + " n_effects = r",
                   res[i].n_effects == d.n_trajectories && res[i].n_skipped == 0,
                   std::to_string(res[i].n_effects));
    }
    for (std::size_t i : {std::size_t{2}, std::size_t{4}})
    {
        check_le("zero coefficient " + factors[i].name + " mu* (exactly 0)", res[i].mu_star, 0.0);
    }
    check_true("log factor log_b mu* > 0", res[1].mu_star > 0.0,
               "mu* = " + std::to_string(res[1].mu_star) + ", sigma = " + std::to_string(res[1].sigma));

    // Non-finite output: an interior row of trajectory 0 removes two effects.
    std::vector<double> y_nan = y;
    y_nan[2] = std::numeric_limits<double>::quiet_NaN();
    const std::vector<morris_factor_result> res_nan = estimate_morris(d, y_nan);
    std::size_t skipped = 0;
    for (const morris_factor_result& r : res_nan)
    {
        skipped += r.n_skipped;
    }
    check_true("Morris NaN in one interior row skips 2 effects", skipped == 2,
               std::to_string(skipped) + " skipped");

    // Sobol on a linear model with linear-scale uniform factors only.
    const std::vector<factor> lin_factors = {
        {"a", 0.0, 1.0, factor_scale::linear},
        {"b", 0.0, 2.0, factor_scale::linear},
        {"c", -1.0, 2.0, factor_scale::linear},
    };
    const std::vector<double> lin_coef = {1.0, 1.0, 0.5};
    auto lin_model = [&](const std::vector<double>& x) {
        return lin_coef[0] * x[0] + lin_coef[1] * x[1] + lin_coef[2] * x[2];
    };
    double total = 0.0;
    std::vector<double> part(3);
    for (std::size_t i = 0; i < 3; ++i)
    {
        const double w = lin_factors[i].high - lin_factors[i].low;
        part[i] = lin_coef[i] * lin_coef[i] * w * w;
        total += part[i];
    }
    const saltelli_design sd = make_saltelli_design(3, 4096, 21);
    const std::vector<double> ys = run_model(sd.unit_points, 3, lin_factors, lin_model);
    const sobol_result sr = estimate_sobol(sd, ys, 300, 22);
    for (std::size_t i = 0; i < 3; ++i)
    {
        const double exact = part[i] / total;
        const sobol_index& s1 = sr.factors[i].first_order;
        const sobol_index& st = sr.factors[i].total;
        std::cout << "  linear Sobol " << lin_factors[i].name << ": exact " << exact << "  S1 "
                  << s1.estimate << " (SE " << s1.bootstrap_se << ")  ST " << st.estimate
                  << " (SE " << st.bootstrap_se << ")\n";
        check_le("linear Sobol " + lin_factors[i].name + " |S1 - exact| / SE",
                 std::fabs(s1.estimate - exact) / s1.bootstrap_se, 4.0);
        check_le("linear Sobol " + lin_factors[i].name + " |ST - exact| / SE",
                 std::fabs(st.estimate - exact) / st.bootstrap_se, 4.0);
        check_le("linear Sobol " + lin_factors[i].name + " |S1 - exact|",
                 std::fabs(s1.estimate - exact), 0.03);
        check_le("linear Sobol " + lin_factors[i].name + " |ST - exact|",
                 std::fabs(st.estimate - exact), 0.03);
    }

    // Non-finite output in one Saltelli row drops that base row everywhere.
    std::vector<double> ys_nan = ys;
    ys_nan[sd.row_ab(1, 17)] = std::numeric_limits<double>::infinity();
    const sobol_result sr_nan = estimate_sobol(sd, ys_nan, 0, 1);
    check_true("Sobol non-finite AB_1 output drops one base row",
               sr_nan.n_base_dropped == 1 && sr_nan.n_base_used == 4095,
               "dropped " + std::to_string(sr_nan.n_base_dropped) + ", used " +
                   std::to_string(sr_nan.n_base_used));
}

// ----------------------------------------------------------------------------
// 3. Ishigami Sobol
// ----------------------------------------------------------------------------
void test_ishigami_sobol()
{
    std::cout << "\n--- Ishigami Sobol (a = 7, b = 0.1) ---\n";
    const double a = 7.0;
    const double b = 0.1;
    const double pi4 = std::pow(k_pi, 4);
    const double pi8 = std::pow(k_pi, 8);
    const double v = a * a / 8.0 + b * pi4 / 5.0 + b * b * pi8 / 18.0 + 0.5;
    const double v1 = b * pi4 / 5.0 + b * b * pi8 / 50.0 + 0.5;
    const double v2 = a * a / 8.0;
    const double v3 = 0.0;
    const double v13 = b * b * pi8 / 18.0 - b * b * pi8 / 50.0;
    const std::vector<double> s1_exact = {v1 / v, v2 / v, v3 / v};
    const std::vector<double> st_exact = {(v1 + v13) / v, v2 / v, (v3 + v13) / v};

    const std::vector<factor> factors = {
        {"x1", -k_pi, k_pi, factor_scale::linear},
        {"x2", -k_pi, k_pi, factor_scale::linear},
        {"x3", -k_pi, k_pi, factor_scale::linear},
    };
    const std::size_t n_base = 16384;
    const saltelli_design d = make_saltelli_design(3, n_base, 2024);
    const std::vector<double> y = run_model(d.unit_points, 3, factors, ishigami);
    const sobol_result res = estimate_sobol(d, y, 500, 99);

    std::cout << "  N = " << n_base << ", n_boot = 500, Var(exact) = " << v
              << ", Var(estimate) = " << res.variance << "\n";
    for (std::size_t i = 0; i < 3; ++i)
    {
        const sobol_index& s1 = res.factors[i].first_order;
        const sobol_index& st = res.factors[i].total;
        std::cout << std::setprecision(5) << "  " << factors[i].name << ": S1 " << s1.estimate
                  << " exact " << s1_exact[i] << " SE " << s1.bootstrap_se << " CI ["
                  << s1.ci_low << ", " << s1.ci_high << "] | ST " << st.estimate << " exact "
                  << st_exact[i] << " SE " << st.bootstrap_se << " CI [" << st.ci_low << ", "
                  << st.ci_high << "]\n";
        check_le("Ishigami " + factors[i].name + " |S1 - exact| / SE",
                 std::fabs(s1.estimate - s1_exact[i]) / s1.bootstrap_se, 4.0);
        check_le("Ishigami " + factors[i].name + " |S1 - exact|",
                 std::fabs(s1.estimate - s1_exact[i]), 0.03);
        check_le("Ishigami " + factors[i].name + " |ST - exact| / SE",
                 std::fabs(st.estimate - st_exact[i]) / st.bootstrap_se, 4.0);
        check_le("Ishigami " + factors[i].name + " |ST - exact|",
                 std::fabs(st.estimate - st_exact[i]), 0.03);
        check_true("Ishigami " + factors[i].name + " CI brackets the estimate",
                   s1.ci_low <= s1.estimate && s1.estimate <= s1.ci_high &&
                       st.ci_low <= st.estimate && st.estimate <= st.ci_high,
                   "S1 and ST");
    }

    // Determinism of design and bootstrap.
    const saltelli_design d2 = make_saltelli_design(3, n_base, 2024);
    const saltelli_design d3 = make_saltelli_design(3, n_base, 2025);
    check_true("Saltelli same seed -> identical design", d.unit_points == d2.unit_points,
               "compared element by element");
    check_true("Saltelli different seed -> different design", d.unit_points != d3.unit_points,
               "compared element by element");
    // Bootstrap determinism on a smaller design (N = 1024) to keep the run short.
    const saltelli_design ds = make_saltelli_design(3, 1024, 31);
    const std::vector<double> ys = run_model(ds.unit_points, 3, factors, ishigami);
    const sobol_result r = estimate_sobol(ds, ys, 200, 99);
    const sobol_result r2 = estimate_sobol(ds, ys, 200, 99);
    bool same = true;
    for (std::size_t i = 0; i < 3; ++i)
    {
        for (const auto& p : {std::make_pair(&r.factors[i].first_order, &r2.factors[i].first_order),
                              std::make_pair(&r.factors[i].total, &r2.factors[i].total)})
        {
            same = same && p.first->estimate == p.second->estimate &&
                   p.first->bootstrap_se == p.second->bootstrap_se &&
                   p.first->ci_low == p.second->ci_low && p.first->ci_high == p.second->ci_high;
        }
    }
    check_true("Sobol bootstrap same seed -> identical SE and CI", same, "compared with ==");
    const sobol_result r3 = estimate_sobol(ds, ys, 200, 100);
    check_true("Sobol bootstrap different seed -> different SE",
               r3.factors[0].first_order.bootstrap_se != r.factors[0].first_order.bootstrap_se,
               "compared with ==");

    // AB_i rows: column i from B, the rest from A.
    bool ab_ok = true;
    for (std::size_t i = 0; i < 3; ++i)
    {
        for (std::size_t j = 0; j < n_base; j += 997)
        {
            for (std::size_t c = 0; c < 3; ++c)
            {
                const double expected = (c == i) ? d.unit(d.row_b(j), c) : d.unit(d.row_a(j), c);
                ab_ok = ab_ok && d.unit(d.row_ab(i, j), c) == expected;
            }
        }
    }
    check_true("Saltelli AB_i = A with column i from B", ab_ok, "sampled every 997th base row");
}

// ----------------------------------------------------------------------------
// 4. Morris on Ishigami
// ----------------------------------------------------------------------------
void test_ishigami_morris()
{
    std::cout << "\n--- Ishigami Morris (p = 4) ---\n";
    const std::vector<factor> factors = {
        {"x1", -k_pi, k_pi, factor_scale::linear},
        {"x2", -k_pi, k_pi, factor_scale::linear},
        {"x3", -k_pi, k_pi, factor_scale::linear},
    };
    const std::size_t p = 4;
    const std::size_t half = p / 2;
    const double delta = static_cast<double>(p) / (2.0 * static_cast<double>(p - 1));
    auto level_value = [&](std::size_t l) {
        return factor_value_from_unit(factors[0], static_cast<double>(l) / static_cast<double>(p - 1));
    };

    // Exact E|EE_i|: factor i steps from a lower level l in {0, .., p/2-1}
    // (the sign does not change |EE|); the other factors are uniform over the
    // p levels, independently.
    std::vector<double> expected(3, 0.0);
    std::vector<double> expected_sq(3, 0.0);
    for (std::size_t i = 0; i < 3; ++i)
    {
        std::size_t count = 0;
        for (std::size_t l = 0; l < half; ++l)
        {
            for (std::size_t o1 = 0; o1 < p; ++o1)
            {
                for (std::size_t o2 = 0; o2 < p; ++o2)
                {
                    std::vector<double> x0(3);
                    std::size_t other = 0;
                    for (std::size_t j = 0; j < 3; ++j)
                    {
                        if (j == i)
                        {
                            x0[j] = level_value(l);
                        }
                        else
                        {
                            x0[j] = level_value(other == 0 ? o1 : o2);
                            ++other;
                        }
                    }
                    std::vector<double> x1 = x0;
                    x1[i] = level_value(l + half);
                    const double e = std::fabs((ishigami(x1) - ishigami(x0)) / delta);
                    expected[i] += e;
                    expected_sq[i] += e * e;
                    ++count;
                }
            }
        }
        expected[i] /= static_cast<double>(count);
        expected_sq[i] /= static_cast<double>(count);
    }

    const std::size_t r = 1000;
    bool ranking_ok = true;
    for (std::uint64_t seed = 1; seed <= 5; ++seed)
    {
        const morris_design d = make_morris_design(3, r, p, seed);
        const std::vector<double> y = run_model(d.unit_points, 3, factors, ishigami);
        const std::vector<morris_factor_result> res = estimate_morris(d, y);
        std::cout << std::setprecision(5) << "  seed " << seed << " r = " << r << ": mu* = "
                  << res[0].mu_star << ", " << res[1].mu_star << ", " << res[2].mu_star
                  << " (exact E|EE| " << expected[0] << ", " << expected[1] << ", "
                  << expected[2] << "); sigma = " << res[0].sigma << ", " << res[1].sigma
                  << ", " << res[2].sigma << "\n";
        for (std::size_t i = 0; i < 3; ++i)
        {
            // |EE| of x2 is the same at every level combination (7 * 0.75 /
            // Delta), so its spread is zero and mu* must equal it to rounding.
            const double var_abs = expected_sq[i] - expected[i] * expected[i];
            const std::string name = "Morris Ishigami seed " + std::to_string(seed) + " " +
                                     factors[i].name;
            if (var_abs <= 1e-12 * expected_sq[i])
            {
                check_le(name + " |mu* - E|EE|| (|EE| constant)",
                         std::fabs(res[i].mu_star - expected[i]), 1e-12);
                continue;
            }
            const double se = std::sqrt(var_abs) / std::sqrt(static_cast<double>(r));
            check_le(name + " |mu* - E|EE|| / SE (SE " + std::to_string(se) + ")",
                     std::fabs(res[i].mu_star - expected[i]) / se, 4.0);
        }
        ranking_ok = ranking_ok && res[0].mu_star > res[2].mu_star && res[1].mu_star > res[2].mu_star;
    }
    check_true("Morris Ishigami r = 1000, seeds 1-5: mu*(x1), mu*(x2) > mu*(x3)", ranking_ok,
               "exact E|EE| order x2 > x1 > x3");

    // Small r (as in practice): reported, not asserted.
    for (std::uint64_t seed = 1; seed <= 5; ++seed)
    {
        const morris_design d = make_morris_design(3, 10, p, seed);
        const std::vector<double> y = run_model(d.unit_points, 3, factors, ishigami);
        const std::vector<morris_factor_result> res = estimate_morris(d, y);
        std::cout << "  (info) seed " << seed << " r = 10: mu* = " << res[0].mu_star << ", "
                  << res[1].mu_star << ", " << res[2].mu_star << "\n";
    }
}

// ----------------------------------------------------------------------------
// 5. Refusals
// ----------------------------------------------------------------------------
void test_refusals()
{
    std::cout << "\n--- Refusals ---\n";
    check_throws("Morris k = 0", [] { make_morris_design(0, 10, 4, 1); });
    check_throws("Morris r = 0", [] { make_morris_design(3, 0, 4, 1); });
    check_throws("Morris p odd (3)", [] { make_morris_design(3, 10, 3, 1); });
    check_throws("Morris p = 0", [] { make_morris_design(3, 10, 0, 1); });
    check_throws("Saltelli k = 0", [] { make_saltelli_design(0, 10, 1); });
    check_throws("Saltelli N = 1", [] { make_saltelli_design(3, 1, 1); });
    check_throws("empty factor list", [] { validate_factors({}); });
    check_throws("low == high", [] { validate_factors({{"f", 1.0, 1.0, factor_scale::linear}}); });
    check_throws("low > high", [] { validate_factors({{"f", 2.0, 1.0, factor_scale::linear}}); });
    check_throws("log10 with low = 0", [] { validate_factors({{"f", 0.0, 1.0, factor_scale::log10}}); });
    check_throws("log10 with low < 0", [] { validate_factors({{"f", -1.0, 1.0, factor_scale::log10}}); });
    check_throws("non-finite bound",
                 [] { validate_factors({{"f", 0.0, std::numeric_limits<double>::infinity(), factor_scale::linear}}); });
    check_throws("u > 1", [] { factor_value_from_unit({"f", 0.0, 1.0, factor_scale::linear}, 1.5); });
    check_throws("design row length", [] {
        factor_values_from_unit({{"f", 0.0, 1.0, factor_scale::linear}}, {0.1, 0.2});
    });
    const morris_design md = make_morris_design(3, 5, 4, 1);
    check_throws("Morris output length mismatch",
                 [&] { estimate_morris(md, std::vector<double>(md.n_rows() - 1, 0.0)); });
    check_throws("Morris factor count mismatch", [&] {
        estimate_morris(md, std::vector<double>(md.n_rows(), 0.0),
                        {{"f", 0.0, 1.0, factor_scale::linear}});
    });
    const saltelli_design sd = make_saltelli_design(3, 8, 1);
    check_throws("Sobol output length mismatch",
                 [&] { estimate_sobol(sd, std::vector<double>(sd.n_rows() + 1, 0.0), 0, 1); });
    check_throws("Sobol confidence = 1",
                 [&] { estimate_sobol(sd, std::vector<double>(sd.n_rows(), 0.0), 10, 1, 1.0); });
}

} // namespace

int main()
{
    const auto t0 = std::chrono::steady_clock::now();
    auto timed = [](const char* name, void (*f)()) {
        const auto s = std::chrono::steady_clock::now();
        f();
        std::cout << "  [" << name << ": "
                  << std::chrono::duration<double>(std::chrono::steady_clock::now() - s).count()
                  << " s]\n";
    };
    timed("Morris design properties", test_morris_design_properties);
    timed("linear model", test_linear_model);
    timed("Ishigami Sobol", test_ishigami_sobol);
    timed("Ishigami Morris", test_ishigami_morris);
    timed("refusals", test_refusals);
    const double seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    std::cout << "\n" << n_checks << " checks, " << n_failures << " failures, " << seconds
              << " s\n";
    std::cout << "RESULT: " << (n_failures == 0 ? "PASS" : "FAIL") << "\n";
    return n_failures == 0 ? 0 : 1;
}
