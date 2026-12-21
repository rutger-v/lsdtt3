// lsdtt_sensitivity.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Global sensitivity designs and estimators. See lsdtt_sensitivity.hpp for the
// definitions, row layouts and references (Morris 1991; Campolongo et al.
// 2007; Saltelli et al. 2010; Jansen 1999).
// -----------------------------------------------------------------------------

#include "lsdtt_sensitivity.hpp"

#include "lsdtt_random.hpp"
#include "lsdtt_statistics.hpp"

#include <cmath>
#include <numeric>
#include <stdexcept>

namespace lsdtt {
namespace sensitivity {

namespace {

double nan_value()
{
    return std::numeric_limits<double>::quiet_NaN();
}

void check_factor(const factor& f)
{
    if (!std::isfinite(f.low) || !std::isfinite(f.high))
    {
        throw std::invalid_argument("sensitivity: factor '" + f.name +
                                    "' has a non-finite bound");
    }
    if (!(f.low < f.high))
    {
        throw std::invalid_argument("sensitivity: factor '" + f.name +
                                    "' needs low < high");
    }
    if (f.scale == factor_scale::log10 && f.low <= 0.0)
    {
        throw std::invalid_argument("sensitivity: log10 factor '" + f.name +
                                    "' needs low > 0");
    }
}

void check_output_length(std::size_t n_outputs, std::size_t n_rows)
{
    if (n_outputs != n_rows)
    {
        throw std::invalid_argument(
            "sensitivity: " + std::to_string(n_outputs) +
            " outputs supplied for a design of " + std::to_string(n_rows) + " rows");
    }
}

// Elementary-effect summaries of one factor (NaN entries are skipped).
void summarise_effects(const std::vector<double>& effects, double scale,
                       double& mu, double& mu_star, double& sigma)
{
    std::vector<double> ee;
    std::vector<double> abs_ee;
    ee.reserve(effects.size());
    abs_ee.reserve(effects.size());
    for (const double e : effects)
    {
        if (std::isnan(e))
        {
            continue;
        }
        ee.push_back(e / scale);
        abs_ee.push_back(std::fabs(e / scale));
    }
    mu = compute_mean(ee);
    mu_star = compute_mean(abs_ee);
    sigma = compute_stddev_sample(ee);
}

// Point estimates of S1 and ST for all factors on a list of base rows.
// fa, fb: outputs of A and B; fab[i]: outputs of AB_i (all indexed by base
// row). rows: base rows to use (may repeat, for the bootstrap).
void sobol_point_estimates(const std::vector<double>& fa,
                           const std::vector<double>& fb,
                           const std::vector<std::vector<double>>& fab,
                           const std::vector<std::size_t>& rows,
                           std::vector<double>& s1,
                           std::vector<double>& st,
                           double& mean,
                           double& variance)
{
    const std::size_t k = fab.size();
    const std::size_t n = rows.size();
    s1.assign(k, nan_value());
    st.assign(k, nan_value());

    std::vector<double> pooled;
    pooled.reserve(2 * n);
    for (const std::size_t j : rows)
    {
        pooled.push_back(fa[j]);
    }
    for (const std::size_t j : rows)
    {
        pooled.push_back(fb[j]);
    }
    mean = compute_mean(pooled);
    variance = compute_variance_population(pooled);
    if (n < 2 || !(variance > 0.0))
    {
        return;
    }

    std::vector<double> first(n);
    std::vector<double> total(n);
    for (std::size_t i = 0; i < k; ++i)
    {
        for (std::size_t m = 0; m < n; ++m)
        {
            const std::size_t j = rows[m];
            // Saltelli et al. (2010) Table 2 (b)
            first[m] = fb[j] * (fab[i][j] - fa[j]);
            // Jansen (1999); Saltelli et al. (2010) Table 2 (f)
            const double d = fa[j] - fab[i][j];
            total[m] = 0.5 * d * d;
        }
        s1[i] = compute_mean(first) / variance;
        st[i] = compute_mean(total) / variance;
    }
}

void fill_bootstrap(const std::vector<double>& samples, double confidence,
                    sobol_index& index)
{
    std::vector<double> finite;
    finite.reserve(samples.size());
    for (const double v : samples)
    {
        if (std::isfinite(v))
        {
            finite.push_back(v);
        }
    }
    index.bootstrap_se = compute_stddev_sample(finite);
    const std::vector<double> q = compute_percentiles(
        finite, {50.0 * (1.0 - confidence), 50.0 * (1.0 + confidence)});
    index.ci_low = q[0];
    index.ci_high = q[1];
}

} // namespace

// -----------------------------------------------------------------------------
// Factors
// -----------------------------------------------------------------------------
void validate_factors(const std::vector<factor>& factors)
{
    if (factors.empty())
    {
        throw std::invalid_argument("sensitivity: no factors");
    }
    for (const factor& f : factors)
    {
        check_factor(f);
    }
}

double factor_value_from_unit(const factor& f, double u)
{
    check_factor(f);
    if (!(u >= 0.0 && u <= 1.0))
    {
        throw std::invalid_argument("sensitivity: unit coordinate for factor '" +
                                    f.name + "' is outside [0, 1]");
    }
    if (f.scale == factor_scale::log10)
    {
        const double l0 = std::log10(f.low);
        const double l1 = std::log10(f.high);
        return std::pow(10.0, l0 + u * (l1 - l0));
    }
    return f.low + u * (f.high - f.low);
}

std::vector<double> factor_values_from_unit(const std::vector<factor>& factors,
                                            const std::vector<double>& unit_row)
{
    validate_factors(factors);
    if (unit_row.size() != factors.size())
    {
        throw std::invalid_argument(
            "sensitivity: design row has " + std::to_string(unit_row.size()) +
            " coordinates for " + std::to_string(factors.size()) + " factors");
    }
    std::vector<double> x(factors.size());
    for (std::size_t j = 0; j < factors.size(); ++j)
    {
        x[j] = factor_value_from_unit(factors[j], unit_row[j]);
    }
    return x;
}

double factor_unit_width(const factor& f)
{
    check_factor(f);
    if (f.scale == factor_scale::log10)
    {
        return std::log10(f.high) - std::log10(f.low);
    }
    return f.high - f.low;
}

// -----------------------------------------------------------------------------
// Morris
// -----------------------------------------------------------------------------
std::vector<double> morris_design::unit_row(std::size_t row) const
{
    return std::vector<double>(unit_points.begin() + static_cast<std::ptrdiff_t>(row * n_factors),
                               unit_points.begin() + static_cast<std::ptrdiff_t>((row + 1) * n_factors));
}

morris_design make_morris_design(std::size_t n_factors,
                                 std::size_t n_trajectories,
                                 std::size_t n_levels,
                                 std::uint64_t seed)
{
    if (n_factors == 0)
    {
        throw std::invalid_argument("sensitivity: Morris design needs k > 0 factors");
    }
    if (n_trajectories == 0)
    {
        throw std::invalid_argument("sensitivity: Morris design needs r > 0 trajectories");
    }
    if (n_levels < 2 || n_levels % 2 != 0)
    {
        throw std::invalid_argument("sensitivity: Morris design needs an even number of levels p >= 2");
    }

    const std::size_t k = n_factors;
    const std::size_t half = n_levels / 2; // Delta in grid steps
    const double grid_step = 1.0 / static_cast<double>(n_levels - 1);

    morris_design d;
    d.n_factors = k;
    d.n_trajectories = n_trajectories;
    d.n_levels = n_levels;
    d.delta = static_cast<double>(n_levels) / (2.0 * static_cast<double>(n_levels - 1));
    d.unit_points.assign(d.n_rows() * k, 0.0);
    d.changed_factor.assign(d.n_rows(), morris_design::k_no_factor);
    d.step_sign.assign(d.n_rows(), 0);

    random::splitmix64_stream rng(seed);
    std::vector<std::size_t> level(k);
    std::vector<int> sign(k);
    std::vector<std::size_t> order(k);

    for (std::size_t t = 0; t < n_trajectories; ++t)
    {
        // Base level in {0, ..., p/2 - 1}, sign, then the order of change.
        for (std::size_t j = 0; j < k; ++j)
        {
            const std::size_t base = static_cast<std::size_t>(rng.bounded(half));
            sign[j] = (rng.bounded(2) == 0) ? 1 : -1;
            level[j] = (sign[j] > 0) ? base : base + half;
        }
        std::iota(order.begin(), order.end(), std::size_t{0});
        random::shuffle(order, rng);

        const std::size_t row0 = t * (k + 1);
        for (std::size_t j = 0; j < k; ++j)
        {
            d.unit_points[row0 * k + j] = static_cast<double>(level[j]) * grid_step;
        }
        for (std::size_t m = 1; m <= k; ++m)
        {
            const std::size_t i = order[m - 1];
            level[i] = (sign[i] > 0) ? level[i] + half : level[i] - half;
            const std::size_t row = row0 + m;
            for (std::size_t j = 0; j < k; ++j)
            {
                d.unit_points[row * k + j] = static_cast<double>(level[j]) * grid_step;
            }
            d.changed_factor[row] = i;
            d.step_sign[row] = sign[i];
        }
    }
    return d;
}

std::vector<double> compute_morris_elementary_effects(const morris_design& design,
                                                      const std::vector<double>& outputs)
{
    check_output_length(outputs.size(), design.n_rows());
    const std::size_t k = design.n_factors;
    std::vector<double> ee(design.n_trajectories * k, nan_value());
    for (std::size_t t = 0; t < design.n_trajectories; ++t)
    {
        const std::size_t row0 = t * (k + 1);
        for (std::size_t m = 1; m <= k; ++m)
        {
            const std::size_t row = row0 + m;
            const std::size_t i = design.changed_factor[row];
            const double y1 = outputs[row];
            const double y0 = outputs[row - 1];
            if (!std::isfinite(y0) || !std::isfinite(y1))
            {
                continue;
            }
            const double du = design.unit(row, i) - design.unit(row - 1, i);
            ee[t * k + i] = (y1 - y0) / du;
        }
    }
    return ee;
}

std::vector<morris_factor_result> estimate_morris(const morris_design& design,
                                                  const std::vector<double>& outputs)
{
    const std::vector<double> ee = compute_morris_elementary_effects(design, outputs);
    const std::size_t k = design.n_factors;
    std::vector<morris_factor_result> out(k);
    std::vector<double> column(design.n_trajectories);
    for (std::size_t i = 0; i < k; ++i)
    {
        std::size_t n_skipped = 0;
        for (std::size_t t = 0; t < design.n_trajectories; ++t)
        {
            column[t] = ee[t * k + i];
            if (std::isnan(column[t]))
            {
                ++n_skipped;
            }
        }
        summarise_effects(column, 1.0, out[i].mu, out[i].mu_star, out[i].sigma);
        out[i].n_skipped = n_skipped;
        out[i].n_effects = design.n_trajectories - n_skipped;
    }
    return out;
}

std::vector<morris_factor_result> estimate_morris(const morris_design& design,
                                                  const std::vector<double>& outputs,
                                                  const std::vector<factor>& factors)
{
    validate_factors(factors);
    if (factors.size() != design.n_factors)
    {
        throw std::invalid_argument("sensitivity: factor list does not match the Morris design");
    }
    std::vector<morris_factor_result> out = estimate_morris(design, outputs);
    for (std::size_t i = 0; i < factors.size(); ++i)
    {
        const double w = factor_unit_width(factors[i]);
        out[i].mu_scaled = out[i].mu / w;
        out[i].mu_star_scaled = out[i].mu_star / w;
        out[i].sigma_scaled = out[i].sigma / w;
    }
    return out;
}

// -----------------------------------------------------------------------------
// Saltelli / Sobol
// -----------------------------------------------------------------------------
std::vector<double> saltelli_design::unit_row(std::size_t row) const
{
    return std::vector<double>(unit_points.begin() + static_cast<std::ptrdiff_t>(row * n_factors),
                               unit_points.begin() + static_cast<std::ptrdiff_t>((row + 1) * n_factors));
}

saltelli_design make_saltelli_design(std::size_t n_factors,
                                     std::size_t n_base,
                                     std::uint64_t seed)
{
    if (n_factors == 0)
    {
        throw std::invalid_argument("sensitivity: Saltelli design needs k > 0 factors");
    }
    if (n_base < 2)
    {
        throw std::invalid_argument("sensitivity: Saltelli design needs N >= 2 base rows");
    }
    const std::size_t k = n_factors;
    const std::size_t n = n_base;

    saltelli_design d;
    d.n_base = n;
    d.n_factors = k;
    d.unit_points.assign(d.n_rows() * k, 0.0);

    // A then B, row by row, from one stream.
    random::splitmix64_stream rng(seed);
    for (std::size_t j = 0; j < 2 * n; ++j)
    {
        for (std::size_t c = 0; c < k; ++c)
        {
            d.unit_points[j * k + c] = rng.uniform01();
        }
    }
    for (std::size_t i = 0; i < k; ++i)
    {
        for (std::size_t j = 0; j < n; ++j)
        {
            const std::size_t row = d.row_ab(i, j);
            for (std::size_t c = 0; c < k; ++c)
            {
                d.unit_points[row * k + c] = d.unit_points[d.row_a(j) * k + c];
            }
            d.unit_points[row * k + i] = d.unit_points[d.row_b(j) * k + i];
        }
    }
    return d;
}

sobol_result estimate_sobol(const saltelli_design& design,
                            const std::vector<double>& outputs,
                            std::size_t n_boot,
                            std::uint64_t bootstrap_seed,
                            double confidence)
{
    if (design.n_factors == 0 || design.n_base < 2)
    {
        throw std::invalid_argument("sensitivity: Saltelli design needs k > 0 and N >= 2");
    }
    check_output_length(outputs.size(), design.n_rows());
    if (!(confidence > 0.0 && confidence < 1.0))
    {
        throw std::invalid_argument("sensitivity: confidence must lie in (0, 1)");
    }

    const std::size_t k = design.n_factors;
    const std::size_t n = design.n_base;

    std::vector<double> fa(n);
    std::vector<double> fb(n);
    std::vector<std::vector<double>> fab(k, std::vector<double>(n));
    std::vector<std::size_t> kept;
    kept.reserve(n);
    for (std::size_t j = 0; j < n; ++j)
    {
        fa[j] = outputs[design.row_a(j)];
        fb[j] = outputs[design.row_b(j)];
        bool finite = std::isfinite(fa[j]) && std::isfinite(fb[j]);
        for (std::size_t i = 0; i < k; ++i)
        {
            fab[i][j] = outputs[design.row_ab(i, j)];
            finite = finite && std::isfinite(fab[i][j]);
        }
        if (finite)
        {
            kept.push_back(j);
        }
    }

    sobol_result result;
    result.factors.resize(k);
    result.n_base_used = kept.size();
    result.n_base_dropped = n - kept.size();
    result.n_boot = n_boot;
    result.confidence = confidence;

    std::vector<double> s1;
    std::vector<double> st;
    sobol_point_estimates(fa, fb, fab, kept, s1, st, result.mean, result.variance);
    for (std::size_t i = 0; i < k; ++i)
    {
        result.factors[i].first_order.estimate = s1[i];
        result.factors[i].total.estimate = st[i];
    }
    if (n_boot == 0 || kept.size() < 2)
    {
        return result;
    }

    std::vector<std::vector<double>> boot_s1(k, std::vector<double>(n_boot));
    std::vector<std::vector<double>> boot_st(k, std::vector<double>(n_boot));
    std::vector<std::size_t> rows(kept.size());
    random::splitmix64_stream rng(bootstrap_seed);
    double boot_mean = 0.0;
    double boot_var = 0.0;
    for (std::size_t b = 0; b < n_boot; ++b)
    {
        for (std::size_t m = 0; m < rows.size(); ++m)
        {
            rows[m] = kept[static_cast<std::size_t>(rng.bounded(kept.size()))];
        }
        sobol_point_estimates(fa, fb, fab, rows, s1, st, boot_mean, boot_var);
        for (std::size_t i = 0; i < k; ++i)
        {
            boot_s1[i][b] = s1[i];
            boot_st[i][b] = st[i];
        }
    }
    for (std::size_t i = 0; i < k; ++i)
    {
        fill_bootstrap(boot_s1[i], confidence, result.factors[i].first_order);
        fill_bootstrap(boot_st[i], confidence, result.factors[i].total);
    }
    return result;
}

} // namespace sensitivity
} // namespace lsdtt
