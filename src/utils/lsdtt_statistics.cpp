// lsdtt_statistics.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Implementation of basic 1D descriptive statistics for VALID flat samples.
//
// IMPORTANT:
//   This file assumes all input values are already valid.
//   It does NOT filter nodata, masks, or NaNs.
// -----------------------------------------------------------------------------
//
// Notes on population vs sample variance/stddev:
//
//   population variance/stddev
//     Treats the supplied values as the full dataset of interest.
//     Uses a divisor of n.
//
//   sample variance/stddev
//     Treats the supplied values as a sample drawn from a larger unseen
//     population. Uses a divisor of n - 1 (Bessel correction), which gives
//     the usual unbiased estimator of the population variance.
//
// For most lsdtt3 analyses, such as statistics from an entire raster,
// a moving window, or a basin extracted from flow routing, the population
// form is usually the more natural choice because the values supplied to
// the statistics functions are the actual values being analysed.
// -----------------------------------------------------------------------------
#include "lsdtt_statistics.hpp"
#include "lsdtt_statistics_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace lsdtt {
namespace {

constexpr double k_mad_normal_scale = 1.482602218505602;

using statistics_detail::nan_value;
using statistics_detail::make_sorted_copy;

struct basic_moments
{
    std::size_t n = 0;
    double min = nan_value();
    double max = nan_value();
    double sum = nan_value();
    double mean = nan_value();
    double m2 = nan_value();
};

basic_moments compute_basic_moments(
    const std::vector<double>& values
)
{
    basic_moments moments;

    if (values.empty())
    {
        return moments;
    }

    moments.n = values.size();

    double running_mean = 0.0;
    double running_sum = 0.0;
    double m2 = 0.0;

    double min_value = values.front();
    double max_value = values.front();

    std::size_t n_seen = 0;

    for (const double value : values)
    {
        ++n_seen;

        running_sum += value;

        if (value < min_value)
        {
            min_value = value;
        }

        if (value > max_value)
        {
            max_value = value;
        }

        const double delta = value - running_mean;
        running_mean += delta / static_cast<double>(n_seen);
        const double delta2 = value - running_mean;
        m2 += delta * delta2;
    }

    moments.min = min_value;
    moments.max = max_value;
    moments.sum = running_sum;
    moments.mean = running_mean;
    moments.m2 = m2;

    return moments;
}

double compute_percentile_of_sorted_values(
    const std::vector<double>& sorted_values,
    double percentile_0_to_100
)
{
    if (percentile_0_to_100 < 0.0 || percentile_0_to_100 > 100.0)
    {
        throw std::invalid_argument(
            "compute_percentile: percentile must lie in [0, 100]"
        );
    }

    if (sorted_values.empty())
    {
        return nan_value();
    }

    if (sorted_values.size() == 1)
    {
        return sorted_values.front();
    }

    const double position =
        (percentile_0_to_100 / 100.0) *
        static_cast<double>(sorted_values.size() - 1);

    const std::size_t i0 =
        static_cast<std::size_t>(std::floor(position));
    const std::size_t i1 =
        static_cast<std::size_t>(std::ceil(position));

    if (i0 == i1)
    {
        return sorted_values[i0];
    }

    const double fraction = position - static_cast<double>(i0);

    return sorted_values[i0] +
           fraction * (sorted_values[i1] - sorted_values[i0]);
}

} // unnamed namespace

double compute_mean(
    const std::vector<double>& valid_values
)
{
    const basic_moments moments = compute_basic_moments(valid_values);

    if (moments.n == 0)
    {
        return nan_value();
    }

    return moments.mean;
}

double compute_variance_population(
    const std::vector<double>& valid_values
)
{
    const basic_moments moments = compute_basic_moments(valid_values);

    if (moments.n == 0)
    {
        return nan_value();
    }

    return moments.m2 / static_cast<double>(moments.n);
}

double compute_variance_sample(
    const std::vector<double>& valid_values
)
{
    const basic_moments moments = compute_basic_moments(valid_values);

    if (moments.n < 2)
    {
        return nan_value();
    }

    return moments.m2 / static_cast<double>(moments.n - 1);
}

double compute_stddev_population(
    const std::vector<double>& valid_values
)
{
    const double variance = compute_variance_population(valid_values);

    if (std::isnan(variance))
    {
        return nan_value();
    }

    return std::sqrt(variance);
}

double compute_stddev_sample(
    const std::vector<double>& valid_values
)
{
    const double variance = compute_variance_sample(valid_values);

    if (std::isnan(variance))
    {
        return nan_value();
    }

    return std::sqrt(variance);
}

double compute_percentile(
    const std::vector<double>& valid_values,
    double percentile_0_to_100
)
{
    if (valid_values.empty())
    {
        return nan_value();
    }

    const std::vector<double> sorted = make_sorted_copy(valid_values);
    return compute_percentile_of_sorted_values(sorted, percentile_0_to_100);
}

std::vector<double> compute_percentiles(
    const std::vector<double>& valid_values,
    const std::vector<double>& percentiles_0_to_100
)
{
    std::vector<double> out;
    out.reserve(percentiles_0_to_100.size());

    if (valid_values.empty())
    {
        for (std::size_t i = 0; i < percentiles_0_to_100.size(); ++i)
        {
            out.push_back(nan_value());
        }
        return out;
    }

    const std::vector<double> sorted = make_sorted_copy(valid_values);

    for (const double p : percentiles_0_to_100)
    {
        out.push_back(compute_percentile_of_sorted_values(sorted, p));
    }

    return out;
}

double compute_median(
    const std::vector<double>& valid_values
)
{
    return compute_percentile(valid_values, 50.0);
}

double compute_mad(
    const std::vector<double>& valid_values
)
{
    if (valid_values.empty())
    {
        return nan_value();
    }

    const double median = compute_median(valid_values);

    std::vector<double> abs_dev;
    abs_dev.reserve(valid_values.size());

    for (const double value : valid_values)
    {
        abs_dev.push_back(std::abs(value - median));
    }

    return compute_percentile(abs_dev, 50.0);
}

lsdtt_descriptive_stats compute_descriptive_stats(
    const std::vector<double>& valid_values
)
{
    lsdtt_descriptive_stats stats;

    const basic_moments moments = compute_basic_moments(valid_values);
    stats.n_values = moments.n;

    if (moments.n == 0)
    {
        return stats;
    }

    stats.min = moments.min;
    stats.max = moments.max;
    stats.range = moments.max - moments.min;
    stats.sum = moments.sum;

    stats.mean = moments.mean;
    stats.variance_population = moments.m2 / static_cast<double>(moments.n);
    stats.stddev_population = std::sqrt(stats.variance_population);

    if (moments.n >= 2)
    {
        stats.variance_sample =
            moments.m2 / static_cast<double>(moments.n - 1);
        stats.stddev_sample = std::sqrt(stats.variance_sample);
    }

    const std::vector<double> sorted = make_sorted_copy(valid_values);

    stats.q25 = compute_percentile_of_sorted_values(sorted, 25.0);
    stats.median = compute_percentile_of_sorted_values(sorted, 50.0);
    stats.q75 = compute_percentile_of_sorted_values(sorted, 75.0);
    stats.iqr = stats.q75 - stats.q25;

    double abs_dev_sum = 0.0;
    std::vector<double> abs_dev_from_median;
    abs_dev_from_median.reserve(valid_values.size());

    for (const double value : valid_values)
    {
        abs_dev_sum += std::abs(value - stats.mean);
        abs_dev_from_median.push_back(std::abs(value - stats.median));
    }

    stats.mean_absolute_deviation =
        abs_dev_sum / static_cast<double>(moments.n);

    std::sort(abs_dev_from_median.begin(), abs_dev_from_median.end());

    stats.median_absolute_deviation =
        compute_percentile_of_sorted_values(abs_dev_from_median, 50.0);

    stats.mad_normal_scaled =
        k_mad_normal_scale * stats.median_absolute_deviation;

    return stats;
}

// -----------------------------------------------------------------------------
// In-place order statistics (see the header for the contract)
// -----------------------------------------------------------------------------

namespace {

template <class T>
double median_in_place_impl(std::vector<T>& values, double empty_value)
{
    if (values.empty()) return empty_value;
    const std::size_t mid = values.size() / 2;
    std::nth_element(values.begin(), values.begin() + mid, values.end());
    const double upper = static_cast<double>(values[mid]);
    if (values.size() % 2 != 0) return upper;
    const double lower =
        static_cast<double>(*std::max_element(values.begin(), values.begin() + mid));
    return 0.5 * (lower + upper);
}

template <class T>
double quantile_interpolated_in_place_impl(std::vector<T>& values, double q_0_to_1)
{
    if (values.empty()) return nan_value();
    std::sort(values.begin(), values.end());
    const double position = q_0_to_1 * static_cast<double>(values.size() - 1);
    const std::size_t lo = static_cast<std::size_t>(std::floor(position));
    const std::size_t hi = static_cast<std::size_t>(std::ceil(position));
    if (lo == hi) return static_cast<double>(values[lo]);
    const double w = position - static_cast<double>(lo);
    return (1.0 - w) * static_cast<double>(values[lo]) +
           w * static_cast<double>(values[hi]);
}

} // unnamed namespace

double compute_median_in_place(std::vector<double>& values, double empty_value)
{
    return median_in_place_impl(values, empty_value);
}

double compute_median_in_place(std::vector<float>& values, double empty_value)
{
    return median_in_place_impl(values, empty_value);
}

double compute_median_of_copy(std::vector<double> values, double empty_value)
{
    return median_in_place_impl(values, empty_value);
}

double compute_quantile_interpolated_in_place(std::vector<double>& values, double q_0_to_1)
{
    return quantile_interpolated_in_place_impl(values, q_0_to_1);
}

double compute_quantile_interpolated_in_place(std::vector<float>& values, double q_0_to_1)
{
    return quantile_interpolated_in_place_impl(values, q_0_to_1);
}

double compute_quantile_floor_in_place(std::vector<float>& values, double q_0_to_1)
{
    if (values.empty()) return nan_value();
    std::size_t idx = static_cast<std::size_t>(
        q_0_to_1 * static_cast<double>(values.size() - 1));
    idx = std::min(idx, values.size() - 1);
    std::nth_element(values.begin(), values.begin() + static_cast<std::ptrdiff_t>(idx),
                     values.end());
    return static_cast<double>(values[idx]);
}

double compute_weighted_quantile(const std::vector<double>& values,
                                 const std::vector<double>& weights, double q_0_to_1)
{
    if (values.size() != weights.size())
        throw std::invalid_argument("compute_weighted_quantile: values and weights differ in size");
    if (!(q_0_to_1 >= 0.0 && q_0_to_1 <= 1.0))
        throw std::invalid_argument("compute_weighted_quantile: q must be in [0, 1]");
    if (values.empty()) return nan_value();

    std::vector<std::size_t> order(values.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) { return values[a] < values[b]; });

    // Total accumulated in the sorted order, so the last cumulative sum equals
    // it exactly and q = 1 always finds an element.
    double total = 0.0;
    for (std::size_t i : order)
    {
        const double w = weights[i];
        if (!(w >= 0.0) || !std::isfinite(w))
            throw std::invalid_argument("compute_weighted_quantile: weights must be finite and >= 0");
        total += w;
    }
    if (!(total > 0.0))
        throw std::invalid_argument("compute_weighted_quantile: total weight is zero");

    const double target = q_0_to_1 * total;
    double cum = 0.0;
    for (std::size_t i : order)
    {
        cum += weights[i];
        if (cum >= target) return values[i];
    }
    return values[order.back()];
}

lsdtt_moment_stats compute_moment_stats(const std::vector<double>& valid_values)
{
    lsdtt_moment_stats out;
    const std::size_t n = valid_values.size();
    out.n_values = n;
    if (n == 0) return out;

    // Pass 1: sum, min and max, in input order.
    double sum = 0.0;
    double vmin = valid_values.front();
    double vmax = valid_values.front();
    for (const double v : valid_values)
    {
        sum += v;
        if (v < vmin) vmin = v;
        if (v > vmax) vmax = v;
    }
    const double dn = static_cast<double>(n);
    // Identical values: the mean is that value exactly, so the deviations are
    // exactly zero (sum / n can differ from it in the last bit).
    const double mean = (vmin == vmax) ? vmin : sum / dn;

    // Pass 2: central moments, in input order.
    double s2 = 0.0, s3 = 0.0, s4 = 0.0;
    for (const double v : valid_values)
    {
        const double d  = v - mean;
        const double d2 = d * d;
        s2 += d2;
        s3 += d2 * d;
        s4 += d2 * d2;
    }
    out.mean = mean;
    out.m2   = s2 / dn;
    out.m3   = s3 / dn;
    out.m4   = s4 / dn;
    out.stddev_population = std::sqrt(out.m2);
    if (out.m2 > 0.0)
    {
        out.skewness        = out.m3 / (out.m2 * std::sqrt(out.m2));
        out.excess_kurtosis = out.m4 / (out.m2 * out.m2) - 3.0;
    }
    return out;
}

lsdtt_york_fit fit_york_line(
    const std::vector<double>& x,
    const std::vector<double>& y,
    const std::vector<double>& sigma_x,
    const std::vector<double>& sigma_y)
{
    const std::size_t n = x.size();
    if (y.size() != n || sigma_x.size() != n || sigma_y.size() != n)
        throw std::invalid_argument("fit_york_line: x, y, sigma_x and sigma_y differ in length");
    for (std::size_t i = 0; i < n; ++i)
    {
        if (!std::isfinite(x[i]) || !std::isfinite(y[i]) || !std::isfinite(sigma_x[i]) ||
            !std::isfinite(sigma_y[i]))
            throw std::invalid_argument("fit_york_line: values and sigmas must be finite");
        if (!(sigma_y[i] > 0.0) || sigma_x[i] < 0.0)
            throw std::invalid_argument("fit_york_line: sigma_y must be > 0 and sigma_x >= 0");
    }

    lsdtt_york_fit f;
    f.n_points = static_cast<int>(n);
    if (n < 3) return f;
    const auto [x_lo, x_hi] = std::minmax_element(x.begin(), x.end());
    if (!(*x_hi > *x_lo)) return f;

    std::vector<double> vx(n), vy(n), W(n), beta(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        vx[i] = sigma_x[i] * sigma_x[i];
        vy[i] = sigma_y[i] * sigma_y[i];
    }

    // Weighted means and the York beta_i for a slope b.
    double x_mean = 0.0, y_mean = 0.0;
    auto weights_for = [&](double b) {
        double sw = 0.0, swx = 0.0, swy = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            W[i] = 1.0 / (vy[i] + b * b * vx[i]);
            sw += W[i];
            swx += W[i] * x[i];
            swy += W[i] * y[i];
        }
        x_mean = swx / sw;
        y_mean = swy / sw;
        for (std::size_t i = 0; i < n; ++i)
        {
            const double U = x[i] - x_mean, V = y[i] - y_mean;
            beta[i] = W[i] * (U * vy[i] + b * V * vx[i]);
        }
        return sw;
    };

    // Start from the ordinary least-squares slope.
    double b = 0.0;
    {
        double mx = 0.0, my = 0.0;
        for (std::size_t i = 0; i < n; ++i) { mx += x[i]; my += y[i]; }
        mx /= static_cast<double>(n);
        my /= static_cast<double>(n);
        double sxx = 0.0, sxy = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            sxx += (x[i] - mx) * (x[i] - mx);
            sxy += (x[i] - mx) * (y[i] - my);
        }
        b = sxy / sxx;
    }

    constexpr int k_max_iter = 1000;
    constexpr double k_rel_tol = 1e-15;
    for (int it = 1; it <= k_max_iter; ++it)
    {
        weights_for(b);
        double num = 0.0, den = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            const double U = x[i] - x_mean, V = y[i] - y_mean;
            num += W[i] * beta[i] * V;
            den += W[i] * beta[i] * U;
        }
        if (!(den != 0.0) || !std::isfinite(num / den)) return f;
        const double b_new = num / den;
        f.n_iter = it;
        const bool done = std::fabs(b_new - b) <= k_rel_tol * std::max(1.0, std::fabs(b_new));
        b = b_new;
        if (done) { f.converged = true; break; }
    }
    if (!f.converged) return f;

    const double sw = weights_for(b);
    const double a = y_mean - b * x_mean;
    double sum_wx = 0.0;
    for (std::size_t i = 0; i < n; ++i) sum_wx += W[i] * (x_mean + beta[i]);
    const double x_bar = sum_wx / sw;
    double sum_wuu = 0.0, S = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        const double u = x_mean + beta[i] - x_bar;
        sum_wuu += W[i] * u * u;
        const double r = y[i] - b * x[i] - a;
        S += W[i] * r * r;
    }
    f.slope = b;
    f.intercept = a;
    f.x_bar = x_bar;
    const double var_b = 1.0 / sum_wuu;
    f.se_slope = std::sqrt(var_b);
    f.se_intercept = std::sqrt(1.0 / sw + x_bar * x_bar * var_b);
    f.corr_slope_intercept = -x_bar * var_b / (f.se_slope * f.se_intercept);
    f.mswd = S / static_cast<double>(n - 2);
    const double scale = std::sqrt(f.mswd);
    f.se_slope_scaled = f.se_slope * scale;
    f.se_intercept_scaled = f.se_intercept * scale;
    return f;
}

} // namespace lsdtt
