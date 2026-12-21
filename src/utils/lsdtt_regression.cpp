// lsdtt_regression.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd and Rutger Vervoordeldonk
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Linear, orthogonal, and 2nd-order polynomial regression for VALID paired 
// numeric samples.
// -----------------------------------------------------------------------------

#include "lsdtt_regression.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

namespace lsdtt
{

double predict_y(
    const lsdtt_linear_regression_result& fit,
    double x
)
{
    if (!fit.has_finite_slope)
    {
        throw std::runtime_error(
            "predict_y: regression does not have a finite slope"
        );
    }

    return fit.slope * x + fit.intercept;
}

double signed_distance_to_line(
    const lsdtt_orthogonal_linear_regression_result& fit,
    double x,
    double y
)
{
    if (!fit.has_defined_direction)
    {
        throw std::runtime_error(
            "signed_distance_to_line: regression line direction is undefined"
        );
    }

    // Since a,b are the components of a unit normal vector,
    // a*x + b*y + c is the signed perpendicular distance.
    return fit.a * x + fit.b * y + fit.c;
}

double predict_y(
    const lsdtt_polynomial2_regression_result& fit,
    double x
)
{
    if (std::isnan(fit.A) || std::isnan(fit.B) || std::isnan(fit.C))
    {
        throw std::runtime_error(
            "predict_y: 2nd-order polynomial regression does not have valid coefficients"
        );
    }

    return fit.A * x * x + fit.B * x + fit.C;
}

lsdtt_linear_regression_result compute_linear_regression(
    const std::vector<double>& x,
    const std::vector<double>& y
)
{
    return compute_linear_regression(
        x.begin(), x.end(),
        y.begin(), y.end()
    );
}

lsdtt_orthogonal_linear_regression_result compute_orthogonal_linear_regression(
    const std::vector<double>& x,
    const std::vector<double>& y
)
{
    return compute_orthogonal_linear_regression(
        x.begin(), x.end(),
        y.begin(), y.end()
    );
}

lsdtt_polynomial2_regression_result compute_polynomial2_regression(
    const std::vector<double>& x,
    const std::vector<double>& y
)
{
    return compute_polynomial2_regression(
        x.begin(), x.end(),
        y.begin(), y.end()
    );
}

// -----------------------------------------------------------------------------
// compute_linear_regression_through_origin
// -----------------------------------------------------------------------------
lsdtt_origin_regression_result compute_linear_regression_through_origin(
    const std::vector<double>& x,
    const std::vector<double>& y
)
{
    if (x.size() != y.size())
    {
        throw std::invalid_argument(
            "compute_linear_regression_through_origin: x and y must have the same length"
        );
    }

    lsdtt_origin_regression_result out;
    const std::size_t n = x.size();
    out.n_points = n;
    if (n == 0)
    {
        return out;
    }

    double sxx = 0.0, sxy = 0.0, sy = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        sxx += x[i] * x[i];
        sxy += x[i] * y[i];
        sy  += y[i];
    }
    out.y_mean = sy / static_cast<double>(n);

    double sst = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        const double d = y[i] - out.y_mean;
        sst += d * d;
    }
    out.sst = sst;

    if (!(sxx > 0.0))
    {
        return out;
    }

    out.has_finite_slope = true;
    out.slope = sxy / sxx;

    double sse = 0.0, max_abs = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        const double r = y[i] - out.slope * x[i];
        sse += r * r;
        max_abs = std::max(max_abs, std::fabs(r));
    }
    out.sse = sse;
    out.rmse = std::sqrt(sse / static_cast<double>(n));
    out.max_abs_residual = max_abs;
    if (sst > 0.0)
    {
        out.r_squared = 1.0 - sse / sst;
    }

    return out;
}

// -----------------------------------------------------------------------------
// compute_poisson_log_linear_regression
// -----------------------------------------------------------------------------
namespace
{
double poisson_deviance(const std::vector<double>& y, const std::vector<double>& mu)
{
    double d = 0.0;
    for (std::size_t i = 0; i < y.size(); ++i)
    {
        if (y[i] > 0.0) d += y[i] * std::log(y[i] / mu[i]);
        d -= (y[i] - mu[i]);
    }
    return 2.0 * d;
}
} // namespace

lsdtt_poisson_regression_result compute_poisson_log_linear_regression(
    const std::vector<double>& x,
    const std::vector<double>& y,
    const std::vector<double>& offset)
{
    lsdtt_poisson_regression_result r;
    const std::size_t n = x.size();
    if (y.size() != n || (!offset.empty() && offset.size() != n))
        throw std::invalid_argument(
            "compute_poisson_log_linear_regression: x, y and offset lengths differ");
    for (std::size_t i = 0; i < n; ++i)
    {
        if (!std::isfinite(x[i]) || !std::isfinite(y[i]) || y[i] < 0.0)
            throw std::invalid_argument(
                "compute_poisson_log_linear_regression: x must be finite and y finite and >= 0");
        if (!offset.empty() && !std::isfinite(offset[i]))
            throw std::invalid_argument(
                "compute_poisson_log_linear_regression: offsets must be finite");
    }
    r.n_points = n;
    if (n == 0) return r;

    bool two_x = false;
    double sum_y = 0.0, sum_e = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        if (x[i] != x[0]) two_x = true;
        sum_y += y[i];
        sum_e += std::exp(offset.empty() ? 0.0 : offset[i]);
    }
    if (!two_x || !(sum_y > 0.0) || !(sum_e > 0.0)) return r;

    auto off = [&](std::size_t i) { return offset.empty() ? 0.0 : offset[i]; };
    auto means = [&](double b0, double b1, std::vector<double>& mu) {
        for (std::size_t i = 0; i < n; ++i) mu[i] = std::exp(off(i) + b0 + b1 * x[i]);
    };

    double b0 = std::log(sum_y / sum_e), b1 = 0.0;
    std::vector<double> mu(n), mu_try(n);
    means(b0, b1, mu);
    double dev = poisson_deviance(y, mu);
    bool converged = false;
    int it = 0;
    for (; it < 200; ++it)
    {
        // Newton step = weighted least squares on the working response.
        double S0 = 0.0, S1 = 0.0, S2 = 0.0, G0 = 0.0, G1 = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            S0 += mu[i];
            S1 += mu[i] * x[i];
            S2 += mu[i] * x[i] * x[i];
            G0 += (y[i] - mu[i]);
            G1 += (y[i] - mu[i]) * x[i];
        }
        const double D = S0 * S2 - S1 * S1;
        if (!(D > 0.0) || !std::isfinite(D)) return r;
        const double d0 = (S2 * G0 - S1 * G1) / D;
        const double d1 = (S0 * G1 - S1 * G0) / D;

        // Converged when the full Newton step is negligible (tested on the
        // full step, not on a halved one, which can be small far from the
        // optimum).
        if (std::fabs(d0) + std::fabs(d1) < 1e-11 * (1.0 + std::fabs(b0) + std::fabs(b1)))
        {
            b0 += d0;
            b1 += d1;
            means(b0, b1, mu);
            dev = poisson_deviance(y, mu);
            converged = true;
            ++it;
            break;
        }

        // Step halving: accept the first step that does not raise the deviance
        // beyond rounding.
        const double dev_tol = 1e-12 * (1.0 + std::fabs(dev) + sum_y);
        double step = 1.0, dev_try = dev, n0 = b0, n1 = b1;
        bool accepted = false;
        for (int h = 0; h < 40; ++h)
        {
            n0 = b0 + step * d0;
            n1 = b1 + step * d1;
            means(n0, n1, mu_try);
            dev_try = poisson_deviance(y, mu_try);
            if (std::isfinite(dev_try) && dev_try <= dev + dev_tol)
            {
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if (!accepted) break;
        b0 = n0;
        b1 = n1;
        mu.swap(mu_try);
        dev = dev_try;
        if (std::fabs(b1) > 30.0) return r;
    }
    if (!converged) return r;

    double S0 = 0.0, S1 = 0.0, S2 = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        S0 += mu[i];
        S1 += mu[i] * x[i];
        S2 += mu[i] * x[i] * x[i];
    }
    const double D = S0 * S2 - S1 * S1;
    if (!(D > 0.0)) return r;
    r.valid        = true;
    r.n_iterations = it;
    r.intercept    = b0;
    r.slope        = b1;
    r.intercept_se = std::sqrt(S2 / D);
    r.slope_se     = std::sqrt(S0 / D);
    r.deviance     = dev;
    return r;
}

double compute_durbin_watson(const std::vector<double>& residuals)
{
    if (residuals.size() < 2) return std::numeric_limits<double>::quiet_NaN();
    double num = 0.0, den = residuals[0] * residuals[0];
    for (std::size_t i = 1; i < residuals.size(); ++i)
    {
        const double d = residuals[i] - residuals[i - 1];
        num += d * d;
        den += residuals[i] * residuals[i];
    }
    if (!(den > 0.0)) return std::numeric_limits<double>::quiet_NaN();
    return num / den;
}

} // namespace lsdtt
