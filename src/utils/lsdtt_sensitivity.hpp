// lsdtt_sensitivity.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Global sensitivity analysis: sampling designs and estimators.
//
// The model is NEVER called here. A design is a list of points in the unit
// hypercube [0, 1]^k (one row per model run); the caller maps each row to
// factor values (factor_values_from_unit), runs the model, and passes back one
// output per row, in row order. The estimators then work on that vector. This
// keeps the module usable for models that cost seconds to minutes per run.
//
// Factors
// -------
// A factor has a name, a range [low, high] and a scale. A unit coordinate u in
// [0, 1] maps to
//   linear: x = low + u (high - low)
//   log10 : x = 10^(log10 low + u (log10 high - log10 low))     (low > 0)
//
// Morris elementary effects
// -------------------------
// Morris, M. D. (1991) Factorial sampling plans for preliminary computational
// experiments. Technometrics 33, 161-174, doi:10.1080/00401706.1991.10484804.
//
// p levels (even) on the grid {0, 1/(p-1), ..., 1}; step Delta = p / (2 (p-1)).
// Each of r trajectories has k + 1 points. The base point has every factor on
// a grid level in {0, ..., 1 - Delta}; each factor is given a random sign; the
// trajectory starts at the base level (sign +) or the base level + Delta
// (sign -), and changes the factors one at a time, in a random order, each
// exactly once, by +Delta or -Delta. This is the distribution of Morris's
// B* = (J x* + (Delta/2)[(2B - J) D* + J]) P*. At every row each factor is
// uniform over the p levels.
//
// Row layout: trajectory t occupies rows t (k+1) ... t (k+1) + k; row 0 of the
// trajectory is its start, and row m (m = 1..k) differs from row m - 1 in one
// factor only (morris_design::changed_factor, morris_design::step_sign).
//
// ELEMENTARY EFFECTS ARE IN UNIT-CUBE COORDINATES:
//   EE = (y(row m) - y(row m-1)) / (u_i(row m) - u_i(row m-1)),
// where i is the factor changed and the denominator is step_sign * Delta to
// rounding (the grid values are level / (p-1)).
// The scaled forms (morris_factor_result::*_scaled, filled only when the
// factors are passed) divide this by the factor range, (high - low) for a
// linear factor and (log10 high - log10 low) for a log10 factor, so they are
// derivatives per unit of x (linear) or per decade of x (log10).
//
// Summaries per factor: mu = mean EE, mu* = mean |EE| (Campolongo, F.,
// Cariboni, J. and Saltelli, A. (2007) An effective screening design for
// sensitivity analysis of large models. Environ. Modell. Softw. 22, 1509-1518,
// doi:10.1016/j.envsoft.2006.10.004), sigma = sample standard deviation of EE
// (divisor n - 1; NaN when fewer than two effects). An effect is skipped (and
// counted in n_skipped) when either of its two outputs is not finite.
//
// DEFERRED: Campolongo et al. (2007) selection of r trajectories from a larger
// candidate set to maximise their spread. Trajectories here are independent
// random draws.
//
// Saltelli design and Sobol indices
// ---------------------------------
// Saltelli, A., Annoni, P., Azzini, I., Campolongo, F., Ratto, M. and
// Tarantola, S. (2010) Variance based sensitivity analysis of model output.
// Design and estimator for the total sensitivity index. Comput. Phys. Commun.
// 181, 259-270, doi:10.1016/j.cpc.2009.09.018.
//
// Two N x k matrices A and B of independent pseudo-random uniforms (A filled
// first, row by row, then B, from one splitmix64 stream), and for each factor i
// the matrix AB_i = A with column i taken from B. N (k + 2) model runs.
//
// ROW ORDER of saltelli_design::unit_points (and of the output vector the
// estimator expects), in blocks of N rows:
//   rows 0      ... N-1        : A
//   rows N      ... 2N-1       : B
//   rows (2+i)N ... (3+i)N - 1 : AB_i, i = 0 .. k-1
// so base row j of A is row j, of B is row N + j, of AB_i is row (2 + i) N + j.
//
// Estimators, with Var = population variance (divisor 2N) of f(A) and f(B)
// pooled:
//   first order S1_i (Saltelli et al. 2010, Table 2 (b)):
//     V_i  = (1/N) sum_j f(B)_j (f(AB_i)_j - f(A)_j),         S1_i = V_i / Var
//   total ST_i (Jansen, M. J. W. (1999) Analysis of variance designs for model
//   output. Comput. Phys. Commun. 117, 35-43, doi:10.1016/S0010-4655(98)00154-4;
//   Saltelli et al. 2010 Table 2 (f)):
//     VT_i = (1/(2N)) sum_j (f(A)_j - f(AB_i)_j)^2,           ST_i = VT_i / Var
// A base row j is dropped (from every index, so all use the same rows) when
// any of its k + 2 outputs is not finite; n_base_used reports what was kept.
//
// Bootstrap: n_boot resamples of the kept base rows with replacement (the A,
// B and AB_i outputs of a base row move together; Var is recomputed from each
// resample). Reported per index: the bootstrap standard error (sample s.d. of
// the resampled estimates) and the percentile interval at
// (1 - confidence)/2 and (1 + confidence)/2 (2.5 and 97.5 percent for the
// default 0.95), linear interpolation between order statistics
// (lsdtt::compute_percentiles).
//
// DEFERRED: Sobol' low-discrepancy sequences for A and B (Saltelli et al.
// 2010 use them; pseudo-random draws converge more slowly, as N^-1/2, but the
// estimators are unchanged).
//
// Determinism: every design and bootstrap is a function of its seed only
// (lsdtt::random::splitmix64_stream), identical on every platform.
//
// Refusals (std::invalid_argument): no factors (k = 0), r = 0, p odd or < 2,
// low >= high or non-finite bounds, log10 scale with low <= 0, u outside
// [0, 1], output vector length not equal to the number of design rows, N < 2,
// confidence outside (0, 1).
// -----------------------------------------------------------------------------

#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace lsdtt {
namespace sensitivity {

// -----------------------------------------------------------------------------
// Factors
// -----------------------------------------------------------------------------
enum class factor_scale
{
    linear,
    log10
};

struct factor
{
    std::string name;
    double low = 0.0;
    double high = 1.0;
    factor_scale scale = factor_scale::linear;
};

// Throws std::invalid_argument if the list is empty or any factor is invalid.
void validate_factors(const std::vector<factor>& factors);

// Factor value at unit coordinate u in [0, 1] (see the header comment).
double factor_value_from_unit(const factor& f, double u);

// One design row (k unit coordinates) to k factor values.
std::vector<double> factor_values_from_unit(const std::vector<factor>& factors,
                                            const std::vector<double>& unit_row);

// Width of the factor's range in the coordinate the scaled elementary effects
// use: high - low (linear) or log10 high - log10 low (log10).
double factor_unit_width(const factor& f);

// -----------------------------------------------------------------------------
// Morris design
// -----------------------------------------------------------------------------
struct morris_design
{
    std::size_t n_factors = 0;
    std::size_t n_trajectories = 0;
    std::size_t n_levels = 0;
    double delta = 0.0;

    // Row-major, n_rows() x n_factors.
    std::vector<double> unit_points;

    // Per row: the factor changed from the previous row, and the sign of the
    // change (+1 / -1). For the first row of a trajectory changed_factor is
    // k_no_factor and step_sign is 0.
    std::vector<std::size_t> changed_factor;
    std::vector<int> step_sign;

    static constexpr std::size_t k_no_factor = std::numeric_limits<std::size_t>::max();

    std::size_t n_rows() const { return n_trajectories * (n_factors + 1); }
    double unit(std::size_t row, std::size_t j) const
    {
        return unit_points[row * n_factors + j];
    }
    std::vector<double> unit_row(std::size_t row) const;
};

morris_design make_morris_design(std::size_t n_factors,
                                 std::size_t n_trajectories,
                                 std::size_t n_levels,
                                 std::uint64_t seed);

// Elementary effects in unit-cube coordinates, n_trajectories x n_factors
// row-major; NaN where an effect was skipped (non-finite output).
std::vector<double> compute_morris_elementary_effects(const morris_design& design,
                                                      const std::vector<double>& outputs);

struct morris_factor_result
{
    double mu = std::numeric_limits<double>::quiet_NaN();
    double mu_star = std::numeric_limits<double>::quiet_NaN();
    double sigma = std::numeric_limits<double>::quiet_NaN();

    // Divided by factor_unit_width; NaN unless the factors were passed.
    double mu_scaled = std::numeric_limits<double>::quiet_NaN();
    double mu_star_scaled = std::numeric_limits<double>::quiet_NaN();
    double sigma_scaled = std::numeric_limits<double>::quiet_NaN();

    std::size_t n_effects = 0;
    std::size_t n_skipped = 0;
};

std::vector<morris_factor_result> estimate_morris(const morris_design& design,
                                                  const std::vector<double>& outputs);

// As above, also filling the *_scaled fields. factors.size() must equal
// design.n_factors.
std::vector<morris_factor_result> estimate_morris(const morris_design& design,
                                                  const std::vector<double>& outputs,
                                                  const std::vector<factor>& factors);

// -----------------------------------------------------------------------------
// Saltelli design
// -----------------------------------------------------------------------------
struct saltelli_design
{
    std::size_t n_base = 0;    // N
    std::size_t n_factors = 0; // k

    // Row-major, n_rows() x n_factors, in the block order of the header comment.
    std::vector<double> unit_points;

    std::size_t n_rows() const { return n_base * (n_factors + 2); }
    std::size_t row_a(std::size_t j) const { return j; }
    std::size_t row_b(std::size_t j) const { return n_base + j; }
    std::size_t row_ab(std::size_t i, std::size_t j) const { return (2 + i) * n_base + j; }
    double unit(std::size_t row, std::size_t col) const
    {
        return unit_points[row * n_factors + col];
    }
    std::vector<double> unit_row(std::size_t row) const;
};

saltelli_design make_saltelli_design(std::size_t n_factors,
                                     std::size_t n_base,
                                     std::uint64_t seed);

struct sobol_index
{
    double estimate = std::numeric_limits<double>::quiet_NaN();
    double bootstrap_se = std::numeric_limits<double>::quiet_NaN();
    double ci_low = std::numeric_limits<double>::quiet_NaN();
    double ci_high = std::numeric_limits<double>::quiet_NaN();
};

struct sobol_factor_result
{
    sobol_index first_order; // S1, Saltelli et al. (2010)
    sobol_index total;       // ST, Jansen (1999)
};

struct sobol_result
{
    std::vector<sobol_factor_result> factors;
    double mean = std::numeric_limits<double>::quiet_NaN();     // of f(A), f(B) pooled
    double variance = std::numeric_limits<double>::quiet_NaN(); // population, pooled
    std::size_t n_base_used = 0;
    std::size_t n_base_dropped = 0;
    std::size_t n_boot = 0;
    double confidence = 0.95;
};

// n_boot = 0 gives the point estimates only (bootstrap fields NaN). Indices
// are NaN when fewer than two base rows are kept or Var = 0.
sobol_result estimate_sobol(const saltelli_design& design,
                            const std::vector<double>& outputs,
                            std::size_t n_boot,
                            std::uint64_t bootstrap_seed,
                            double confidence = 0.95);

} // namespace sensitivity
} // namespace lsdtt
