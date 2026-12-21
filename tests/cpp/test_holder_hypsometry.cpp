// test_holder_hypsometry.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Tests for Hölder-conditioned hypsometry (src/cpu/lsdtt_holder_hypsometry_cpu.hpp,
// plan WP B1) and the three src/utils primitives it is built on:
// compute_moment_stats (lsdtt_statistics), compute_equal_count_bands and
// compute_histogram_2d (lsdtt_histogram).
//
// Every expected value is computed here, independently of the code under test,
// from the definitions in the headers: long double sums, std::stable_sort for
// the (value, index) order, the floor(b n / n_bands) band edges in integer
// arithmetic, OLS slopes written out in long double.
//
// TOLERANCES. u = 2^-53 (double unit roundoff). A serial double sum of n
// values of magnitude <= M errs by at most (n - 1) u n M (Higham's gamma_{n-1},
// first order); a mean of values in [0, 1] therefore errs by at most n u. Each
// mode derives its bound from that and prints the measured value beside it.
// The statistical modes (independent) assert bands derived from the sampling
// distribution of a band mean; the seeds are fixed, so the run is
// deterministic, and the band is what justifies the fixed numbers.
//
// Modes (argv[1]):
//   moments      compute_moment_stats: {1,2,3,4,10}, {-1,0,1}, a 1000-value
//                random set against long double two-pass moments; n = 0, n = 1,
//                all-equal (mean exactly the value, m2 = 0, skew/kurt NaN).
//   bands        compute_equal_count_bands: hand cases; band edges =
//                floor(b n / n_bands); order = stable sort by value (ties by
//                ascending index); medians (even count = mean of the two
//                middle); single-value flags; n_bands == n; throws for
//                n_bands < 1, > n, NaN.
//   histogram2d  compute_histogram_2d: bin placement incl. the upper bound in
//                the last bin and half-open interior edges; outside / NaN /
//                inf counted in n_outside; throws.
//   identity     cell-weighted mean of the band means = I_hyp (and I_alpha),
//                N = 300007 (uneven band counts), both normalisations,
//                n_bands automatic, 7 and 37; integrals against long double.
//   basin_stats  metamorphic: on one routed basin of a filled red-noise DEM
//                (D8, lsdtt_flowinfo), I_hyp (min_max, basin passed through
//                include) equals the hypsometric integral of
//                compute_basin_stats (and of compute_descriptive_stats +
//                compute_basin_shape called directly) on the same cells.
//   cell_list    the cell-list overload: scrambled lists (any order,
//                duplicates, negative padding) of every cell / a subset =
//                the full-grid / include-mask forms bitwise (both
//                normalisations, automatic and 13 bands, 1 and 4 threads);
//                empty and all-negative lists invalid; out-of-range entry
//                and shape mismatch throw; min_cells_per_band boundary
//                (59 / 60 cells for 20 x 3) with its message.
//   basin_holder per-basin hypsometry through compute_basin_stats (WP B2): the
//                record = the include-mask form on the basin; below-floor
//                split = a direct count; other statistics unchanged; a small
//                basin invalid without failing; a throw recorded, not raised.
//   independent  alpha a random permutation of a field (5 seeds): theta within
//                4 SE of 0 and B sigma_r^2 / s^2 inside the 0.05 % / 99.95 %
//                chi-square(B - 1) quantiles, for both profiles.
//   monotone     alpha a strictly decreasing function of z (sqrt and linear):
//                band means, medians and theta against the values worked out
//                from the construction in long double.
//   determinism  1 / 3 / 4 threads and repeat calls bitwise identical; z + c
//                bitwise identical under min_max on a dyadic grid; under
//                percentile the measured max difference within 1e-12.
//   ties         alpha in {0.5, 1, 2}: band membership = (alpha*, cell index)
//                order, single-value band counts, determinism; clamped
//                percentile tails of z are ties split by cell order.
//   include      include mask = compacted vectors (bitwise, distinct values);
//                NaN / inf exclusion counts; the raster overload (mask, nodata
//                value, NaN) = vector form; automatic n_bands; degenerate
//                input invalid without throwing; bad options and size
//                mismatches throw.
//   timing       REPORTS wall time and peak RSS of compute_holder_hypsometry
//                alone (no Hölder computation) for the cell counts after the
//                mode (default 1000000). Never asserts. Not registered.
//
// Usage: lsdtt-test-holder-hypsometry <mode> [n_cells...]
// Prints one line per failed check and a final "RESULT: PASS|FAIL".
// -----------------------------------------------------------------------------

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <sys/resource.h>

#include "../../src/core/lsdtt_point_input.hpp"
#include "../../src/core/lsdtt_vector_utils.hpp"
#include "../../src/cpu/lsdtt_basin_cpu.hpp"
#include "../../src/cpu/lsdtt_basin_stats_cpu.hpp"
#include "../../src/cpu/lsdtt_flowinfo_cpu.hpp"
#include "../../src/cpu/lsdtt_holder_exponent_cpu.hpp"
#include "../../src/cpu/lsdtt_holder_hypsometry_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_flow_preprocessing_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_synthetic_surfaces_cpu.hpp"
#include "../../src/utils/lsdtt_histogram.hpp"
#include "../../src/utils/lsdtt_polygon_geometry.hpp"
#include "../../src/utils/lsdtt_statistics.hpp"

using namespace lsdtt;

namespace
{

int g_failures = 0;
int g_checks   = 0;

void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok)
    {
        ++g_failures;
        std::cout << "FAIL: " << what << "\n";
    }
}

constexpr double k_u = 1.1102230246251565e-16;   // 2^-53, double unit roundoff
const double k_nan = std::numeric_limits<double>::quiet_NaN();
const float  k_fnan = std::numeric_limits<float>::quiet_NaN();

using hopts  = lsdtt_holder_hypsometry_options;
using hres   = lsdtt_holder_hypsometry_result;
using hprof  = lsdtt_holder_hypsometry_profile;
using hnorm  = lsdtt_holder_hypsometry_options::normalisation;

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

std::string sci(double v)
{
    std::ostringstream os;
    os << std::scientific << std::setprecision(3) << v;
    return os.str();
}

bool same_bits(double a, double b)
{
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

bool near(double got, double expected, double tol)
{
    return std::fabs(got - expected) <= tol;
}

template <typename F>
bool throws_with(F f, const std::string& fragment, std::string* msg = nullptr)
{
    try
    {
        f();
    }
    catch (const std::invalid_argument& e)
    {
        if (msg) *msg = e.what();
        return std::string(e.what()).find(fragment) != std::string::npos;
    }
    catch (...)
    {
        return false;
    }
    return false;
}

// -----------------------------------------------------------------------------
// Deterministic random numbers: raw mt19937_64 output only (the std::
// distributions are implementation-defined).
// -----------------------------------------------------------------------------
struct rng_t
{
    std::mt19937_64 g;
    explicit rng_t(std::uint64_t seed) : g(seed) {}
    double u01() { return static_cast<double>(g() >> 11) * (1.0 / 9007199254740992.0); }
    std::uint64_t below(std::uint64_t n) { return g() % n; }
};

// Fisher-Yates permutation of 0..n-1.
std::vector<std::size_t> permutation(std::size_t n, std::uint64_t seed)
{
    std::vector<std::size_t> p(n);
    for (std::size_t i = 0; i < n; ++i) p[i] = i;
    rng_t r(seed);
    for (std::size_t i = n; i > 1; --i)
        std::swap(p[i - 1], p[static_cast<std::size_t>(r.below(i))]);
    return p;
}

// floor(b n / nb) in exact integer arithmetic (b n < 2^64 for every size used
// here: b <= 1003, n <= 10^7).
std::size_t band_edge(std::size_t b, std::size_t n, std::size_t nb)
{
    return static_cast<std::size_t>(
        (static_cast<std::uint64_t>(b) * static_cast<std::uint64_t>(n)) / nb);
}

// Median of a sorted run v[s, e): middle, or mean of the two middle.
long double run_median(const std::vector<long double>& v, std::size_t s, std::size_t e)
{
    const std::size_t c = e - s;
    const std::size_t mid = s + c / 2;
    return (c % 2 == 1) ? v[mid] : 0.5L * (v[mid - 1] + v[mid]);
}

struct ols_ld
{
    long double slope = 0, intercept = 0, sxx = 0;
    long double sum_abs_w = 0;   // sum |x_b - xbar| / Sxx
};

ols_ld ols(const std::vector<long double>& x, const std::vector<long double>& y)
{
    const std::size_t n = x.size();
    long double mx = 0, my = 0;
    for (std::size_t i = 0; i < n; ++i) { mx += x[i]; my += y[i]; }
    mx /= n; my /= n;
    long double sxx = 0, sxy = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
        sxx += (x[i] - mx) * (x[i] - mx);
        sxy += (x[i] - mx) * (y[i] - my);
    }
    ols_ld r;
    r.sxx = sxx;
    r.slope = sxy / sxx;
    r.intercept = my - r.slope * mx;
    for (std::size_t i = 0; i < n; ++i) r.sum_abs_w += std::fabs(x[i] - mx) / sxx;
    return r;
}

// -----------------------------------------------------------------------------
// Result comparison. Every double compared by bit pattern (so NaN == NaN), every
// vector element by element. total_seconds is ignored. Returns the names of the
// fields that differ (empty when identical). skip_z_bounds: leave out
// z_lower_bound / z_upper_bound (the z + c test checks them separately).
// -----------------------------------------------------------------------------
void diff_profile(const hprof& a, const hprof& b, const std::string& p,
                  std::vector<std::string>& d)
{
    auto vd = [&](const std::vector<double>& x, const std::vector<double>& y, const char* n) {
        bool same = x.size() == y.size();
        for (std::size_t i = 0; same && i < x.size(); ++i) same = same_bits(x[i], y[i]);
        if (!same) d.push_back(p + "." + n);
    };
    vd(a.band_median, b.band_median, "band_median");
    vd(a.band_mean, b.band_mean, "band_mean");
    if (a.band_n_cells != b.band_n_cells) d.push_back(p + ".band_n_cells");
    if (a.band_single_value != b.band_single_value) d.push_back(p + ".band_single_value");
    if (!same_bits(a.residual_sd, b.residual_sd)) d.push_back(p + ".residual_sd");
    if (!same_bits(a.residual_skewness, b.residual_skewness)) d.push_back(p + ".residual_skewness");
    if (!same_bits(a.residual_excess_kurtosis, b.residual_excess_kurtosis))
        d.push_back(p + ".residual_excess_kurtosis");
    if (!same_bits(a.theta, b.theta)) d.push_back(p + ".theta");
    if (!same_bits(a.theta_intercept, b.theta_intercept)) d.push_back(p + ".theta_intercept");
    if (a.n_single_value_bands != b.n_single_value_bands) d.push_back(p + ".n_single_value_bands");
}

std::vector<std::string> diff_results(const hres& a, const hres& b, bool skip_z_bounds = false)
{
    std::vector<std::string> d;
    if (a.valid != b.valid) d.push_back("valid");
    if (a.message != b.message) d.push_back("message");
    if (a.normalisation_choice != b.normalisation_choice) d.push_back("normalisation_choice");
    if (a.n_cells_considered != b.n_cells_considered) d.push_back("n_cells_considered");
    if (a.n_excluded_z_invalid != b.n_excluded_z_invalid) d.push_back("n_excluded_z_invalid");
    if (a.n_excluded_alpha_invalid != b.n_excluded_alpha_invalid) d.push_back("n_excluded_alpha_invalid");
    if (a.n_cells != b.n_cells) d.push_back("n_cells");
    if (!skip_z_bounds)
    {
        if (!same_bits(a.z_lower_bound, b.z_lower_bound)) d.push_back("z_lower_bound");
        if (!same_bits(a.z_upper_bound, b.z_upper_bound)) d.push_back("z_upper_bound");
    }
    if (!same_bits(a.alpha_lower_bound, b.alpha_lower_bound)) d.push_back("alpha_lower_bound");
    if (!same_bits(a.alpha_upper_bound, b.alpha_upper_bound)) d.push_back("alpha_upper_bound");
    if (a.n_bands != b.n_bands) d.push_back("n_bands");
    if (a.n_bands_automatic != b.n_bands_automatic) d.push_back("n_bands_automatic");
    if (!same_bits(a.I_hyp, b.I_hyp)) d.push_back("I_hyp");
    if (!same_bits(a.I_alpha, b.I_alpha)) d.push_back("I_alpha");
    diff_profile(a.hyp_given_alpha, b.hyp_given_alpha, "hyp_given_alpha", d);
    diff_profile(a.alpha_given_z, b.alpha_given_z, "alpha_given_z", d);
    if (a.joint_histogram_bins != b.joint_histogram_bins) d.push_back("joint_histogram_bins");
    if (a.joint_alpha_edges != b.joint_alpha_edges) d.push_back("joint_alpha_edges");
    if (a.joint_z_edges != b.joint_z_edges) d.push_back("joint_z_edges");
    if (a.joint_counts != b.joint_counts) d.push_back("joint_counts");
    return d;
}

std::string join(const std::vector<std::string>& v)
{
    std::string s;
    for (const auto& x : v) s += (s.empty() ? "" : ",") + x;
    return s.empty() ? "(none)" : s;
}

// Largest absolute difference over every double of two valid results of the
// same shape (bounds, integrals, profile summaries and band vectors).
double max_abs_diff(const hres& a, const hres& b, bool skip_z_bounds)
{
    double m = 0.0;
    auto f = [&](double x, double y) {
        if (std::isnan(x) && std::isnan(y)) return;
        m = std::max(m, std::fabs(x - y));
    };
    if (!skip_z_bounds) { f(a.z_lower_bound, b.z_lower_bound); f(a.z_upper_bound, b.z_upper_bound); }
    f(a.alpha_lower_bound, b.alpha_lower_bound);
    f(a.alpha_upper_bound, b.alpha_upper_bound);
    f(a.I_hyp, b.I_hyp);
    f(a.I_alpha, b.I_alpha);
    for (const auto& pr : {std::make_pair(&a.hyp_given_alpha, &b.hyp_given_alpha),
                          std::make_pair(&a.alpha_given_z, &b.alpha_given_z)})
    {
        const hprof& p = *pr.first;
        const hprof& q = *pr.second;
        f(p.residual_sd, q.residual_sd);
        f(p.residual_skewness, q.residual_skewness);
        f(p.residual_excess_kurtosis, q.residual_excess_kurtosis);
        f(p.theta, q.theta);
        f(p.theta_intercept, q.theta_intercept);
        for (std::size_t i = 0; i < std::min(p.band_mean.size(), q.band_mean.size()); ++i)
        {
            f(p.band_mean[i], q.band_mean[i]);
            f(p.band_median[i], q.band_median[i]);
        }
    }
    return m;
}

// Normalised values as the header defines them, in double, from the bounds the
// result reports: clamp((v - lo) / (hi - lo), 0, 1) = clamp((v - lo) * inv).
std::vector<double> normalise(const std::vector<double>& v, double lo, double hi)
{
    const double inv = 1.0 / (hi - lo);
    std::vector<double> out(v.size());
    for (std::size_t i = 0; i < v.size(); ++i)
        out[i] = std::min(1.0, std::max(0.0, (v[i] - lo) * inv));
    return out;
}

// Expected bands, built here without compute_equal_count_bands: the cell
// positions stable-sorted by value (equal values keep ascending position),
// split at floor(b n / nb).
struct expected_bands
{
    std::vector<std::size_t> order;
    std::vector<std::size_t> start;   // nb + 1
};

expected_bands make_expected_bands(const std::vector<double>& v, std::size_t nb)
{
    expected_bands eb;
    eb.order.resize(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) eb.order[i] = i;
    std::stable_sort(eb.order.begin(), eb.order.end(),
                     [&](std::size_t a, std::size_t b) { return v[a] < v[b]; });
    eb.start.resize(nb + 1);
    for (std::size_t b = 0; b <= nb; ++b) eb.start[b] = band_edge(b, v.size(), nb);
    return eb;
}

// The full expected profile (band means of `other` over bands of `banding`,
// medians of `banding`, single-value count), and asserts the code's profile
// against it: counts exactly, single-value flags exactly, medians within 2u,
// means within (n_b + 2) u (values in [0, 1]).
int check_profile_against_reference(const hprof& p, const std::vector<double>& banding,
                                    const std::vector<double>& other, std::size_t nb,
                                    const std::string& label, double* max_mean_err = nullptr)
{
    const expected_bands eb = make_expected_bands(banding, nb);
    int n_single = 0;
    double worst_mean = 0.0, worst_median = 0.0;
    bool counts_ok = p.band_n_cells.size() == nb, flags_ok = p.band_single_value.size() == nb;
    bool means_ok = p.band_mean.size() == nb, medians_ok = p.band_median.size() == nb;
    for (std::size_t b = 0; b < nb && counts_ok && flags_ok && means_ok && medians_ok; ++b)
    {
        const std::size_t s = eb.start[b], e = eb.start[b + 1], c = e - s;
        long double sum = 0;
        std::vector<long double> vals;
        for (std::size_t k = s; k < e; ++k)
        {
            sum += other[eb.order[k]];
            vals.push_back(banding[eb.order[k]]);
        }
        const long double mean = sum / c;
        const long double med = run_median(vals, 0, c);
        const bool single = banding[eb.order[s]] == banding[eb.order[e - 1]];
        n_single += single ? 1 : 0;
        if (static_cast<std::size_t>(p.band_n_cells[b]) != c) counts_ok = false;
        if ((p.band_single_value[b] != 0) != single) flags_ok = false;
        const double em = std::fabs(p.band_mean[b] - static_cast<double>(mean));
        const double ed = std::fabs(p.band_median[b] - static_cast<double>(med));
        worst_mean = std::max(worst_mean, em);
        worst_median = std::max(worst_median, ed);
        if (em > (static_cast<double>(c) + 2.0) * k_u) means_ok = false;
        if (ed > 2.0 * k_u) medians_ok = false;
    }
    check(counts_ok, label + ": band counts = floor(b N / n_bands) differences");
    check(flags_ok, label + ": single-value flags match the (value, cell) order");
    check(means_ok, label + ": band means within (n_b + 2) u of the reference (worst " +
                        sci(worst_mean) + ")");
    check(medians_ok, label + ": band medians within 2u of the reference (worst " +
                          sci(worst_median) + ")");
    check(p.n_single_value_bands == n_single,
          label + ": n_single_value_bands " + std::to_string(p.n_single_value_bands) +
              " = reference " + std::to_string(n_single));
    if (max_mean_err) *max_mean_err = worst_mean;
    return n_single;
}

std::vector<double> to_double(const std::vector<float>& v)
{
    return std::vector<double>(v.begin(), v.end());
}

// =============================================================================
// moments
// =============================================================================
struct ld_moments { long double mean, m2, m3, m4, g1, g2; };

ld_moments reference_moments(const std::vector<double>& v)
{
    ld_moments r{};
    long double s = 0;
    for (const double x : v) s += x;
    r.mean = s / v.size();
    long double s2 = 0, s3 = 0, s4 = 0;
    for (const double x : v)
    {
        const long double d = x - r.mean;
        s2 += d * d; s3 += d * d * d; s4 += d * d * d * d;
    }
    r.m2 = s2 / v.size(); r.m3 = s3 / v.size(); r.m4 = s4 / v.size();
    r.g1 = r.m3 / (r.m2 * std::sqrt(r.m2));
    r.g2 = r.m4 / (r.m2 * r.m2) - 3.0L;
    return r;
}

void run_moments()
{
    // Hand set {1,2,3,4,10}: mean 4, deviations -3,-2,-1,0,6, m2 = 50/5 = 10,
    // m3 = 180/5 = 36, m4 = 1394/5 = 278.8; g1 = 36 / 10^1.5, g2 = 2.788 - 3.
    {
        const std::vector<double> v{1, 2, 3, 4, 10};
        const lsdtt_moment_stats m = compute_moment_stats(v);
        const long double g1 = 36.0L / (10.0L * std::sqrt(10.0L));
        const long double g2 = 278.8L / 100.0L - 3.0L;
        std::cout << "{1,2,3,4,10}: mean " << num(m.mean) << " m2 " << num(m.m2) << " m3 "
                  << num(m.m3) << " m4 " << num(m.m4) << " sd " << num(m.stddev_population)
                  << " g1 " << num(m.skewness) << " (hand " << num(static_cast<double>(g1))
                  << ") g2 " << num(m.excess_kurtosis) << " (hand "
                  << num(static_cast<double>(g2)) << ")\n";
        check(m.n_values == 5, "{1,2,3,4,10}: n_values 5");
        // Sums of small integers are exact in double; only m4 = 1394/5 and the
        // ratios round. Tolerances: 2u relative for one division, 8u relative
        // for g1 (sqrt, product, division), 8u * (|g2| + 3) for g2 (the -3
        // cancels the leading digits).
        check(m.mean == 4.0, "{1,2,3,4,10}: mean exactly 4");
        check(m.m2 == 10.0, "{1,2,3,4,10}: m2 exactly 10");
        check(m.m3 == 36.0, "{1,2,3,4,10}: m3 exactly 36");
        check(near(m.m4, 278.8, 2 * k_u * 278.8), "{1,2,3,4,10}: m4 = 278.8");
        check(near(m.stddev_population, std::sqrt(10.0), 2 * k_u * 4), "{1,2,3,4,10}: sd = sqrt(10)");
        check(near(m.skewness, static_cast<double>(g1), 8 * k_u * 1.2), "{1,2,3,4,10}: g1 = 36/10^1.5");
        check(near(m.excess_kurtosis, static_cast<double>(g2), 8 * k_u * 3.3),
              "{1,2,3,4,10}: g2 = 278.8/100 - 3 = -0.212");
    }
    // Symmetric {-1,0,1}: g1 exactly 0; m2 = 2/3, m4 = 2/3, g2 = 1.5 - 3 = -1.5.
    {
        const lsdtt_moment_stats m = compute_moment_stats({-1.0, 0.0, 1.0});
        std::cout << "{-1,0,1}: g1 " << num(m.skewness) << " g2 " << num(m.excess_kurtosis) << "\n";
        check(m.skewness == 0.0, "{-1,0,1}: skewness exactly 0");
        check(near(m.excess_kurtosis, -1.5, 8 * k_u * 4.5), "{-1,0,1}: excess kurtosis -1.5");
    }
    // 1000 values: lognormal-ish (exp of a sum of uniforms), skewed, against
    // long double two-pass. Errors: each sum of 1000 terms within 1000 u of its
    // magnitude, so relative 1e-12 is a generous bound for the moments and the
    // ratios (measured printed).
    {
        rng_t r(17);
        std::vector<double> v(1000);
        for (auto& x : v) x = std::exp(r.u01() + r.u01() + r.u01() - 1.5) * 100.0 + 7.0;
        const lsdtt_moment_stats m = compute_moment_stats(v);
        const ld_moments e = reference_moments(v);
        auto rel = [](double g, long double x) {
            return static_cast<double>(std::fabs((g - x) / x));
        };
        std::cout << "random 1000: g1 " << num(m.skewness) << " (ref "
                  << num(static_cast<double>(e.g1)) << ", rel " << sci(rel(m.skewness, e.g1))
                  << ") g2 " << num(m.excess_kurtosis) << " (ref "
                  << num(static_cast<double>(e.g2)) << ", rel "
                  << sci(rel(m.excess_kurtosis, e.g2)) << ")\n";
        check(rel(m.mean, e.mean) < 1e-12, "random 1000: mean");
        check(rel(m.m2, e.m2) < 1e-12, "random 1000: m2");
        check(rel(m.m3, e.m3) < 1e-12, "random 1000: m3");
        check(rel(m.m4, e.m4) < 1e-12, "random 1000: m4");
        check(rel(m.skewness, e.g1) < 1e-12, "random 1000: skewness");
        check(rel(m.excess_kurtosis, e.g2) < 1e-12, "random 1000: excess kurtosis");
    }
    // n = 0: everything NaN.
    {
        const lsdtt_moment_stats m = compute_moment_stats({});
        check(m.n_values == 0, "n = 0: n_values 0");
        check(std::isnan(m.mean) && std::isnan(m.m2) && std::isnan(m.m3) && std::isnan(m.m4) &&
                  std::isnan(m.stddev_population) && std::isnan(m.skewness) &&
                  std::isnan(m.excess_kurtosis),
              "n = 0: every numeric field NaN");
    }
    // n = 1.
    {
        const lsdtt_moment_stats m = compute_moment_stats({2.5});
        check(m.n_values == 1 && m.mean == 2.5 && m.m2 == 0.0 && m.m3 == 0.0 && m.m4 == 0.0 &&
                  m.stddev_population == 0.0,
              "n = 1: mean = value, central moments 0");
        check(std::isnan(m.skewness) && std::isnan(m.excess_kurtosis), "n = 1: g1, g2 NaN");
    }
    // All equal, a value whose sum / n is not the value in double: 0.1 x 3
    // sums to 0.30000000000000004, / 3 = 0.10000000000000002.
    {
        const double s = (0.1 + 0.1) + 0.1;
        std::cout << "0.1 x 3: naive sum / 3 = " << num(s / 3.0) << "\n";
        const lsdtt_moment_stats m = compute_moment_stats({0.1, 0.1, 0.1});
        check(m.mean == 0.1, "all equal: mean is the value exactly (not sum / n)");
        check(m.m2 == 0.0 && m.m3 == 0.0 && m.m4 == 0.0 && m.stddev_population == 0.0,
              "all equal: central moments exactly 0");
        check(std::isnan(m.skewness) && std::isnan(m.excess_kurtosis), "all equal: g1, g2 NaN");
    }
}

// =============================================================================
// bands
// =============================================================================
void check_bands_against_reference(const std::vector<double>& v, std::size_t nb,
                                   const std::string& label)
{
    const lsdtt_equal_count_bands b = compute_equal_count_bands(v, nb);
    const expected_bands eb = make_expected_bands(v, nb);
    check(b.n_values == v.size() && b.n_bands == nb, label + ": n_values / n_bands");
    check(b.order == eb.order, label + ": order = stable sort by value (ties by ascending index)");
    check(b.band_start == eb.start, label + ": band_start = floor(b n / n_bands)");
    bool counts = b.band_count.size() == nb, med = b.band_median.size() == nb,
         single = b.band_single_value.size() == nb;
    for (std::size_t k = 0; k < nb && counts && med && single; ++k)
    {
        const std::size_t s = eb.start[k], e = eb.start[k + 1];
        if (b.band_count[k] != e - s) counts = false;
        std::vector<long double> vals;
        for (std::size_t i = s; i < e; ++i) vals.push_back(v[eb.order[i]]);
        // The median of two doubles: 0.5 (a + b) in double is the correctly
        // rounded long double value unless a + b overflows (not here).
        const double em = static_cast<double>(run_median(vals, 0, vals.size()));
        if (!same_bits(b.band_median[k], em) && !near(b.band_median[k], em, k_u * std::fabs(em)))
            med = false;
        if ((b.band_single_value[k] != 0) != (vals.front() == vals.back())) single = false;
    }
    check(counts, label + ": band counts");
    check(med, label + ": band medians (odd: middle, even: mean of two middle)");
    check(single, label + ": single-value flags");
    // Counts differ by at most one.
    const auto mm = std::minmax_element(b.band_count.begin(), b.band_count.end());
    check(*mm.second - *mm.first <= 1, label + ": counts differ by at most one");
}

void run_bands()
{
    // Hand case: {3,1,2,1,3,1}, 2 bands. Sorted (value, index): (1,1) (1,3)
    // (1,5) (2,2) (3,0) (3,4). Band 0 = indices {1,3,5}, all 1: single value,
    // median 1. Band 1 = {2,0,4}, values {2,3,3}: median 3, not single.
    {
        const lsdtt_equal_count_bands b = compute_equal_count_bands({3, 1, 2, 1, 3, 1}, 2);
        check((b.order == std::vector<std::size_t>{1, 3, 5, 2, 0, 4}), "hand 6/2: order 1,3,5,2,0,4");
        check((b.band_start == std::vector<std::size_t>{0, 3, 6}), "hand 6/2: band_start 0,3,6");
        check(b.band_median[0] == 1.0 && b.band_median[1] == 3.0, "hand 6/2: medians 1 and 3");
        check(b.band_single_value[0] == 1 && b.band_single_value[1] == 0, "hand 6/2: single flags 1,0");
    }
    // Even counts: {4,1,3,2}: 1 band median (2+3)/2 = 2.5; 2 bands 1.5, 3.5.
    {
        const lsdtt_equal_count_bands b1 = compute_equal_count_bands({4, 1, 3, 2}, 1);
        check(b1.band_median[0] == 2.5, "hand {4,1,3,2}/1: median 2.5");
        const lsdtt_equal_count_bands b2 = compute_equal_count_bands({4, 1, 3, 2}, 2);
        check(b2.band_median[0] == 1.5 && b2.band_median[1] == 3.5, "hand {4,1,3,2}/2: medians 1.5, 3.5");
    }
    // Ties straddling an edge: {5,5,5,5,5,0}, 3 bands. Sorted (0,5) (5,0)
    // (5,1) (5,2) (5,3) (5,4): band 0 = {5, 0} (values 0, 5: not single,
    // median 2.5), band 1 = {1, 2}, band 2 = {3, 4} (single, median 5).
    {
        const lsdtt_equal_count_bands b = compute_equal_count_bands({5, 5, 5, 5, 5, 0}, 3);
        check((b.order == std::vector<std::size_t>{5, 0, 1, 2, 3, 4}), "ties 6/3: order 5,0,1,2,3,4");
        check(b.band_single_value[0] == 0 && b.band_single_value[1] == 1 && b.band_single_value[2] == 1,
              "ties 6/3: single flags 0,1,1");
        check(b.band_median[0] == 2.5 && b.band_median[1] == 5.0 && b.band_median[2] == 5.0,
              "ties 6/3: medians 2.5, 5, 5");
    }
    // Uneven n: 7 values, 3 bands: edges floor(7b/3) = 0, 2, 4, 7.
    {
        const lsdtt_equal_count_bands b = compute_equal_count_bands({7, 6, 5, 4, 3, 2, 1}, 3);
        check((b.band_start == std::vector<std::size_t>{0, 2, 4, 7}), "7/3: band_start 0,2,4,7");
        check((b.band_count == std::vector<std::size_t>{2, 2, 3}), "7/3: counts 2,2,3");
        check(b.band_median[2] == 6.0, "7/3: odd band median 6 (of 5,6,7)");
    }
    // Random with heavy ties (values 0..4) and distinct values, several band
    // counts including n_bands == n; infinities sort to the ends.
    {
        rng_t r(5);
        std::vector<double> ties(1003), distinct(1003);
        for (std::size_t i = 0; i < ties.size(); ++i)
        {
            ties[i] = static_cast<double>(r.below(5));
            distinct[i] = r.u01();
        }
        for (const std::size_t nb : {1u, 2u, 7u, 10u, 64u, 1003u})
        {
            check_bands_against_reference(ties, nb, "ties n=1003 nb=" + std::to_string(nb));
            check_bands_against_reference(distinct, nb, "distinct n=1003 nb=" + std::to_string(nb));
        }
        std::vector<double> with_inf = distinct;
        with_inf[10] = std::numeric_limits<double>::infinity();
        with_inf[20] = -std::numeric_limits<double>::infinity();
        check_bands_against_reference(with_inf, 9, "with +-inf nb=9");
        const lsdtt_equal_count_bands b = compute_equal_count_bands(with_inf, 9);
        check(b.order.front() == 20 && b.order.back() == 10, "with +-inf: -inf first, +inf last");
    }
    // Throws.
    check(throws_with([] { (void)compute_equal_count_bands({1, 2, 3}, 0); }, "n_bands must be >= 1"),
          "throws for n_bands = 0");
    check(throws_with([] { (void)compute_equal_count_bands({1, 2, 3}, 4); },
                      "n_bands (4) exceeds the number of values (3)"),
          "throws for n_bands > n");
    check(throws_with([] { (void)compute_equal_count_bands({}, 1); }, "exceeds the number of values (0)"),
          "throws for empty input");
    check(throws_with([] { (void)compute_equal_count_bands({1, k_nan, 3}, 1); }, "must not be NaN"),
          "throws for NaN");
}

// =============================================================================
// histogram2d
// =============================================================================
void run_histogram2d()
{
    // 4 x 2 bins on [0,1] x [0,2]: x edges 0, .25, .5, .75, 1 and y edges
    // 0, 1, 2 (all exact in binary).
    const double inf = std::numeric_limits<double>::infinity();
    const std::vector<double> x{0.0, 1.0, 0.25, 0.2499, 0.75, 0.5,  -0.1, 0.5, k_nan, 0.5,   inf, 1.0};
    const std::vector<double> y{0.0, 2.0, 1.0,  0.999,  1.5,  1.0,  0.5,  2.1, 1.0,   k_nan, 0.0, 0.0};
    const lsdtt_histogram_2d h = compute_histogram_2d(x, y, 4, 2, 0.0, 1.0, 0.0, 2.0);
    auto at = [&](std::size_t ix, std::size_t iy) { return h.counts[ix * 2 + iy]; };
    check(h.nx == 4 && h.ny == 2 && h.counts.size() == 8, "4 x 2: shape");
    check((h.x_edges == std::vector<double>{0.0, 0.25, 0.5, 0.75, 1.0}), "x edges 0..1 by 0.25");
    check((h.y_edges == std::vector<double>{0.0, 1.0, 2.0}), "y edges 0, 1, 2");
    // Expected: (0,0)->[0][0]; (1,2)->[3][1] (upper bound in the last bin);
    // (0.25,1)->[1][1] (interior edge opens the upper bin); (0.2499,0.999)->[0][0];
    // (0.75,1.5)->[3][1]; (0.5,1)->[2][1]; (1,0)->[3][0]; five outside.
    std::vector<std::int64_t> exp(8, 0);
    exp[0 * 2 + 0] = 2; exp[3 * 2 + 1] = 2; exp[1 * 2 + 1] = 1; exp[2 * 2 + 1] = 1; exp[3 * 2 + 0] = 1;
    check(h.counts == exp, "counts per bin (upper bound in last bin, interior edges half-open)");
    check(at(3, 1) == 2, "value equal to both upper bounds lands in the last bin");
    check(h.n_counted == 7 && h.n_outside == 5,
          "n_counted 7, n_outside 5 (below, above, NaN x, NaN y, inf): got " +
              std::to_string(h.n_counted) + ", " + std::to_string(h.n_outside));
    std::int64_t total = 0;
    for (const auto c : h.counts) total += c;
    check(total == h.n_counted && h.n_counted + h.n_outside == static_cast<std::int64_t>(x.size()),
          "sum of counts = n_counted, n_counted + n_outside = n");

    check(throws_with([] { (void)compute_histogram_2d({1, 2}, {1}, 2, 2, 0, 1, 0, 1); }, "differ in size"),
          "throws: x, y sizes differ");
    check(throws_with([] { (void)compute_histogram_2d({1}, {1}, 0, 2, 0, 1, 0, 1); }, "must be >= 1"),
          "throws: nx = 0");
    check(throws_with([] { (void)compute_histogram_2d({1}, {1}, 2, 0, 0, 1, 0, 1); }, "must be >= 1"),
          "throws: ny = 0");
    check(throws_with([] { (void)compute_histogram_2d({1}, {1}, 2, 2, 0, k_nan, 0, 1); }, "must be finite"),
          "throws: NaN bound");
    check(throws_with([] {
              (void)compute_histogram_2d({1}, {1}, 2, 2, 0, 1, 0,
                                         std::numeric_limits<double>::infinity());
          }, "must be finite"),
          "throws: infinite bound");
    check(throws_with([] { (void)compute_histogram_2d({1}, {1}, 2, 2, 1, 1, 0, 1); }, "lower bound must be <"),
          "throws: x lower == upper");
    check(throws_with([] { (void)compute_histogram_2d({1}, {1}, 2, 2, 0, 1, 2, 1); }, "lower bound must be <"),
          "throws: y lower > upper");
}

// =============================================================================
// identity
// =============================================================================
void run_identity()
{
    // N = 300007 = 37 * 8108 + 11, so with 37 bands the counts are 8108 and
    // 8109; with 7 bands 42858 / 42857.
    const std::size_t N = 300007;
    rng_t r(2026);
    std::vector<float> z(N), a(N);
    for (std::size_t i = 0; i < N; ++i)
    {
        const double u = r.u01();
        z[i] = static_cast<float>(1000.0 + 500.0 * u * u);           // skewed
        a[i] = static_cast<float>(0.4 + 1.6 * std::sqrt(r.u01()));   // skewed the other way
    }
    std::cout << "N = " << N << "; residual bound (N + n_max + 2) u for a mean in [0, 1]\n";
    for (const hnorm norm : {hnorm::percentile, hnorm::min_max})
        for (const int nb : {0, 7, 37})
        {
            hopts o;
            o.normalisation_choice = norm;
            o.n_bands = nb;
            o.n_threads = 4;
            const hres res = compute_holder_hypsometry(z, a, {}, o);
            const std::string label = holder_hypsometry_normalisation_name(norm) + " n_bands=" +
                                      std::to_string(nb);
            check(res.valid, label + ": valid");
            if (!res.valid) continue;
            const std::size_t B = static_cast<std::size_t>(res.n_bands);
            if (nb == 0) check(B == 37 && res.n_bands_automatic, label + ": automatic = 300007 / 8000 = 37");
            // Integrals against long double, from the reported bounds.
            const std::vector<double> zs = normalise(to_double(z), res.z_lower_bound, res.z_upper_bound);
            const std::vector<double> as = normalise(to_double(a), res.alpha_lower_bound, res.alpha_upper_bound);
            long double sz = 0, sa = 0;
            for (std::size_t i = 0; i < N; ++i) { sz += zs[i]; sa += as[i]; }
            const double Iz = static_cast<double>(sz / N), Ia = static_cast<double>(sa / N);
            // Weighted band means.
            long double wz = 0, wa = 0;
            std::int64_t nsum = 0, nmax = 0, nmin = INT64_MAX;
            for (std::size_t b = 0; b < B; ++b)
            {
                const std::int64_t nbc = res.hyp_given_alpha.band_n_cells[b];
                wz += static_cast<long double>(nbc) * res.hyp_given_alpha.band_mean[b];
                wa += static_cast<long double>(res.alpha_given_z.band_n_cells[b]) *
                      res.alpha_given_z.band_mean[b];
                nsum += nbc;
                nmax = std::max(nmax, nbc);
                nmin = std::min(nmin, nbc);
            }
            const double rz = static_cast<double>(wz / N) - res.I_hyp;
            const double ra = static_cast<double>(wa / N) - res.I_alpha;
            const double bound = (static_cast<double>(N) + static_cast<double>(nmax) + 2.0) * k_u;
            std::cout << label << ": bands " << B << " (" << nmin << ".." << nmax << " cells)"
                      << "  I_hyp " << num(res.I_hyp) << "  identity residual hyp " << sci(rz)
                      << " alpha " << sci(ra) << "  |I - long double| hyp "
                      << sci(std::fabs(res.I_hyp - Iz)) << " alpha "
                      << sci(std::fabs(res.I_alpha - Ia)) << "  bound " << sci(bound) << "\n";
            check(nsum == static_cast<std::int64_t>(N), label + ": band counts sum to N");
            check(nmax - nmin == 1, label + ": band counts differ by exactly one (uneven N)");
            check(std::fabs(rz) <= bound, label + ": sum n_b mean_b / N = I_hyp within bound");
            check(std::fabs(ra) <= bound, label + ": sum n_b mean_b / N = I_alpha within bound");
            check(std::fabs(res.I_hyp - Iz) <= (N + 1.0) * k_u, label + ": I_hyp = long double mean z*");
            check(std::fabs(res.I_alpha - Ia) <= (N + 1.0) * k_u, label + ": I_alpha = long double mean alpha*");
            // min_max bounds are the extremes.
            if (norm == hnorm::min_max)
            {
                const auto zm = std::minmax_element(z.begin(), z.end());
                const auto am = std::minmax_element(a.begin(), a.end());
                check(res.z_lower_bound == *zm.first && res.z_upper_bound == *zm.second &&
                          res.alpha_lower_bound == *am.first && res.alpha_upper_bound == *am.second,
                      label + ": min_max bounds are the data extremes");
            }
            else
            {
                const std::vector<double> pz = compute_percentiles(to_double(z), {1.0, 99.0});
                check(res.z_lower_bound == pz[0] && res.z_upper_bound == pz[1],
                      label + ": percentile bounds = compute_percentiles 1, 99");
            }
            // Every band against the independent reference (both profiles).
            check_profile_against_reference(res.hyp_given_alpha, as, zs, B, label + " hyp|alpha");
            check_profile_against_reference(res.alpha_given_z, zs, as, B, label + " alpha|z");
            // The summary from the code's own profile: residual moments of
            // r_b = band_mean_b - I (long double, two-pass) and theta = OLS of
            // band mean on band median. Inputs are the same doubles, so only
            // the arithmetic differs: B-term sums, relative error ~ B u;
            // asserted 1e-12 relative (sd, theta), 1e-9 absolute (skewness,
            // kurtosis, ratios of moments of residuals that nearly cancel).
            for (const auto& pp : {std::make_pair(&res.hyp_given_alpha, res.I_hyp),
                                   std::make_pair(&res.alpha_given_z, res.I_alpha)})
            {
                const hprof& p = *pp.first;
                std::vector<double> rr(B);
                for (std::size_t b = 0; b < B; ++b) rr[b] = p.band_mean[b] - pp.second;
                const ld_moments e = reference_moments(rr);
                std::vector<long double> x(p.band_median.begin(), p.band_median.end());
                std::vector<long double> y(p.band_mean.begin(), p.band_mean.end());
                const ols_ld f = ols(x, y);
                const double sd = static_cast<double>(std::sqrt(e.m2));
                const std::string w = label + (pp.first == &res.hyp_given_alpha ? " hyp|alpha" : " alpha|z");
                check(std::fabs(p.residual_sd - sd) <= 1e-12 * sd,
                      w + ": residual_sd = population SD of band_mean - I (" + num(p.residual_sd) +
                          " vs " + num(sd) + ")");
                check(std::fabs(p.residual_skewness - static_cast<double>(e.g1)) <= 1e-9,
                      w + ": residual_skewness = g1 of the residuals");
                check(std::fabs(p.residual_excess_kurtosis - static_cast<double>(e.g2)) <= 1e-9,
                      w + ": residual_excess_kurtosis = g2 of the residuals");
                check(std::fabs(p.theta - static_cast<double>(f.slope)) <=
                          1e-12 * std::max(1.0, std::fabs(static_cast<double>(f.slope))),
                      w + ": theta = OLS slope of band mean on band median");
                check(std::fabs(p.theta_intercept - static_cast<double>(f.intercept)) <= 1e-12,
                      w + ": theta_intercept = OLS intercept");
            }
        }
}

// =============================================================================
// basin_stats
// =============================================================================
// The routed basin shared by basin_stats and basin_holder: a filled red-noise
// DEM with a tent tilt towards the north and south edges (as
// tests/cpp/test_erodibility_calibration.cpp builds its steady-state
// landscapes), routed D8 "oooo". The basin is the largest complete one of at
// most 6000 pixels.
struct basin_fixture
{
    int nr = 160, nc = 240;
    double dx = 30.0;
    lsdtt_raster_meta m;
    lsdtt_raster_cpu dem;
    std::unique_ptr<lsdtt_flowinfo> flow;
    std::int64_t outlet = -1;
    std::vector<std::uint8_t> include;
    std::size_t n_basin = 0;
};

basin_fixture make_basin_fixture()
{
    basin_fixture bf;
    const int nr = bf.nr, nc = bf.nc;
    const double dx = bf.dx;
    lsdtt_raster_cpu noise = generate_red_noise_surface(nr, nc, dx, 11, 0.0, 3.0, 6, 1);
    std::vector<float> d = noise.get_data();
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
            d[static_cast<std::size_t>(r) * nc + c] +=
                static_cast<float>(100.0 + 0.02 * dx * std::min(r, nr - 1 - r));
    bf.m = noise.get_meta();
    bf.m.set_default_synthetic_georeference();
    bf.dem = fill_pits(lsdtt_raster_cpu(std::move(d), std::vector<std::uint8_t>(noise.get_mask()), bf.m),
                       1e-4f, "oooo", 1);

    lsdtt_flowinfo_options fo;
    fo.boundary_conditions = "oooo";
    fo.n_threads = 1;
    fo.build_topological_order = true;
    fo.build_s_vector = true;
    bf.flow = std::make_unique<lsdtt_flowinfo>(bf.dem.get_data_array(), bf.dem.get_mask_array(),
                                               bf.dem.get_meta(), fo);
    const lsdtt_flowinfo& flow = *bf.flow;

    std::vector<std::int64_t> cand;
    for (std::int64_t i = 0; i < static_cast<std::int64_t>(flow.full_grid_size()); ++i)
        if (flow.is_valid_cell(i) && flow.s_vector_size(i) <= 6000 && flow.s_vector_size(i) >= 500)
            cand.push_back(i);
    std::stable_sort(cand.begin(), cand.end(), [&](std::int64_t a, std::int64_t b) {
        return flow.s_vector_size(a) > flow.s_vector_size(b);
    });
    for (const std::int64_t c : cand)
        if (lsdtt_basin_cpu(c, flow).check_basin_completeness()) { bf.outlet = c; break; }
    if (bf.outlet < 0) return bf;

    const std::size_t n_total = static_cast<std::size_t>(nr) * nc;
    bf.include.assign(n_total, 0);
    for (const std::int64_t p : flow.upslope_nodes(bf.outlet)) bf.include[static_cast<std::size_t>(p)] = 1;
    for (const auto v : bf.include) bf.n_basin += v;
    return bf;
}

// An outlet point at a flat index, as lsdtt-basin-stats builds it (no snapping).
lsdtt_input_point outlet_point(const lsdtt_flowinfo& flow, const lsdtt_raster_meta& m,
                               std::int64_t flat, int id)
{
    lsdtt_input_point pt;
    pt.point_id = id;
    pt.status = lsdtt_point_input_status::success;
    pt.row = flow.row_from_flat(flat);
    pt.col = flow.col_from_flat(flat);
    pt.flat = flat;
    const lsdtt_xy oxy = cell_center_from_row_col(m, pt.row, pt.col);
    pt.x = oxy.x;
    pt.y = oxy.y;
    return pt;
}

void run_basin_stats()
{
    basin_fixture bf = make_basin_fixture();
    check(bf.outlet >= 0, "a complete basin of 500-6000 pixels exists");
    if (bf.outlet < 0) return;
    const int nr = bf.nr, nc = bf.nc;
    const lsdtt_raster_meta& m = bf.m;
    const lsdtt_raster_cpu& dem = bf.dem;
    const lsdtt_flowinfo& flow = *bf.flow;
    const std::vector<std::uint8_t>& include = bf.include;
    const std::size_t n_total = static_cast<std::size_t>(nr) * nc;
    const std::size_t n_basin = bf.n_basin;

    // Alpha: any valid field (only the elevation enters I_hyp).
    rng_t r(99);
    std::vector<float> alpha(n_total);
    for (auto& v : alpha) v = static_cast<float>(0.2 + r.u01());

    // The hypsometry on the basin cells (include), min_max, vector and raster forms.
    hopts o;
    o.normalisation_choice = hnorm::min_max;
    o.n_threads = 1;
    const std::vector<float>& z = dem.get_data();
    const hres hv = compute_holder_hypsometry(z, alpha, include, o);
    std::vector<std::uint8_t> amask(n_total, 1);
    const lsdtt_raster_cpu alpha_r(std::vector<float>(alpha), std::move(amask), m);
    const hres hr = compute_holder_hypsometry(dem, alpha_r, include, o);
    check(hv.valid && hr.valid, "hypsometry valid on the basin");
    check(diff_results(hv, hr).empty(), "raster overload = vector overload on the basin: differs in " +
                                            join(diff_results(hv, hr)));

    // basin-stats: compute_basin_stats exactly as lsdtt-basin-stats calls it,
    // with shape metrics on (the hypsometric integral is a shape metric).
    // Gradient and flow distance all-nodata (they do not enter the integral).
    const lsdtt_raster_cpu empty_grad(std::vector<float>(n_total, 0.0f),
                                      std::vector<std::uint8_t>(n_total, 0), m);
    const lsdtt_raster_cpu empty_fd(std::vector<float>(n_total, 0.0f),
                                    std::vector<std::uint8_t>(n_total, 0), m);
    const lsdtt_input_point pt = outlet_point(flow, m, bf.outlet, 1);
    basin_stats_options bo;
    bo.snapping_method = "none";
    bo.reject_nodata_edge_basins = false;
    bo.calculate_shape_metrics = true;
    bo.collect_elevation_values = true;
    lsdtt_coordinate_transform no_transform;
    const std::vector<basin_stats_outlet_result> bs =
        compute_basin_stats(flow, dem, empty_grad, empty_fd, nullptr, no_transform, {pt}, bo);
    check(bs.size() == 1 && bs[0].outcome == basin_stats_outcome::success,
          "compute_basin_stats succeeds on the basin");
    if (bs.empty() || bs[0].outcome != basin_stats_outcome::success) return;
    const basin_stats_record& rec = bs[0].record;
    check(rec.shape_valid, "basin-stats shape metrics valid");

    // Same cells: the multiset of elevations basin-stats used = the include cells.
    std::vector<float> e_bs = bs[0].elevation_values, e_in;
    for (std::size_t i = 0; i < n_total; ++i)
        if (include[i]) e_in.push_back(z[i]);
    std::sort(e_bs.begin(), e_bs.end());
    std::sort(e_in.begin(), e_in.end());
    check(e_bs == e_in, "basin-stats elevations = the include cells (same multiset)");
    check(rec.n_pixels == static_cast<std::size_t>(hv.n_cells) && hv.n_cells == static_cast<std::int64_t>(n_basin),
          "n_pixels = n_cells = basin size (" + std::to_string(n_basin) + ")");
    check(hv.z_lower_bound == rec.stats.min && hv.z_upper_bound == rec.stats.max,
          "min_max bounds = basin-stats min and max exactly");

    // The two functions basin-stats composes, called directly on the include
    // cells in row-major order.
    std::vector<double> e_rm;
    for (std::size_t i = 0; i < n_total; ++i)
        if (include[i]) e_rm.push_back(z[i]);
    const lsdtt_descriptive_stats ds = compute_descriptive_stats(e_rm);
    const std::vector<lsdtt_xy> ring{{0, 0}, {1000, 0}, {1000, 1000}, {0, 1000}};
    const lsdtt_basin_shape sh = compute_basin_shape(ring, 1000.0, ds.min, ds.mean, ds.max);

    // Bound: I = sum fl((z - lo) inv) / N: each term within 2u relative (<= 2u),
    // the sum within N u (terms <= 1), the division u: |dI| <= (N + 3) u.
    // basin-stats: the mean of N floats within N u max|z|, then
    // (mean - min) / H: |dHI| <= (N u max|z| + 2 u max|z|) / H + 2u.
    const double N = static_cast<double>(n_basin);
    const double H = rec.stats.max - rec.stats.min;
    const double zmax = std::max(std::fabs(rec.stats.max), std::fabs(rec.stats.min));
    const double bound = (N + 3.0) * k_u + ((N + 2.0) * k_u * zmax) / H + 2.0 * k_u;
    const double diff_bs = hv.I_hyp - rec.hypsometric_integral;
    const double diff_direct = hv.I_hyp - sh.hypsometric_integral;
    std::cout << "basin outlet (" << pt.row << "," << pt.col << "), " << n_basin
              << " cells (real D8 routing of a filled red-noise DEM, " << nr << " x " << nc
              << "), relief " << num(H) << " m\n"
              << "  I_hyp (min_max)             = " << num(hv.I_hyp) << "\n"
              << "  basin-stats HI              = " << num(rec.hypsometric_integral)
              << "  diff " << sci(diff_bs) << "\n"
              << "  descriptive_stats + shape   = " << num(sh.hypsometric_integral)
              << "  diff " << sci(diff_direct) << "\n"
              << "  bound                       = " << sci(bound) << "\n";
    check(std::fabs(diff_bs) <= bound, "I_hyp = basin-stats hypsometric integral within the bound");
    check(std::fabs(diff_direct) <= bound,
          "I_hyp = compute_basin_shape(compute_descriptive_stats) HI within the bound");
    // The same identity at percentile normalisation does NOT hold (bounds are
    // the 1st and 99th percentiles); printed for the record.
    hopts op = o;
    op.normalisation_choice = hnorm::percentile;
    const hres hp = compute_holder_hypsometry(z, alpha, include, op);
    std::cout << "  (I_hyp percentile 1-99 on the same cells = " << num(hp.I_hyp) << ")\n";
}

// =============================================================================
// cell_list
// =============================================================================
// The cell-list overload against the include-mask form (the B1 route, tested
// above against the compacted vectors): the same cells, given in any order,
// with duplicates and negative padding, give a bitwise identical result.
void run_cell_list()
{
    const int nr = 83, nc = 71;
    const std::size_t n = static_cast<std::size_t>(nr) * nc;
    lsdtt_raster_meta m;
    m.n_rows = nr;
    m.n_cols = nc;
    m.cell_size = 10.0;
    m.no_data_value = -9999.0f;
    m.set_default_synthetic_georeference();
    rng_t r(7);
    std::vector<float> z(n), a(n);
    std::vector<std::uint8_t> zm(n, 1), am(n, 1);
    for (std::size_t i = 0; i < n; ++i)
    {
        z[i] = static_cast<float>(200.0 + 500.0 * r.u01());
        a[i] = static_cast<float>(0.3 + 1.4 * r.u01());
        const double u = r.u01();
        if (u < 0.01) zm[i] = 0;                       // DEM mask 0
        else if (u < 0.02) z[i] = -9999.0f;            // DEM nodata value
        else if (u < 0.03) z[i] = k_fnan;              // DEM NaN
        else if (u < 0.05) am[i] = 0;                  // alpha nodata
        else if (u < 0.06) a[i] = k_fnan;              // alpha NaN
    }
    const lsdtt_raster_cpu dem(std::vector<float>(z), std::vector<std::uint8_t>(zm), m);
    const lsdtt_raster_cpu alpha(std::vector<float>(a), std::vector<std::uint8_t>(am), m);

    std::vector<std::uint8_t> sub(n, 0);
    std::vector<std::int64_t> sub_list;
    for (std::size_t i = 0; i < n; ++i)
        if (r.u01() < 0.3) { sub[i] = 1; sub_list.push_back(static_cast<std::int64_t>(i)); }
    const std::size_t n_sub = sub_list.size();

    // Scrambled lists: reversed, every 7th duplicated, -1 / -5 padding.
    auto scramble = [](std::vector<std::int64_t> v, std::uint64_t seed) {
        std::vector<std::int64_t> out;
        for (std::size_t k = 0; k < v.size(); ++k)
        {
            out.push_back(v[k]);
            if (k % 7 == 0) out.push_back(v[k]);
            if (k % 11 == 0) out.push_back(-1);
        }
        out.push_back(-5);
        const std::vector<std::size_t> p = permutation(out.size(), seed);
        std::vector<std::int64_t> s(out.size());
        for (std::size_t k = 0; k < p.size(); ++k) s[k] = out[p[k]];
        return s;
    };
    std::vector<std::int64_t> all_list(n);
    for (std::size_t i = 0; i < n; ++i) all_list[i] = static_cast<std::int64_t>(i);
    const std::vector<std::int64_t> all_s = scramble(all_list, 3);
    const std::vector<std::int64_t> sub_s = scramble(sub_list, 4);

    int n_cases = 0;
    for (const hnorm norm : {hnorm::percentile, hnorm::min_max})
        for (const int nb : {0, 13})
            for (const int threads : {1, 4})
            {
                hopts o;
                o.normalisation_choice = norm;
                o.n_bands = nb;
                o.n_threads = threads;
                o.compute_joint_histogram = true;
                const std::string l = std::string(norm == hnorm::min_max ? "min_max" : "percentile") +
                                      " n_bands " + std::to_string(nb) + " threads " +
                                      std::to_string(threads);
                const hres full = compute_holder_hypsometry(dem, alpha, {}, o);
                const hres full_l = compute_holder_hypsometry(dem, alpha, all_s.data(),
                                                              all_s.data() + all_s.size(), o);
                check(full.valid && full_l.valid, l + ": full grid valid");
                check(diff_results(full, full_l).empty(),
                      l + ": all cells (scrambled list) = full grid: differs in " +
                          join(diff_results(full, full_l)));
                const hres inc = compute_holder_hypsometry(dem, alpha, sub, o);
                const hres inc_l = compute_holder_hypsometry(dem, alpha, sub_s.data(),
                                                             sub_s.data() + sub_s.size(), o);
                check(inc.valid && inc_l.valid, l + ": subset valid");
                check(diff_results(inc, inc_l).empty(),
                      l + ": subset (scrambled list) = include mask: differs in " +
                          join(diff_results(inc, inc_l)));
                check(inc_l.n_cells_considered == static_cast<std::int64_t>(n_sub),
                      l + ": n_cells_considered = distinct non-negative entries (" +
                          std::to_string(n_sub) + ")");
                check(inc_l.n_cells + inc_l.n_excluded_z_invalid + inc_l.n_excluded_alpha_invalid ==
                          inc_l.n_cells_considered,
                      l + ": used + excluded = considered");
                ++n_cases;
            }
    std::cout << "cell_list: " << n_cases << " option sets; " << n << " cells, subset " << n_sub
              << ", scrambled lists of " << all_s.size() << " and " << sub_s.size() << " entries\n";

    // Empty, all-negative, out-of-range.
    hopts o;
    const std::vector<std::int64_t> none;
    const hres e = compute_holder_hypsometry(dem, alpha, none.data(), none.data(), o);
    check(!e.valid && !e.message.empty() && e.n_cells_considered == 0, "empty list: invalid, no throw");
    const std::vector<std::int64_t> negs{-1, -2, -1};
    const hres en = compute_holder_hypsometry(dem, alpha, negs.data(), negs.data() + negs.size(), o);
    check(!en.valid && en.n_cells_considered == 0, "all-negative list: invalid, 0 considered");
    const std::vector<std::int64_t> oob{0, 1, static_cast<std::int64_t>(n)};
    check(throws_with([&] { (void)compute_holder_hypsometry(dem, alpha, oob.data(), oob.data() + 3, o); }, ""),
          "entry = number of cells throws invalid_argument");
    lsdtt_raster_meta m2 = m;
    m2.n_cols = nc - 1;
    const lsdtt_raster_cpu alpha2(std::vector<float>(static_cast<std::size_t>(nr) * (nc - 1), 1.0f),
                                  std::vector<std::uint8_t>(static_cast<std::size_t>(nr) * (nc - 1), 1), m2);
    check(throws_with([&] { (void)compute_holder_hypsometry(dem, alpha2, sub_s.data(), sub_s.data() + 3, o); }, ""),
          "mismatched alpha shape throws invalid_argument");

    // min_cells_per_band: n_bands x min > N is invalid, = N is valid. All-valid
    // cells so N is the list length.
    {
        std::vector<std::int64_t> good;
        for (std::size_t i = 0; i < n && good.size() < 60; ++i)
            if (zm[i] && std::isfinite(z[i]) && z[i] != -9999.0f && am[i] && std::isfinite(a[i]))
                good.push_back(static_cast<std::int64_t>(i));
        check(good.size() == 60, "60 cells with both values found");
        hopts oc;
        oc.min_cells_per_band = 3;
        oc.normalisation_choice = hnorm::min_max;
        const hres h60 = compute_holder_hypsometry(dem, alpha, good.data(), good.data() + 60, oc);
        check(h60.valid && h60.n_bands == 20 && h60.n_bands_automatic,
              "60 cells, automatic 20 bands x 3: valid");
        const hres h59 = compute_holder_hypsometry(dem, alpha, good.data(), good.data() + 59, oc);
        check(!h59.valid && h59.message == "59 cells for 20 (automatic) bands; at least 3 cells per band (60 cells) are needed",
              "59 cells, automatic 20 bands x 3: invalid with the message (got \"" + h59.message + "\")");
        oc.n_bands = 15;
        oc.min_cells_per_band = 4;
        const hres h4 = compute_holder_hypsometry(dem, alpha, good.data(), good.data() + 59, oc);
        check(!h4.valid && h4.message == "59 cells for 15 bands; at least 4 cells per band (60 cells) are needed",
              "59 cells, 15 bands x 4: invalid (got \"" + h4.message + "\")");
        oc.min_cells_per_band = 1;
        const hres h1 = compute_holder_hypsometry(dem, alpha, good.data(), good.data() + 59, oc);
        check(h1.valid, "59 cells, 15 bands x 1: valid");
        oc.min_cells_per_band = 3;
        oc.n_bands = 19;
        const hres h19 = compute_holder_hypsometry(dem, alpha, good.data(), good.data() + 59, oc);
        check(h19.valid, "59 cells, 19 bands x 3 = 57: valid");
        // min_cells_per_band = 1 is the plain rule: identical to the default.
        hopts od, o1;
        o1.min_cells_per_band = 1;
        const hres rd = compute_holder_hypsometry(dem, alpha, sub, od);
        const hres r1 = compute_holder_hypsometry(dem, alpha, sub, o1);
        check(diff_results(rd, r1).empty(), "min_cells_per_band 1 = default");
        hopts o0;
        o0.min_cells_per_band = 0;
        check(throws_with([&] { validate_holder_hypsometry_options(o0); },
                          "holder_hypsometry min_cells_per_band must be >= 1 (got 0)"),
              "min_cells_per_band 0 refused");
    }
}

// =============================================================================
// basin_holder
// =============================================================================
// Per-basin Hölder hypsometry through compute_basin_stats (plan WP B2), as
// lsdtt-basin-stats calls it: alpha computed once on the whole DEM, each
// basin's cells passed as its upslope slice.
void run_basin_holder()
{
    basin_fixture bf = make_basin_fixture();
    check(bf.outlet >= 0, "a complete basin of 500-6000 pixels exists");
    if (bf.outlet < 0) return;
    const lsdtt_raster_cpu& dem = bf.dem;
    const lsdtt_flowinfo& flow = *bf.flow;
    const std::size_t n_total = static_cast<std::size_t>(bf.nr) * bf.nc;

    // Alpha on the whole DEM; a floor high enough that some basin cells fall
    // below it (the filled DEM has near-flat floors).
    lsdtt_holder_exponent_options ho;
    ho.n_threads = 1;
    ho.min_oscillation_metres = 0.5;
    ho.compute_below_floor_mask = true;
    const lsdtt_holder_exponent_result hx = compute_holder_exponent(dem, ho);

    // A small basin too (30-59 cells): it cannot hold 20 bands x 3 cells.
    std::int64_t small = -1;
    for (std::int64_t i = 0; i < static_cast<std::int64_t>(flow.full_grid_size()) && small < 0; ++i)
    {
        if (!flow.is_valid_cell(i) || bf.include[static_cast<std::size_t>(i)]) continue;
        const auto sz = flow.s_vector_size(i);
        const int rr = flow.row_from_flat(i), cc = flow.col_from_flat(i);
        if (sz >= 30 && sz < 60 && rr > 20 && rr < bf.nr - 20 && cc > 20 && cc < bf.nc - 20 &&
            lsdtt_basin_cpu(i, flow).check_basin_completeness())
            small = i;
    }
    check(small >= 0, "a complete interior basin of 30-59 pixels exists");

    hopts hy;
    hy.compute_profiles = false;   // as the CLI
    hy.min_cells_per_band = 3;
    hy.n_threads = 1;

    const lsdtt_raster_cpu empty_grad(std::vector<float>(n_total, 0.0f),
                                      std::vector<std::uint8_t>(n_total, 0), bf.m);
    const lsdtt_raster_cpu empty_fd(std::vector<float>(n_total, 0.0f),
                                    std::vector<std::uint8_t>(n_total, 0), bf.m);
    lsdtt_coordinate_transform no_transform;
    std::vector<lsdtt_input_point> pts{outlet_point(flow, bf.m, bf.outlet, 1)};
    if (small >= 0) pts.push_back(outlet_point(flow, bf.m, small, 2));

    basin_stats_options bo;
    bo.snapping_method = "none";
    bo.reject_nodata_edge_basins = false;
    bo.calculate_shape_metrics = true;
    const std::vector<basin_stats_outlet_result> off =
        compute_basin_stats(flow, dem, empty_grad, empty_fd, nullptr, no_transform, pts, bo);
    bo.holder_alpha = &hx.holder_exponent;
    bo.holder_below_floor_mask = &hx.below_floor_mask;
    bo.holder_hypsometry = &hy;
    const std::vector<basin_stats_outlet_result> on =
        compute_basin_stats(flow, dem, empty_grad, empty_fd, nullptr, no_transform, pts, bo);

    check(on.size() == pts.size() && off.size() == pts.size(), "one result per outlet");
    if (on.size() != pts.size() || off.size() != pts.size()) return;
    for (std::size_t k = 0; k < pts.size(); ++k)
    {
        check(on[k].outcome == basin_stats_outcome::success && off[k].outcome == basin_stats_outcome::success,
              "outlet " + std::to_string(k + 1) + ": success with and without the Hölder stage");
        check(!off[k].record.holder_hypsometry_computed, "outlet " + std::to_string(k + 1) + ": off = not computed");
        check(on[k].record.holder_hypsometry_computed, "outlet " + std::to_string(k + 1) + ": on = computed");
        // The rest of the record does not change.
        check(same_bits(on[k].record.hypsometric_integral, off[k].record.hypsometric_integral) &&
                  on[k].record.n_pixels == off[k].record.n_pixels &&
                  same_bits(on[k].record.stats.mean, off[k].record.stats.mean),
              "outlet " + std::to_string(k + 1) + ": other basin statistics bitwise unchanged");
    }

    // Large basin: the record = the include-mask form on the same cells (an
    // independent route: the basin as a full-grid mask, not its slice).
    const basin_stats_record& rec = on[0].record;
    const hres ref = compute_holder_hypsometry(dem, hx.holder_exponent, bf.include, hy);
    check(rec.holder_hypsometry.valid && ref.valid, "large basin valid");
    check(diff_results(rec.holder_hypsometry, ref).empty(),
          "large basin: record = include-mask form: differs in " + join(diff_results(rec.holder_hypsometry, ref)));
    check(rec.holder_hypsometry.n_cells_considered == static_cast<std::int64_t>(bf.n_basin),
          "large basin: considered = basin size");

    // Below-floor split, counted directly.
    std::int64_t n_bf = 0, n_alpha_bad = 0;
    const std::vector<float>& z = dem.get_data();
    const std::vector<float>& bfd = hx.below_floor_mask.get_data();
    const std::vector<std::uint8_t>& am = hx.holder_exponent.get_mask();
    for (std::size_t i = 0; i < n_total; ++i)
    {
        if (!bf.include[i] || !std::isfinite(z[i])) continue;
        if (bfd[i] == 1.0f) ++n_bf;
        if (!am.empty() && am[i] == 0) ++n_alpha_bad;
    }
    std::cout << "large basin " << bf.n_basin << " cells: used " << rec.holder_hypsometry.n_cells
              << ", alpha excluded " << rec.holder_hypsometry.n_excluded_alpha_invalid
              << " (below floor " << rec.holder_n_excluded_alpha_below_floor << ", direct count " << n_bf
              << "), bands " << rec.holder_hypsometry.n_bands << "\n";
    check(n_bf > 0, "the 0.5 m floor puts some basin cells below it (so the split is exercised)");
    check(rec.holder_n_excluded_alpha_below_floor == n_bf, "below-floor count = direct count");
    check(rec.holder_n_excluded_alpha_below_floor <= rec.holder_hypsometry.n_excluded_alpha_invalid,
          "below-floor cells are among the alpha exclusions");
    check(rec.holder_hypsometry.n_excluded_alpha_invalid == n_alpha_bad,
          "alpha exclusions = basin cells with alpha nodata");

    // Small basin: invalid, with the min-cells message; the record is still returned.
    if (small >= 0)
    {
        const hres& hs = on[1].record.holder_hypsometry;
        std::cout << "small basin " << on[1].record.n_pixels << " cells: valid " << hs.valid
                  << ", message \"" << hs.message << "\"\n";
        check(!hs.valid && hs.message.find("at least 3 cells per band (60 cells) are needed") != std::string::npos,
              "small basin: invalid for too few cells, with the message");
    }

    // Without the below-floor mask the split count is 0; the hypsometry is the same.
    bo.holder_below_floor_mask = nullptr;
    const std::vector<basin_stats_outlet_result> nomask =
        compute_basin_stats(flow, dem, empty_grad, empty_fd, nullptr, no_transform, {pts[0]}, bo);
    check(nomask.size() == 1 && nomask[0].record.holder_n_excluded_alpha_below_floor == 0 &&
              diff_results(nomask[0].record.holder_hypsometry, rec.holder_hypsometry).empty(),
          "no below-floor mask: split 0, hypsometry unchanged");

    // holder_hypsometry set without an alpha raster: off.
    bo.holder_alpha = nullptr;
    const std::vector<basin_stats_outlet_result> noalpha =
        compute_basin_stats(flow, dem, empty_grad, empty_fd, nullptr, no_transform, {pts[0]}, bo);
    check(noalpha.size() == 1 && !noalpha[0].record.holder_hypsometry_computed,
          "no alpha raster: stage off");

    // A throw inside the hypsometry (alpha of the wrong shape) is recorded on
    // the basin, not raised.
    lsdtt_raster_meta m2 = bf.m;
    m2.n_cols = bf.nc - 1;
    const std::size_t n2 = static_cast<std::size_t>(bf.nr) * (bf.nc - 1);
    const lsdtt_raster_cpu bad_alpha(std::vector<float>(n2, 1.0f), std::vector<std::uint8_t>(n2, 1), m2);
    bo.holder_alpha = &bad_alpha;
    const std::vector<basin_stats_outlet_result> thrown =
        compute_basin_stats(flow, dem, empty_grad, empty_fd, nullptr, no_transform, {pts[0]}, bo);
    check(thrown.size() == 1 && thrown[0].outcome == basin_stats_outcome::success &&
              thrown[0].record.holder_hypsometry_computed && !thrown[0].record.holder_hypsometry.valid &&
              !thrown[0].record.holder_hypsometry.message.empty(),
          "alpha shape mismatch: basin succeeds, hypsometry invalid with the message (\"" +
              (thrown.empty() ? std::string() : thrown[0].record.holder_hypsometry.message) + "\")");
}

// =============================================================================
// independent
// =============================================================================
// Wilson-Hilferty chi-square quantile for k dof at standard normal quantile zq.
double chi2_quantile(double k, double zq)
{
    const double c = 2.0 / (9.0 * k);
    const double t = 1.0 - c + zq * std::sqrt(c);
    return k * t * t * t;
}

void run_independent()
{
    // z: a 512 x 512 red-noise surface (spatially correlated); alpha: a random
    // permutation (fixed seeds) of a second, skewed field, so alpha is
    // independent of z by construction. N = 262144, automatic bands
    // 262144 / 8000 = 32, m = 8192 cells per band exactly.
    //
    // Under a random partition into B bands of m cells (N = B m), with
    // S^2 = N sigma^2 / (N - 1) (sigma^2 the population variance of the
    // averaged variable), the permutation ANOVA result is E[sum_b m (mean_b -
    // I)^2] = (B - 1) S^2, so with s = S / sqrt(m) (the standard error of one
    // band mean, without the finite-population factor) and sigma_r^2 =
    // sum r_b^2 / B (the population SD the code reports), B sigma_r^2 / s^2 ~
    // chi-square(B - 1) (band means of 8192 cells are close to normal), and
    // E[sigma_r] ~ s sqrt((B - 1) / B) = 0.984 s. Asserted inside the
    // two-sided 0.1 % Wilson-Hilferty quantiles (z = 3.2905): [11.29, 63.71]
    // for B = 32, i.e. sigma_r / s in [0.59, 1.41].
    // theta: residual covariance s^2 (I - J / B); the OLS slope is invariant
    // to the common shift J, so SE(theta) = s / sqrt(Sxx) over the band
    // medians; asserted |theta| <= 4 SE.
    const int n = 512;
    const std::size_t N = static_cast<std::size_t>(n) * n;
    const lsdtt_raster_cpu zr = generate_red_noise_surface(n, n, 10.0, 3, 500.0, 40.0, 6, 1);
    const std::vector<float>& z = zr.get_data();
    rng_t r(7);
    std::vector<float> field(N);
    for (auto& v : field) { const double u = r.u01(); v = static_cast<float>(0.3 + 1.5 * u * u * u); }

    const double zq = 3.2905;
    for (const std::uint64_t seed : {101ull, 202ull, 303ull, 404ull, 505ull})
    {
        const std::vector<std::size_t> p = permutation(N, seed);
        std::vector<float> alpha(N);
        for (std::size_t i = 0; i < N; ++i) alpha[i] = field[p[i]];
        hopts o;
        o.n_threads = 4;
        const hres res = compute_holder_hypsometry(z, alpha, {}, o);
        check(res.valid && res.n_bands == 32, "seed " + std::to_string(seed) + ": valid, 32 bands");
        if (!res.valid) continue;
        const std::vector<double> zs = normalise(to_double(z), res.z_lower_bound, res.z_upper_bound);
        const std::vector<double> as = normalise(to_double(alpha), res.alpha_lower_bound, res.alpha_upper_bound);
        const double B = res.n_bands;
        const double mcell = static_cast<double>(N) / B;
        const double q_lo = chi2_quantile(B - 1, -zq), q_hi = chi2_quantile(B - 1, zq);

        auto assess = [&](const hprof& prof, const std::vector<double>& other, const char* name) {
            const lsdtt_moment_stats ms = compute_moment_stats(other);
            const double S2 = ms.m2 * static_cast<double>(N) / (static_cast<double>(N) - 1.0);
            const double s = std::sqrt(S2 / mcell);
            std::vector<long double> x(prof.band_median.begin(), prof.band_median.end());
            std::vector<long double> y(prof.band_mean.begin(), prof.band_mean.end());
            const ols_ld f = ols(x, y);
            const double se = s / std::sqrt(static_cast<double>(f.sxx));
            const double stat = B * prof.residual_sd * prof.residual_sd / (s * s);
            std::cout << "seed " << seed << " " << name << ": theta " << sci(prof.theta)
                      << "  SE " << sci(se) << "  |theta|/SE " << std::fixed << std::setprecision(2)
                      << std::fabs(prof.theta) / se << std::defaultfloat << "  sigma_r "
                      << sci(prof.residual_sd) << "  s " << sci(s) << "  sigma_r/s "
                      << std::fixed << std::setprecision(3) << prof.residual_sd / s
                      << "  B sigma_r^2/s^2 " << std::setprecision(2) << stat << " in ["
                      << q_lo << ", " << q_hi << "]" << std::defaultfloat << "\n";
            check(std::fabs(prof.theta) <= 4.0 * se,
                  std::string("seed ") + std::to_string(seed) + " " + name + ": |theta| <= 4 SE");
            check(stat >= q_lo && stat <= q_hi,
                  std::string("seed ") + std::to_string(seed) + " " + name +
                      ": B sigma_r^2 / s^2 inside the chi-square(B-1) 0.05 %-99.95 % band");
            // theta is the OLS slope of the code's own profile: cross-check.
            check(near(prof.theta, static_cast<double>(f.slope), 1e-9 * (1.0 + std::fabs(prof.theta))),
                  std::string(name) + ": theta = OLS slope of band mean on band median");
        };
        assess(res.hyp_given_alpha, zs, "I_hyp|alpha*");
        assess(res.alpha_given_z, as, "I_alpha|z*  ");
    }
}

// =============================================================================
// monotone
// =============================================================================
// k = a random permutation of 0..N-1 over the cells; z = k (exact in float);
// alpha = g(N - 1 - k) with g strictly increasing, so alpha strictly
// decreasing in z. min_max normalisation: z* = k / (N - 1) exactly (to
// rounding), alpha* = g(j) / g(N - 1) with j = N - 1 - k (g(0) = 0).
//
// alpha* band b (ascending alpha*) = positions [s_b, e_b) = j in [s_b, e_b) =
// k in (N - 1 - e_b, N - 1 - s_b]; its mean z* = (N - 1 - (s + e - 1) / 2) /
// (N - 1) exactly; its median alpha* = median g(j) / g(N - 1). z* band b = k in
// [s, e): median z* = (s + (c - 1) / 2) / (N - 1), mean alpha* = mean over
// j = N - 1 - k of g(j) / g(N - 1). theta is then the OLS slope of those
// values, in long double.
//
// Bounds: band means within (m + 3) u (values in [0,1], m-term sum, one
// division, the normalisation's 2u), medians within 4u, theta within
// sum_b |w_b| ((m + 3) u + |theta| 4u) + 8 B u (1 + |theta|) max(1, sum|w_b|),
// w_b = (x_b - xbar) / Sxx (the second term the OLS's own rounding).
void run_monotone_case(const std::string& gname, double (*g)(double), std::size_t N, int nb)
{
    const std::vector<std::size_t> k = permutation(N, 4242);
    std::vector<float> z(N), alpha(N);
    for (std::size_t i = 0; i < N; ++i)
    {
        z[i] = static_cast<float>(k[i]);
        alpha[i] = static_cast<float>(g(static_cast<double>(N - 1 - k[i])));
    }
    // Precondition: alpha strictly decreasing in z after float rounding.
    std::vector<float> by_k(N);
    for (std::size_t i = 0; i < N; ++i) by_k[k[i]] = alpha[i];
    bool strict = true;
    for (std::size_t q = 1; q < N; ++q) strict = strict && by_k[q] < by_k[q - 1];
    check(strict, gname + ": precondition, alpha strictly decreasing in z (float)");

    hopts o;
    o.normalisation_choice = hnorm::min_max;
    o.n_bands = nb;
    o.n_threads = 3;
    const hres res = compute_holder_hypsometry(z, alpha, {}, o);
    check(res.valid, gname + ": valid");
    if (!res.valid) return;
    const std::size_t B = static_cast<std::size_t>(res.n_bands);
    const long double L = static_cast<long double>(N - 1);
    const long double ahi = by_k[0];   // g(N - 1), j = N - 1 at k = 0
    // alpha* of j (j = N - 1 - k), exactly as stored in float.
    auto astar = [&](std::size_t j) { return static_cast<long double>(by_k[N - 1 - j]) / ahi; };

    std::vector<long double> x_h(B), y_h(B), x_a(B), y_a(B);
    std::size_t mmax = 0;
    for (std::size_t b = 0; b < B; ++b)
    {
        const std::size_t s = band_edge(b, N, B), e = band_edge(b + 1, N, B), c = e - s;
        mmax = std::max(mmax, c);
        // hyp | alpha*: j in [s, e)
        y_h[b] = (L - (static_cast<long double>(s) + static_cast<long double>(e) - 1.0L) / 2.0L) / L;
        const std::size_t mid = s + c / 2;
        x_h[b] = (c % 2 == 1) ? astar(mid) : 0.5L * (astar(mid - 1) + astar(mid));
        // alpha | z*: k in [s, e)
        x_a[b] = (static_cast<long double>(s) + (static_cast<long double>(c) - 1.0L) / 2.0L) / L;
        long double sum = 0;
        for (std::size_t kk = s; kk < e; ++kk) sum += astar(N - 1 - kk);
        y_a[b] = sum / c;
    }
    const ols_ld fh = ols(x_h, y_h), fa = ols(x_a, y_a);

    auto compare = [&](const hprof& p, const std::vector<long double>& x,
                       const std::vector<long double>& y, const ols_ld& f, const std::string& name) {
        double wm = 0, wd = 0;
        for (std::size_t b = 0; b < B; ++b)
        {
            wm = std::max(wm, static_cast<double>(std::fabs(p.band_mean[b] - y[b])));
            wd = std::max(wd, static_cast<double>(std::fabs(p.band_median[b] - x[b])));
        }
        const double th = static_cast<double>(f.slope);
        const double sw = static_cast<double>(f.sum_abs_w);
        const double bound = sw * ((mmax + 3.0) * k_u + std::fabs(th) * 4.0 * k_u) +
                             8.0 * B * k_u * (1.0 + std::fabs(th)) * std::max(1.0, sw);
        std::cout << gname << " N=" << N << " bands " << B << " " << name << ": theta "
                  << num(p.theta) << "  expected " << num(th) << "  diff "
                  << sci(p.theta - th) << "  bound " << sci(bound) << "  worst band mean "
                  << sci(wm) << ", median " << sci(wd) << "\n";
        check(wm <= (mmax + 3.0) * k_u, gname + " " + name + ": band means = construction");
        check(wd <= 4.0 * k_u, gname + " " + name + ": band medians = construction");
        check(std::fabs(p.theta - th) <= bound, gname + " " + name + ": theta = construction");
        check(p.theta < 0.0, gname + " " + name + ": theta < 0");
    };
    compare(res.hyp_given_alpha, x_h, y_h, fh, "I_hyp|alpha*");
    compare(res.alpha_given_z, x_a, y_a, fa, "I_alpha|z*  ");
    // Profile of I_alpha | z*, printed every few bands.
    std::cout << "  I_alpha|z* profile (band: median z*, mean alpha*):";
    for (std::size_t b = 0; b < B; b += std::max<std::size_t>(1, B / 6))
        std::cout << " " << b << ": " << std::setprecision(4) << res.alpha_given_z.band_median[b]
                  << ", " << res.alpha_given_z.band_mean[b];
    std::cout << std::setprecision(6) << "\n";
}

double g_sqrt(double j) { return std::sqrt(j); }
double g_linear(double j) { return j; }

void run_monotone()
{
    run_monotone_case("alpha = sqrt(N-1-z)", g_sqrt, 200003, 37);
    run_monotone_case("alpha = sqrt(N-1-z)", g_sqrt, 200003, 0);
    // Linear: mean z* = 1 - median alpha* in every band, theta = -1 exactly
    // (both profiles) up to rounding.
    run_monotone_case("alpha = N-1-z (linear)", g_linear, 200003, 37);
}

// =============================================================================
// determinism
// =============================================================================
void run_determinism()
{
    const std::size_t N = 250001;
    rng_t r(31);
    std::vector<float> z(N), a(N);
    for (std::size_t i = 0; i < N; ++i)
    {
        z[i] = static_cast<float>(200.0 + 300.0 * r.u01() * r.u01());
        a[i] = static_cast<float>(0.2 + 1.8 * r.u01());
        if (r.below(100) == 0) z[i] = std::numeric_limits<float>::quiet_NaN();
        if (r.below(100) == 0) a[i] = std::numeric_limits<float>::quiet_NaN();
    }
    for (const hnorm norm : {hnorm::percentile, hnorm::min_max})
    {
        hopts o;
        o.normalisation_choice = norm;
        o.compute_joint_histogram = true;
        o.n_threads = 1;
        const hres r1 = compute_holder_hypsometry(z, a, {}, o);
        const hres r1b = compute_holder_hypsometry(z, a, {}, o);
        o.n_threads = 3;
        const hres r3 = compute_holder_hypsometry(z, a, {}, o);
        o.n_threads = 4;
        const hres r4 = compute_holder_hypsometry(z, a, {}, o);
        const std::string label = holder_hypsometry_normalisation_name(norm);
        std::cout << label << ": n_cells " << r1.n_cells << ", excluded z " << r1.n_excluded_z_invalid
                  << ", alpha " << r1.n_excluded_alpha_invalid << "; fields differing 1 vs 1 (repeat): "
                  << join(diff_results(r1, r1b)) << "; 1 vs 3: " << join(diff_results(r1, r3))
                  << "; 1 vs 4: " << join(diff_results(r1, r4)) << "\n";
        check(r1.valid, label + ": valid");
        check(diff_results(r1, r1b).empty(), label + ": repeat call bitwise identical");
        check(diff_results(r1, r3).empty(), label + ": 1 vs 3 threads bitwise identical");
        check(diff_results(r1, r4).empty(), label + ": 1 vs 4 threads bitwise identical");
    }

    // z + c. z on multiples of 1/1024 with |z| < 4096, c = 1024: z and z + c
    // exact in float (|z + c| * 1024 < 2^24), and z - lo exact in double.
    std::vector<float> zg(N), zc(N), ag(N);
    for (std::size_t i = 0; i < N; ++i)
    {
        const std::int64_t q = static_cast<std::int64_t>(r.below(8000 * 1024)) - 4000 * 1024;
        zg[i] = static_cast<float>(static_cast<double>(q) / 1024.0);
        zc[i] = static_cast<float>(static_cast<double>(q) / 1024.0 + 1024.0);
        ag[i] = static_cast<float>(0.1 + r.u01());
    }
    bool exact = true;
    for (std::size_t i = 0; i < N; ++i)
        exact = exact && (static_cast<double>(zc[i]) - 1024.0 == static_cast<double>(zg[i]));
    check(exact, "precondition: z + 1024 exact in float on every cell");
    {
        hopts o;
        o.normalisation_choice = hnorm::min_max;
        o.compute_joint_histogram = true;
        const hres a0 = compute_holder_hypsometry(zg, ag, {}, o);
        const hres a1 = compute_holder_hypsometry(zc, ag, {}, o);
        const auto d = diff_results(a0, a1, true);
        std::cout << "min_max z + 1024: fields differing (z bounds excluded): " << join(d)
                  << "; z bounds " << num(a0.z_lower_bound) << ", " << num(a0.z_upper_bound)
                  << " -> " << num(a1.z_lower_bound) << ", " << num(a1.z_upper_bound) << "\n";
        check(d.empty(), "min_max: z + c bitwise identical (all but the z bounds)");
        check(a1.z_lower_bound == a0.z_lower_bound + 1024.0 && a1.z_upper_bound == a0.z_upper_bound + 1024.0,
              "min_max: z bounds shift by exactly c");
    }
    {
        // Percentile: lo = v_k + f (v_{k+1} - v_k) rounds differently after the
        // shift (the + c is absorbed into a different rounding): each bound moves
        // by at most ~2 ulp(|z| + c) = 2 * 2^-53 * 2^13 ~ 2e-12 m, i.e. by
        // ~2e-12 / (hi - lo) ~ 3e-16 in z*. Band membership does not change (z*
        // stays monotone in z); I, band means and medians move by that much, the
        // slopes by sum|w_b| times it (~10x). Asserted 1e-12: three orders above.
        hopts o;
        const hres p0 = compute_holder_hypsometry(zg, ag, {}, o);
        const hres p1 = compute_holder_hypsometry(zc, ag, {}, o);
        const double md = max_abs_diff(p0, p1, true);
        std::cout << "percentile z + 1024: max |difference| over bounds, integrals, summaries, band"
                  << " means and medians = " << sci(md) << "; z bounds shift "
                  << sci(p1.z_lower_bound - p0.z_lower_bound - 1024.0) << ", "
                  << sci(p1.z_upper_bound - p0.z_upper_bound - 1024.0) << " from c; fields "
                  << "bitwise different: " << join(diff_results(p0, p1, true)) << "\n";
        check(md <= 1e-12, "percentile: z + c changes results by <= 1e-12");
        check(p0.hyp_given_alpha.band_n_cells == p1.hyp_given_alpha.band_n_cells &&
                  p0.alpha_given_z.n_single_value_bands == p1.alpha_given_z.n_single_value_bands &&
                  p0.hyp_given_alpha.n_single_value_bands == p1.hyp_given_alpha.n_single_value_bands,
              "percentile: z + c leaves band counts and single-value counts unchanged");
        check(std::fabs(p1.z_lower_bound - p0.z_lower_bound - 1024.0) <= 1e-9 &&
                  std::fabs(p1.z_upper_bound - p0.z_upper_bound - 1024.0) <= 1e-9,
              "percentile: z bounds shift by c (to rounding)");
    }
}

// =============================================================================
// ties
// =============================================================================
void run_ties()
{
    // N = 1000, z distinct (a permutation of 0..999), alpha in {0.5, 1, 2}:
    // cells with (37 i mod 1000) < 230 -> 0.5, < 610 -> 1, else 2 (230 / 380 /
    // 390 cells, scattered in cell order). 7 bands: edges floor(1000 b / 7) =
    // 0, 142, 285, 428, 571, 714, 857, 1000, so the value runs [0, 230),
    // [230, 610), [610, 1000) straddle edges 142, 285, 571 and 714.
    const std::size_t N = 1000;
    const std::vector<std::size_t> k = permutation(N, 77);
    std::vector<float> z(N), a(N);
    std::size_t n05 = 0, n1 = 0, n2 = 0;
    for (std::size_t i = 0; i < N; ++i)
    {
        z[i] = static_cast<float>(k[i]);
        const std::size_t q = (37 * i) % 1000;
        a[i] = q < 230 ? 0.5f : (q < 610 ? 1.0f : 2.0f);
        (q < 230 ? n05 : (q < 610 ? n1 : n2))++;
    }
    std::cout << "alpha ties: 0.5 x " << n05 << ", 1 x " << n1 << ", 2 x " << n2 << "\n";
    for (const hnorm norm : {hnorm::min_max, hnorm::percentile})
        for (const int nb : {7, 20})
        {
            hopts o;
            o.normalisation_choice = norm;
            o.n_bands = nb;
            o.n_threads = 1;
            const hres res = compute_holder_hypsometry(z, a, {}, o);
            const std::string label = holder_hypsometry_normalisation_name(norm) + " nb=" +
                                      std::to_string(nb);
            check(res.valid, label + ": valid");
            if (!res.valid) continue;
            const std::vector<double> zs = normalise(to_double(z), res.z_lower_bound, res.z_upper_bound);
            const std::vector<double> as = normalise(to_double(a), res.alpha_lower_bound, res.alpha_upper_bound);
            // Tied cells straddling each edge: the value at sorted position
            // edge - 1 equals that at edge.
            const expected_bands eb = make_expected_bands(as, static_cast<std::size_t>(nb));
            int straddle = 0;
            for (int b = 1; b < nb; ++b)
                if (as[eb.order[eb.start[b] - 1]] == as[eb.order[eb.start[b]]]) ++straddle;
            const int ns = check_profile_against_reference(res.hyp_given_alpha, as, zs, nb, label + " hyp|alpha");
            check_profile_against_reference(res.alpha_given_z, zs, as, nb, label + " alpha|z");
            std::cout << label << ": alpha bounds " << res.alpha_lower_bound << ".."
                      << res.alpha_upper_bound << "; band edges inside a tie run " << straddle << " of "
                      << nb - 1 << "; single-value alpha* bands " << res.hyp_given_alpha.n_single_value_bands
                      << " (reference " << ns << "); single-value z* bands "
                      << res.alpha_given_z.n_single_value_bands << "\n";
            // Determinism across thread counts and calls.
            o.n_threads = 4;
            const hres r4 = compute_holder_hypsometry(z, a, {}, o);
            o.n_threads = 3;
            const hres r3 = compute_holder_hypsometry(z, a, {}, o);
            const hres r3b = compute_holder_hypsometry(z, a, {}, o);
            check(diff_results(res, r4).empty() && diff_results(res, r3).empty() &&
                      diff_results(r3, r3b).empty(),
                  label + ": bitwise identical for 1 / 3 / 4 threads and repeat calls");
        }
    // Hand-checkable: 7 bands under min_max. alpha* = 0 (230 cells), 1/3 (380),
    // 1 (390). Positions: band 0 [0,142) all 0 -> single; band 1 [142,285)
    // spans 0 | 1/3 -> not; band 2 [285,428) all 1/3 -> single; band 3
    // [428,571) all 1/3 -> single; band 4 [571,714) 1/3 | 1 -> not; bands 5, 6
    // all 1 -> single. Five single-value bands.
    {
        hopts o;
        o.normalisation_choice = hnorm::min_max;
        o.n_bands = 7;
        const hres res = compute_holder_hypsometry(z, a, {}, o);
        const std::vector<std::uint8_t> exp{1, 0, 1, 1, 0, 1, 1};
        check(res.hyp_given_alpha.band_single_value == exp, "hand: single-value alpha* bands 1,0,1,1,0,1,1");
        check(res.hyp_given_alpha.n_single_value_bands == 5, "hand: 5 single-value alpha* bands");
        // Band 1 holds the 88 highest-index alpha = 0.5 cells (positions
        // 142..229 of the 230, in cell order) and the 55 lowest-index alpha = 1
        // cells; its median (143 cells, odd) is position 213: alpha* 0.
        check(res.hyp_given_alpha.band_median[1] == 0.0, "hand: band 1 median alpha* = 0");
        // Its mean z* from the cells the rule puts there.
        std::vector<std::size_t> c05, c1;
        for (std::size_t i = 0; i < N; ++i)
        {
            if (a[i] == 0.5f) c05.push_back(i);
            if (a[i] == 1.0f) c1.push_back(i);
        }
        long double s = 0;
        for (std::size_t q = 142; q < 230; ++q) s += k[c05[q]];
        for (std::size_t q = 0; q < 55; ++q) s += k[c1[q]];
        const double expected = static_cast<double>(s / 143.0L / 999.0L);
        std::cout << "hand: band 1 mean z* " << num(res.hyp_given_alpha.band_mean[1]) << " expected "
                  << num(expected) << "\n";
        check(near(res.hyp_given_alpha.band_mean[1], expected, 150 * k_u),
              "hand: band 1 = last 88 alpha=0.5 cells + first 55 alpha=1 cells in cell order");
    }
    // Clamped percentile tails: N = 1000 distinct z, 1st percentile at sorted
    // position 9.99, so the 10 lowest z (positions 0..9) are below it and clamp
    // to z* = 0 and the 10 highest above the 99th (position 989.01) clamp to 1.
    // With 200 bands (5 cells each), z* bands 0, 1 (positions 0..9) and 198,
    // 199 are single-valued: 4; the reference recounts it from the data.
    {
        hopts o;
        o.n_bands = 200;
        const hres res = compute_holder_hypsometry(z, a, {}, o);
        const std::vector<double> zs = normalise(to_double(z), res.z_lower_bound, res.z_upper_bound);
        const std::vector<double> as = normalise(to_double(a), res.alpha_lower_bound, res.alpha_upper_bound);
        std::size_t n0 = 0, n1c = 0;
        for (const double v : zs) { n0 += v == 0.0; n1c += v == 1.0; }
        const int ns = check_profile_against_reference(res.alpha_given_z, zs, as, 200, "clamped tails alpha|z");
        std::cout << "clamped tails: z bounds " << num(res.z_lower_bound) << ", " << num(res.z_upper_bound)
                  << "; cells at z* = 0: " << n0 << ", at 1: " << n1c << "; single-value z* bands "
                  << res.alpha_given_z.n_single_value_bands << " (reference " << ns << ")\n";
        check(n0 == 10 && n1c == 10, "clamped tails: 10 cells at each clamped end");
        check(res.alpha_given_z.n_single_value_bands == 4, "clamped tails: 4 single-value z* bands");
    }
}

// =============================================================================
// include
// =============================================================================
void run_include()
{
    // Distinct values (z: a permutation of 0..N-1; alpha: another, + 0.25, both
    // exact in float), so no tie-break ever fires and compaction must give
    // bitwise the same result.
    const std::size_t N = 50021;
    const std::vector<std::size_t> pz = permutation(N, 1), pa = permutation(N, 2);
    std::vector<float> z(N), a(N);
    for (std::size_t i = 0; i < N; ++i)
    {
        z[i] = static_cast<float>(pz[i]);
        a[i] = static_cast<float>(pa[i]) + 0.25f;
    }
    rng_t r(3);
    std::vector<std::uint8_t> inc(N);
    for (auto& v : inc) v = static_cast<std::uint8_t>(r.below(10) < 6 ? (1 + r.below(3)) : 0);  // non-zero = 1, 2 or 3
    std::vector<float> zc, ac;
    for (std::size_t i = 0; i < N; ++i)
        if (inc[i]) { zc.push_back(z[i]); ac.push_back(a[i]); }
    for (const hnorm norm : {hnorm::percentile, hnorm::min_max})
    {
        hopts o;
        o.normalisation_choice = norm;
        o.compute_joint_histogram = true;
        const hres masked = compute_holder_hypsometry(z, a, inc, o);
        const hres compact = compute_holder_hypsometry(zc, ac, {}, o);
        const auto d = diff_results(masked, compact);
        std::cout << holder_hypsometry_normalisation_name(norm) << ": include keeps " << zc.size()
                  << " of " << N << "; fields differing from the compacted run: " << join(d) << "\n";
        check(d.empty(), holder_hypsometry_normalisation_name(norm) +
                             ": include mask = compacted vectors (bitwise)");
        check(masked.n_cells_considered == static_cast<std::int64_t>(zc.size()),
              "n_cells_considered = included cells");
    }

    // Exclusion counts with NaN / inf, some of them outside the include mask.
    {
        std::vector<float> z2 = z, a2 = a;
        std::int64_t exp_z = 0, exp_a = 0, exp_cons = 0;
        const float qnan = std::numeric_limits<float>::quiet_NaN();
        const float inf = std::numeric_limits<float>::infinity();
        for (std::size_t i = 0; i < N; ++i)
        {
            const std::uint64_t t = r.below(20);
            if (t == 0) z2[i] = qnan;
            else if (t == 1) a2[i] = qnan;
            else if (t == 2) { z2[i] = qnan; a2[i] = qnan; }
            else if (t == 3) z2[i] = inf;
            else if (t == 4) a2[i] = -inf;
            if (!inc[i]) continue;
            ++exp_cons;
            if (!std::isfinite(z2[i])) ++exp_z;
            else if (!std::isfinite(a2[i])) ++exp_a;
        }
        hopts o;
        const hres res = compute_holder_hypsometry(z2, a2, inc, o);
        std::cout << "NaN/inf: considered " << res.n_cells_considered << " (" << exp_cons << "), z invalid "
                  << res.n_excluded_z_invalid << " (" << exp_z << "), alpha invalid "
                  << res.n_excluded_alpha_invalid << " (" << exp_a << "), used " << res.n_cells << "\n";
        check(res.n_cells_considered == exp_cons, "NaN/inf: n_cells_considered");
        check(res.n_excluded_z_invalid == exp_z, "NaN/inf: n_excluded_z_invalid (z NaN or inf, either alpha)");
        check(res.n_excluded_alpha_invalid == exp_a, "NaN/inf: n_excluded_alpha_invalid (z valid, alpha NaN or inf)");
        check(res.n_cells == exp_cons - exp_z - exp_a, "NaN/inf: n_cells = considered - exclusions");
        // Same as running on the valid included cells only.
        std::vector<float> zv, av;
        for (std::size_t i = 0; i < N; ++i)
            if (inc[i] && std::isfinite(z2[i]) && std::isfinite(a2[i])) { zv.push_back(z2[i]); av.push_back(a2[i]); }
        const hres rv = compute_holder_hypsometry(zv, av, {}, o);
        auto d = diff_results(res, rv);
        d.erase(std::remove_if(d.begin(), d.end(), [](const std::string& s) {
                    return s == "n_cells_considered" || s == "n_excluded_z_invalid" ||
                           s == "n_excluded_alpha_invalid";
                }), d.end());
        check(d.empty(), "NaN/inf: result = run on the valid included cells (differs in " + join(d) + ")");

        // Raster overload: invalid by mask 0, by the nodata value, by NaN; must
        // equal the vector form on the same valid cells.
        const int nr = 101, nc = static_cast<int>(N / 101);   // 101 x 495 = 49995 cells
        const std::size_t nn = static_cast<std::size_t>(nr) * nc;
        std::vector<float> zd(z.begin(), z.begin() + nn), ad(a.begin(), a.begin() + nn);
        std::vector<std::uint8_t> zm(nn, 1), am(nn, 1);
        std::vector<float> zvec(nn), avec(nn);
        for (std::size_t i = 0; i < nn; ++i)
        {
            const std::uint64_t t = r.below(25);
            zvec[i] = zd[i];
            avec[i] = ad[i];
            if (t == 0) { zm[i] = 0; zvec[i] = qnan; }                 // masked, value left finite
            else if (t == 1) { zd[i] = -9999.0f; zvec[i] = qnan; }     // nodata value
            else if (t == 2) { zd[i] = qnan; zvec[i] = qnan; }
            else if (t == 3) { am[i] = 0; avec[i] = qnan; }
            else if (t == 4) { ad[i] = -9999.0f; avec[i] = qnan; }
        }
        lsdtt_raster_meta m;
        m.n_rows = nr;
        m.n_cols = nc;
        m.cell_size = 1.0;
        m.no_data_value = -9999.0;
        const lsdtt_raster_cpu zr(std::vector<float>(zd), std::vector<std::uint8_t>(zm), m);
        const lsdtt_raster_cpu ar(std::vector<float>(ad), std::vector<std::uint8_t>(am), m);
        std::vector<std::uint8_t> inc2(inc.begin(), inc.begin() + nn);
        const hres rr = compute_holder_hypsometry(zr, ar, inc2, o);
        const hres rvv = compute_holder_hypsometry(zvec, avec, inc2, o);
        check(diff_results(rr, rvv).empty(),
              "raster overload (mask 0, nodata value, NaN) = vector form with NaN there: differs in " +
                  join(diff_results(rr, rvv)));
        std::cout << "raster: used " << rr.n_cells << ", z invalid " << rr.n_excluded_z_invalid
                  << ", alpha invalid " << rr.n_excluded_alpha_invalid << "\n";
        lsdtt_raster_meta m2 = m;
        m2.n_cols = nc - 1;
        const lsdtt_raster_cpu ar_bad(std::vector<float>(static_cast<std::size_t>(nr) * (nc - 1), 1.0f),
                                      std::vector<std::uint8_t>(static_cast<std::size_t>(nr) * (nc - 1), 1), m2);
        check(throws_with([&] { (void)compute_holder_hypsometry(zr, ar_bad, {}, o); }, "but alpha is"),
              "raster shape mismatch throws");
    }

    // Automatic n_bands.
    {
        const std::vector<std::pair<std::int64_t, int>> cases{
            {0, 0}, {-5, 0}, {1, 1}, {3, 3}, {19, 19}, {20, 20}, {21, 20}, {100, 20},
            {167999, 20}, {168000, 21}, {200000, 25}, {3999999, 499}, {4000000, 500},
            {10000000, 500}, {4194304, 500}};
        bool ok = true;
        for (const auto& c : cases)
        {
            const int got = holder_hypsometry_automatic_n_bands(c.first);
            if (got != c.second)
            {
                ok = false;
                std::cout << "  automatic n_bands(" << c.first << ") = " << got << ", expected " << c.second << "\n";
            }
        }
        check(ok, "automatic n_bands = min(clamp(N / 8000, 20, 500), N)");
        hopts o;
        o.normalisation_choice = hnorm::min_max;
        const hres r5 = compute_holder_hypsometry({1, 2, 3, 4, 5}, {5, 3, 1, 2, 4}, {}, o);
        check(r5.valid && r5.n_bands == 5 && r5.n_bands_automatic, "5 cells: automatic n_bands = 5");
    }

    // Degenerate: invalid, no throw.
    {
        hopts o;
        auto invalid = [&](const std::vector<float>& zz, const std::vector<float>& aa, const hopts& oo,
                           const std::string& frag, const std::string& what) {
            hres res;
            bool threw = false;
            try { res = compute_holder_hypsometry(zz, aa, {}, oo); }
            catch (...) { threw = true; }
            std::cout << what << ": valid " << res.valid << ", message '" << res.message << "'\n";
            check(!threw && !res.valid && res.message.find(frag) != std::string::npos,
                  what + ": valid = false with '" + frag + "', no throw");
        };
        invalid({1, 2}, {1, 2}, o, "fewer than 3 cells with both elevation and alpha (2)", "2 cells");
        invalid({1, k_fnan, 2, 3}, {1, 2, k_fnan, 3}, o, "fewer than 3 cells", "2 valid cells of 4");
        invalid({}, {}, o, "fewer than 3 cells", "empty");
        invalid({5, 5, 5, 5}, {1, 2, 3, 4}, o, "elevation percentile bounds coincide", "constant z (percentile)");
        hopts mm = o;
        mm.normalisation_choice = hnorm::min_max;
        invalid({5, 5, 5, 5}, {1, 2, 3, 4}, mm, "elevation minimum and maximum coincide", "constant z (min_max)");
        invalid({1, 2, 3, 4}, {7, 7, 7, 7}, mm, "alpha minimum and maximum coincide", "constant alpha (min_max)");
        // 99 % of cells on one value: the 1st and 99th percentiles coincide.
        std::vector<float> zz(1000, 10.0f), aa(1000);
        for (std::size_t i = 0; i < 1000; ++i) aa[i] = static_cast<float>(i);
        zz[0] = 0.0f; zz[999] = 20.0f;
        invalid(zz, aa, o, "elevation percentile bounds coincide", "998 of 1000 z equal (percentile)");
        hopts big = mm;
        big.n_bands = 5;
        invalid({1, 2, 3, 4}, {4, 3, 2, 1}, big,
                "holder_hypsometry_n_bands (5) exceeds the number of cells (4)", "n_bands > N");
        big.n_bands = 4;
        const hres ok4 = compute_holder_hypsometry({1, 2, 3, 4}, {4, 3, 2, 1}, {}, big);
        check(ok4.valid && ok4.n_bands == 4, "n_bands == N is valid");
    }

    // Throws.
    {
        const std::vector<float> v{1, 2, 3, 4};
        auto bad = [&](hopts o, const std::string& frag, const std::string& what) {
            std::string msg;
            const bool ok = throws_with([&] { (void)compute_holder_hypsometry(v, v, {}, o); }, frag, &msg);
            std::cout << what << ": '" << msg << "'\n";
            check(ok, what + " throws std::invalid_argument containing '" + frag + "'");
            // validate_holder_hypsometry_options gives the same.
            check(throws_with([&] { validate_holder_hypsometry_options(o); }, frag),
                  what + ": validate_holder_hypsometry_options throws the same");
        };
        hopts o;
        o.min_percentile = 99; o.max_percentile = 1;
        bad(o, "0 <= min < max <= 100 (got 99 and 1)", "min > max");
        o.min_percentile = 1; o.max_percentile = 101;
        bad(o, "(got 1 and 101)", "max > 100");
        o.min_percentile = -1; o.max_percentile = 99;
        bad(o, "(got -1 and 99)", "min < 0");
        o.min_percentile = 50; o.max_percentile = 50;
        bad(o, "(got 50 and 50)", "min == max");
        o.min_percentile = k_nan; o.max_percentile = 99;
        bad(o, "must satisfy 0 <= min < max <= 100", "NaN min");
        // Percentiles are checked under min_max too.
        o.normalisation_choice = hnorm::min_max;
        o.min_percentile = 99; o.max_percentile = 1;
        bad(o, "(got 99 and 1)", "min > max under min_max");
        o = hopts();
        o.n_bands = -1;
        bad(o, "holder_hypsometry_n_bands must be >= 0 (0 = automatic; got -1)", "n_bands -1");
        o = hopts();
        o.joint_histogram_bins = 0;
        bad(o, "joint_histogram_bins must be >= 1 (got 0)", "joint_histogram_bins 0");
        o = hopts();
        o.normalisation_choice = static_cast<hnorm>(7);
        bad(o, "unknown normalisation", "unknown normalisation enum");

        check(throws_with([] { (void)holder_hypsometry_normalisation_from_name("median"); },
                          "holder_hypsometry_normalisation_choice must be percentile or min_max (got 'median')"),
              "normalisation name 'median' throws with the CLI message");
        check(holder_hypsometry_normalisation_from_name("percentile") == hnorm::percentile &&
                  holder_hypsometry_normalisation_from_name("min_max") == hnorm::min_max &&
                  holder_hypsometry_normalisation_name(hnorm::percentile) == "percentile" &&
                  holder_hypsometry_normalisation_name(hnorm::min_max) == "min_max",
              "normalisation names round-trip");
        check(throws_with([&] { (void)compute_holder_hypsometry(v, {1, 2, 3}, {}, hopts()); },
                          "z has 4 values and alpha 3"),
              "z / alpha length mismatch throws");
        check(throws_with([&] { (void)compute_holder_hypsometry(v, v, {1, 1, 1}, hopts()); },
                          "include has 3 entries for 4 cells"),
              "include length mismatch throws");
    }
}

// =============================================================================
// timing (reported, never asserted; not registered)
// =============================================================================
long peak_rss_kb()
{
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_maxrss;
}

int run_timing(const std::vector<std::size_t>& sizes)
{
    for (const std::size_t N : sizes)
    {
        std::vector<float> z(N), a(N);
        rng_t r(1);
        for (std::size_t i = 0; i < N; ++i)
        {
            z[i] = static_cast<float>(100.0 + 900.0 * r.u01());
            a[i] = static_cast<float>(0.2 + 1.6 * r.u01());
        }
        const long base = peak_rss_kb();
        for (const int threads : {1, 4})
        {
            hopts o;
            o.n_threads = threads;
            o.compute_joint_histogram = true;   // as the CLI with every output on
            const auto t0 = std::chrono::steady_clock::now();
            const hres res = compute_holder_hypsometry(z, a, {}, o);
            const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::cout << "timing N=" << N << " threads " << threads << ": " << std::fixed
                      << std::setprecision(3) << s << " s (total_seconds " << res.total_seconds
                      << "), bands " << res.n_bands << std::defaultfloat
                      << "; peak RSS " << peak_rss_kb() / 1024 << " MB, after inputs " << base / 1024
                      << " MB, increment " << (peak_rss_kb() - base) / 1024 << " MB ("
                      << std::setprecision(3) << static_cast<double>(peak_rss_kb() - base) * 1024.0 / N
                      << " B per cell)\n";
        }
    }
    return 0;
}

} // namespace

int main(int argc, char* argv[])
{
    const std::string mode = (argc > 1) ? argv[1] : "";
    try
    {
        if (mode == "moments")            run_moments();
        else if (mode == "bands")         run_bands();
        else if (mode == "histogram2d")   run_histogram2d();
        else if (mode == "identity")      run_identity();
        else if (mode == "basin_stats")   run_basin_stats();
        else if (mode == "cell_list")     run_cell_list();
        else if (mode == "basin_holder")  run_basin_holder();
        else if (mode == "independent")   run_independent();
        else if (mode == "monotone")      run_monotone();
        else if (mode == "determinism")   run_determinism();
        else if (mode == "ties")          run_ties();
        else if (mode == "include")       run_include();
        else if (mode == "timing")
        {
            std::vector<std::size_t> sizes;
            for (int i = 2; i < argc; ++i) sizes.push_back(static_cast<std::size_t>(std::stoll(argv[i])));
            if (sizes.empty()) sizes = {1000000};
            return run_timing(sizes);
        }
        else
        {
            std::cerr << "Usage: lsdtt-test-holder-hypsometry <moments|bands|histogram2d|identity|"
                         "basin_stats|cell_list|basin_holder|independent|monotone|determinism|ties|include|timing [n...]>\n";
            return 2;
        }
    }
    catch (const std::exception& e)
    {
        std::cout << "FAIL: unexpected exception: " << e.what() << "\n";
        ++g_failures;
    }

    std::cout << mode << ": " << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    std::cout << "RESULT: " << (g_failures == 0 ? "PASS" : "FAIL") << "\n";
    return g_failures == 0 ? 0 : 1;
}
