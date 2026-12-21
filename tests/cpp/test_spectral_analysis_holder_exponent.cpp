// test_spectral_analysis_holder_exponent.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Tests for the pointwise Hölder exponent, oscillation estimator
// (src/cpu/lsdtt_holder_exponent_cpu.hpp), plan WP A3.
//
// Every mode except fbm and performance also compares each cell with a
// BRUTE-FORCE reference written here from the definition, independently of the
// code under test: the (2 delta + 1)^2 window max and min of the float DEM,
// non-periodic axes refusing windows that cross the edge, periodic axes taking
// indices modulo n, windows holding nodata refused, O <= floor refused, and the
// least-squares slope of log O against log delta over the usable scales, in
// double. The usable-scale mask must match it EXACTLY; alpha must match it
// within the float-rounding bound below.
//
// TOLERANCES. The code keeps S1 = sum log O and S2 = sum (x_k - xbar) log O as
// float, each addition rounding to float (unit roundoff u = 2^-24), and stores
// alpha as float. With n usable scales, each rounding of S is at most u times a
// partial sum, itself at most T = sum |term|, so
//     |dS1| <= n u sum |log O_k|,   |dS2| <= n u sum |(x_k - xbar) log O_k|
// and, from alpha = (n S2 - sx S1) / (n sxx - sx^2) (sx, sxx over the usable
// centred abscissae; sx = 0 on a full mask),
//     |d alpha| <= (n |dS2| + |sx| |dS1|) / (n sxx - sx^2) + u |alpha| + 1e-12.
// The 1e-12 covers the double-precision log and arithmetic. Where an ANALYTIC
// alpha is compared, the float rounding of the DEM itself adds
//     sum_k |w_k| u (|hi_k| + |lo_k|) / O_k,  w_k = (x_k - xbar_m) / Sxx_m,
// the error of log O_k when O_k is formed from two rounded floats. Fixtures on
// dyadic values at integer coordinates are exact in float, so that term is 0
// for them. No tolerance here is widened beyond these bounds.
//
// Modes (argv[1]):
//   radii          holder_window_radii: the documented default {1,2,3,4,5,7,11,16},
//                  strictly increasing / pinned ends over a sweep, and every
//                  invalid option refused with its message.
//   metres_radii   radii in metres (holder_window_radii_from_metres): metres =
//                  pixel radii x cell size reproduce holder_window_radii over a
//                  sweep and 5 cell sizes; the same metres at 10 and 5 m;
//                  half-away rounding and forcing as worked out; every option
//                  error refused with its message; holder_cell_size_metres
//                  (square pixels only); explicit window_radii_pixels bitwise =
//                  derived radii, and non-derivable radii against brute force.
//   plane          z = a x + b y (incl. b = 0, a = 0, a non-dyadic case): O =
//                  2 delta (|a| + |b|) dx, alpha = 1, r^2 = 1, mask = edge rule.
//   cusp           z = |x - x0|^h, h = 0.3, 0.5, 0.7: alpha = h at x0; at
//                  distance j the closed-form alpha (reported).
//   step           z = H 1(x > x0): alpha = 0 within delta_1; at distance m only
//                  the scales delta >= m + 1 are usable, nodata below 4 of them.
//   step_r2_degenerate
//                  r^2 = 1 at the step's exact constant-O (zero-variance)
//                  fits, where syy is only float rounding noise.
//   parabola_ridge z = x^2: alpha = 2 at the vertex. Ridge z = -y^2 + g x: on the
//                  crest O = 2 g delta dx + (delta dx)^2, alpha equals that
//                  closed-form least-squares slope, lies in (1, 2) and falls
//                  toward 1 as g grows.
//   fbm            fractional Brownian surfaces (FFT synthesis, beta = 2H + 2,
//                  periodic, "pppp"), H = 0.3, 0.5, 0.7, 20 seeds each: mean of
//                  the per-seed median alpha within a band measured from those
//                  seeds. Exit 77 without FFTW.
//   threads        1, 3 and 4 threads bitwise identical (alpha, r^2, mask) with
//                  nodata, under oooo, pppp and popo.
//   nodata         nodata (mask 0, the nodata value, NaN) never enters a usable
//                  window (brute force); nodata in -> nodata out; alpha far from
//                  nodata bitwise unchanged from the run without it.
//   affine         z + c bitwise unchanged (c exact in float), k z (k > 0)
//                  within the float-sum bound.
//   fit_paths      force_general_fit_path vs the precomputed weights: within one
//                  float ulp on full-mask cells, bitwise on the others.
//   edges          the edge rule under oooo, pppp, popo, opop and several radius
//                  sets, windows wider than the grid on periodic axes; nodata
//                  where fewer than min_valid scales; diagnostics counts.
//   performance    REPORTS wall time per scale and in total, 1 and 4 threads,
//                  2000^2 and 3200^2 cells (or the sizes given after the mode).
//                  Never asserts. Exit 77 in a build without NDEBUG.
//
// Usage: lsdtt-test-spectral-analysis-holder-exponent <mode> [sizes...]
// Prints one line per failed check and a final "RESULT: PASS|FAIL".
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_holder_exponent_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_synthetic_surfaces_cpu.hpp"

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

constexpr double k_u = 1.0 / 16777216.0;   // float unit roundoff, 2^-24
constexpr float  k_nodata = -9999.0f;

// -----------------------------------------------------------------------------
// Fixture field. nodata: 0 data, 1 mask 0 (value left finite), 2 the nodata
// value, 3 NaN.
// -----------------------------------------------------------------------------
struct test_field
{
    int n_rows = 0;
    int n_cols = 0;
    double dx = 1.0;
    std::vector<float>        z;
    std::vector<std::uint8_t> nodata;
    std::size_t idx(int r, int c) const { return static_cast<std::size_t>(r) * n_cols + c; }
};

test_field make_empty(int n_rows, int n_cols, double dx)
{
    test_field f;
    f.n_rows = n_rows;
    f.n_cols = n_cols;
    f.dx = dx;
    f.z.assign(static_cast<std::size_t>(n_rows) * n_cols, 0.0f);
    f.nodata.assign(f.z.size(), 0);
    return f;
}

lsdtt_raster_cpu to_raster(const test_field& f)
{
    lsdtt_raster_meta meta;
    meta.n_rows = f.n_rows;
    meta.n_cols = f.n_cols;
    meta.cell_size = f.dx;
    meta.no_data_value = k_nodata;
    meta.set_default_synthetic_georeference();
    std::vector<float> data(f.z);
    std::vector<std::uint8_t> mask(f.z.size(), 1);
    for (std::size_t i = 0; i < data.size(); ++i)
    {
        if (f.nodata[i] == 1) mask[i] = 0;
        else if (f.nodata[i] == 2) data[i] = k_nodata;
        else if (f.nodata[i] == 3) data[i] = std::numeric_limits<float>::quiet_NaN();
    }
    return lsdtt_raster_cpu(std::move(data), std::move(mask), meta);
}

// Random field: plane trend plus uniform noise, both in float, no ties.
test_field make_random(int n_rows, int n_cols, unsigned seed)
{
    test_field f = make_empty(n_rows, n_cols, 1.0);
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> noise(-1.0, 1.0);
    for (int r = 0; r < n_rows; ++r)
        for (int c = 0; c < n_cols; ++c)
            f.z[f.idx(r, c)] = static_cast<float>(0.05 * c - 0.03 * r + noise(rng));
    return f;
}

// -----------------------------------------------------------------------------
// Least squares
// -----------------------------------------------------------------------------
double ls_slope(const std::vector<double>& x, const std::vector<double>& y)
{
    const double n = static_cast<double>(x.size());
    double mx = 0.0, my = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) { mx += x[i]; my += y[i]; }
    mx /= n; my /= n;
    double sxy = 0.0, sxx = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        sxy += (x[i] - mx) * (y[i] - my);
        sxx += (x[i] - mx) * (x[i] - mx);
    }
    return sxy / sxx;
}

// Abscissae centred on the mean of ALL K scales (the code's x').
std::vector<double> centred_abscissae(const std::vector<int>& radii)
{
    std::vector<double> xc(radii.size());
    double m = 0.0;
    for (std::size_t k = 0; k < radii.size(); ++k) m += std::log(static_cast<double>(radii[k]));
    m /= static_cast<double>(radii.size());
    for (std::size_t k = 0; k < radii.size(); ++k) xc[k] = std::log(static_cast<double>(radii[k])) - m;
    return xc;
}

// The float-sum bound of the file header for one cell.
double sum_bound(std::uint16_t mask, const double* lg, const std::vector<double>& xc,
                 double alpha)
{
    const int K = static_cast<int>(xc.size());
    double n = 0.0, sx = 0.0, sxx = 0.0, t1 = 0.0, t2 = 0.0;
    for (int k = 0; k < K; ++k)
    {
        if (!(mask & (1u << k))) continue;
        n += 1.0;
        sx += xc[k];
        sxx += xc[k] * xc[k];
        t1 += std::fabs(lg[k]);
        t2 += std::fabs(xc[k] * lg[k]);
    }
    const double ds1 = n * k_u * t1;
    const double ds2 = n * k_u * t2;
    return (n * ds2 + std::fabs(sx) * ds1) / (n * sxx - sx * sx) +
           k_u * std::fabs(alpha) + 1.0e-12;
}

// Bound on 1 - r^2 for a fit whose exact r^2 is 1 (same rounding model; S3 =
// sum (log O)^2 is a third float sum).
double r2_bound(std::uint16_t mask, const double* lg, const std::vector<double>& xc)
{
    const int K = static_cast<int>(xc.size());
    double n = 0.0, sx = 0.0, sxx = 0.0, s1 = 0.0, s2 = 0.0, t1 = 0.0, t2 = 0.0, t3 = 0.0;
    for (int k = 0; k < K; ++k)
    {
        if (!(mask & (1u << k))) continue;
        n += 1.0;
        sx += xc[k];
        sxx += xc[k] * xc[k];
        s1 += lg[k];
        s2 += xc[k] * lg[k];
        t1 += std::fabs(lg[k]);
        t2 += std::fabs(xc[k] * lg[k]);
        t3 += lg[k] * lg[k];
    }
    const double ds1 = n * k_u * t1, ds2 = n * k_u * t2, ds3 = n * k_u * t3;
    const double sxy  = s2 - sx * s1 / n;
    const double sxxc = sxx - sx * sx / n;
    const double syy  = sxy * sxy / sxxc;   // exact fit: syy = sxy^2 / sxx
    const double dsxy = ds2 + std::fabs(sx) * ds1 / n;
    const double dsyy = ds3 + 2.0 * std::fabs(s1) * ds1 / n;
    return 2.0 * dsxy / std::fabs(sxy) + dsyy / syy + 1.0e-12;
}

// -----------------------------------------------------------------------------
// Brute-force reference
// -----------------------------------------------------------------------------
struct reference
{
    int K = 0;
    std::vector<std::uint16_t> mask;
    std::vector<double> lg;       // n_cells * K, log O where usable
    std::vector<double> rel_in;   // n_cells * K, u (|hi| + |lo|) / O
    std::vector<double> alpha;    // NaN where no fit
};

reference brute_reference(const test_field& f, const std::vector<int>& radii,
                          bool periodic_rows, bool periodic_cols, double o_floor,
                          int min_valid)
{
    reference ref;
    const int K = static_cast<int>(radii.size());
    ref.K = K;
    const std::size_t n = f.z.size();
    ref.mask.assign(n, 0);
    ref.lg.assign(n * K, 0.0);
    ref.rel_in.assign(n * K, 0.0);
    ref.alpha.assign(n, std::numeric_limits<double>::quiet_NaN());
    auto wrap = [](int i, int m) { return ((i % m) + m) % m; };

    for (int r = 0; r < f.n_rows; ++r)
    {
        for (int c = 0; c < f.n_cols; ++c)
        {
            const std::size_t i = f.idx(r, c);
            if (f.nodata[i] != 0) continue;
            std::vector<double> xs, ys;
            for (int k = 0; k < K; ++k)
            {
                const int d = radii[k];
                if (!periodic_rows && (r - d < 0 || r + d > f.n_rows - 1)) continue;
                if (!periodic_cols && (c - d < 0 || c + d > f.n_cols - 1)) continue;
                bool has_nd = false;
                float hi = -std::numeric_limits<float>::infinity();
                float lo =  std::numeric_limits<float>::infinity();
                for (int rr = r - d; rr <= r + d && !has_nd; ++rr)
                {
                    const int r2 = periodic_rows ? wrap(rr, f.n_rows) : rr;
                    for (int cc = c - d; cc <= c + d; ++cc)
                    {
                        const int c2 = periodic_cols ? wrap(cc, f.n_cols) : cc;
                        const std::size_t j = f.idx(r2, c2);
                        if (f.nodata[j] != 0) { has_nd = true; break; }
                        hi = std::max(hi, f.z[j]);
                        lo = std::min(lo, f.z[j]);
                    }
                }
                if (has_nd) continue;
                const double o = static_cast<double>(hi) - static_cast<double>(lo);
                if (!(o > o_floor)) continue;
                ref.mask[i] = static_cast<std::uint16_t>(ref.mask[i] | (1u << k));
                ref.lg[i * K + k] = std::log(o);
                ref.rel_in[i * K + k] =
                    k_u * (std::fabs(static_cast<double>(hi)) + std::fabs(static_cast<double>(lo))) / o;
                xs.push_back(std::log(static_cast<double>(d)));
                ys.push_back(std::log(o));
            }
            if (static_cast<int>(xs.size()) >= min_valid) ref.alpha[i] = ls_slope(xs, ys);
        }
    }
    return ref;
}

// Edge-only expected mask: scale k usable iff its window fits inside every
// non-periodic edge.
std::uint16_t edge_mask(int r, int c, int n_rows, int n_cols, const std::vector<int>& radii,
                        bool periodic_rows, bool periodic_cols)
{
    int d = std::numeric_limits<int>::max();
    if (!periodic_rows) d = std::min(d, std::min(r, n_rows - 1 - r));
    if (!periodic_cols) d = std::min(d, std::min(c, n_cols - 1 - c));
    std::uint16_t m = 0;
    for (std::size_t k = 0; k < radii.size(); ++k)
        if (radii[k] <= d) m = static_cast<std::uint16_t>(m | (1u << k));
    return m;
}

int popcount16(std::uint16_t m)
{
    int n = 0;
    for (; m; m = static_cast<std::uint16_t>(m & (m - 1))) ++n;
    return n;
}

bool is_out_nodata(const lsdtt_raster_cpu& r, std::size_t i)
{
    return r.get_mask()[i] == 0 && r.get_data()[i] == k_nodata;
}

struct compare_stats
{
    double max_diff = 0.0;
    double max_ratio = 0.0;   // max |diff| / bound
    long long n_alpha = 0;
};

// Mask exactly, presence exactly, alpha within sum_bound.
compare_stats compare_with_reference(const lsdtt_holder_exponent_result& res,
                                     const reference& ref,
                                     const std::vector<int>& radii,
                                     const std::string& label)
{
    compare_stats st;
    const std::vector<double> xc = centred_abscissae(radii);
    const std::size_t n = ref.mask.size();
    int reported = 0;
    bool mask_ok = res.usable_scale_mask.size() == n;
    bool presence_ok = true, alpha_ok = true;
    for (std::size_t i = 0; i < n && mask_ok; ++i)
    {
        if (res.usable_scale_mask[i] != ref.mask[i])
        {
            mask_ok = false;
            if (reported++ < 5)
                std::cout << "  " << label << " cell " << i << ": mask "
                          << res.usable_scale_mask[i] << " expected " << ref.mask[i] << "\n";
        }
    }
    for (std::size_t i = 0; i < n; ++i)
    {
        const bool want = !std::isnan(ref.alpha[i]);
        const bool have = !is_out_nodata(res.holder_exponent, i);
        if (want != have)
        {
            presence_ok = false;
            if (reported++ < 10)
                std::cout << "  " << label << " cell " << i << ": alpha present "
                          << have << " expected " << want << "\n";
            continue;
        }
        if (!want) continue;
        ++st.n_alpha;
        const double a = res.holder_exponent.get_data()[i];
        const double bound = sum_bound(ref.mask[i], &ref.lg[i * ref.K], xc, ref.alpha[i]);
        const double diff = std::fabs(a - ref.alpha[i]);
        st.max_diff = std::max(st.max_diff, diff);
        st.max_ratio = std::max(st.max_ratio, diff / bound);
        if (!(diff <= bound))
        {
            alpha_ok = false;
            if (reported++ < 10)
                std::cout << "  " << label << " cell " << i << ": alpha " << a
                          << " reference " << ref.alpha[i] << " |diff| " << diff
                          << " > bound " << bound << "\n";
        }
    }
    check(mask_ok, label + ": usable-scale mask equals the brute-force mask");
    check(presence_ok, label + ": alpha present exactly where the reference has >= min_valid scales");
    check(alpha_ok, label + ": alpha within the float-sum bound of the brute-force slope");
    if (res.fit_r2.get_data().size() == n)
    {
        bool r2_nodata_ok = true;
        for (std::size_t i = 0; i < n; ++i)
            if (is_out_nodata(res.holder_exponent, i) != is_out_nodata(res.fit_r2, i))
                r2_nodata_ok = false;
        check(r2_nodata_ok, label + ": r^2 is nodata exactly where alpha is");
    }
    check(res.diagnostics.n_alpha_cells == st.n_alpha,
          label + ": diagnostics.n_alpha_cells = cells given alpha");
    long long n_full = 0;
    const std::uint16_t full = static_cast<std::uint16_t>((1u << radii.size()) - 1u);
    for (std::size_t i = 0; i < n; ++i)
        if (ref.mask[i] == full && !std::isnan(ref.alpha[i])) ++n_full;
    check(res.diagnostics.n_full_mask_cells == n_full,
          label + ": diagnostics.n_full_mask_cells = cells with every scale usable");
    return st;
}

lsdtt_holder_exponent_options default_opts(const std::string& bc)
{
    lsdtt_holder_exponent_options o;
    o.boundary_conditions = bc;
    o.compute_fit_r2 = true;
    o.return_usable_scale_mask = true;
    o.n_threads = 1;
    return o;
}

bool bc_periodic_rows(const std::string& bc) { return bc[0] == 'p'; }
bool bc_periodic_cols(const std::string& bc) { return bc[1] == 'p'; }

// Runs the code and the reference; returns both.
struct run_pair
{
    lsdtt_holder_exponent_result res;
    reference ref;
    std::vector<int> radii;
};

run_pair run_and_reference(const test_field& f, const lsdtt_holder_exponent_options& o,
                           const std::string& label)
{
    run_pair p;
    p.res = compute_holder_exponent(to_raster(f), o);
    p.radii = holder_window_radii(o.min_window_radius_pixels, o.max_window_radius_pixels,
                                  o.n_window_scales);
    p.ref = brute_reference(f, p.radii, bc_periodic_rows(o.boundary_conditions),
                            bc_periodic_cols(o.boundary_conditions),
                            o.min_oscillation_metres, o.min_valid_scales);
    check(p.res.diagnostics.radii_pixels == p.radii, label + ": diagnostics.radii_pixels");
    compare_with_reference(p.res, p.ref, p.radii, label);
    return p;
}

// Analytic-vs-computed tolerance at one cell: sum bound plus DEM rounding.
double analytic_bound(const reference& ref, std::size_t i, const std::vector<int>& radii,
                      double alpha)
{
    const std::vector<double> xc = centred_abscissae(radii);
    const int K = ref.K;
    std::vector<double> xs;
    for (int k = 0; k < K; ++k)
        if (ref.mask[i] & (1u << k)) xs.push_back(std::log(static_cast<double>(radii[k])));
    double xm = 0.0;
    for (double v : xs) xm += v;
    xm /= static_cast<double>(xs.size());
    double sxx = 0.0;
    for (double v : xs) sxx += (v - xm) * (v - xm);
    double in = 0.0;
    for (int k = 0; k < K; ++k)
        if (ref.mask[i] & (1u << k))
            in += std::fabs((std::log(static_cast<double>(radii[k])) - xm) / sxx) *
                  ref.rel_in[i * K + k];
    return sum_bound(ref.mask[i], &ref.lg[i * K], xc, alpha) + in;
}

std::string fmt(double v, int prec = 9)
{
    std::ostringstream s;
    s << std::setprecision(prec) << v;
    return s.str();
}

// =============================================================================
// radii
// =============================================================================
template <typename F>
void expect_throw(F f, const std::string& substring, const std::string& what)
{
    bool threw = false;
    std::string msg;
    try { f(); }
    catch (const std::invalid_argument& e) { threw = true; msg = e.what(); }
    catch (...) { msg = "(wrong exception type)"; }
    const bool ok = threw && msg.find(substring) != std::string::npos;
    if (!ok) std::cout << "  " << what << ": message was \"" << msg << "\"\n";
    check(ok, what + " throws invalid_argument containing \"" + substring + "\"");
}

void run_radii()
{
    check(holder_window_radii(1, 16, 8) == std::vector<int>({1, 2, 3, 4, 5, 7, 11, 16}),
          "holder_window_radii(1, 16, 8) = {1,2,3,4,5,7,11,16}");
    check(holder_window_radii(1, 16, 16) ==
              std::vector<int>({1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16}),
          "holder_window_radii(1, 16, 16) = 1..16");
    check(holder_window_radii(3, 9, 7) == std::vector<int>({3, 4, 5, 6, 7, 8, 9}),
          "holder_window_radii(3, 9, 7) = 3..9");
    bool sweep_ok = true;
    long long n_combos = 0;
    for (int lo = 1; lo <= 6; ++lo)
        for (int hi = lo + 1; hi <= 80; ++hi)
            for (int K = 2; K <= 16 && K <= hi - lo + 1; ++K)
            {
                ++n_combos;
                const std::vector<int> r = holder_window_radii(lo, hi, K);
                bool ok = static_cast<int>(r.size()) == K && r.front() == lo && r.back() == hi;
                for (int k = 1; k < K; ++k) ok = ok && r[k] > r[k - 1];
                if (!ok && sweep_ok)
                    std::cout << "  radii(" << lo << "," << hi << "," << K << ") bad\n";
                sweep_ok = sweep_ok && ok;
            }
    check(sweep_ok, "holder_window_radii: " + std::to_string(n_combos) +
                    " valid (min, max, K) give K strictly increasing radii from min to max");

    expect_throw([] { (void)holder_window_radii(0, 16, 8); },
                 "holder_min_window_radius_pixels must be >= 1", "min radius 0");
    expect_throw([] { (void)holder_window_radii(1, 40, 17); },
                 "holder_n_window_scales must be between 2 and 16", "K = 17");
    expect_throw([] { (void)holder_window_radii(1, 40, 1); },
                 "holder_n_window_scales must be between 2 and 16", "K = 1");
    expect_throw([] { (void)holder_window_radii(1, 5, 6); },
                 "by at least holder_n_window_scales - 1 (5)", "K > max - min + 1");
    expect_throw([] { (void)holder_window_radii(5, 3, 2); },
                 "holder_max_window_radius_pixels (3) must exceed", "max < min");

    auto opts_with = [](auto edit) {
        lsdtt_holder_exponent_options o;
        edit(o);
        return o;
    };
    const auto o_mv2 = opts_with([](auto& o) { o.min_valid_scales = 2; });
    const auto o_mv9 = opts_with([](auto& o) { o.min_valid_scales = 9; });
    const auto o_neg = opts_with([](auto& o) { o.min_oscillation_metres = -1.0; });
    const auto o_nan = opts_with([](auto& o) {
        o.min_oscillation_metres = std::numeric_limits<double>::quiet_NaN(); });
    const auto o_ns  = opts_with([](auto& o) { o.boundary_conditions = "pooo"; });
    const auto o_ew  = opts_with([](auto& o) { o.boundary_conditions = "ooop"; });
    const auto o_len = opts_with([](auto& o) { o.boundary_conditions = "ooo"; });
    const auto o_code = opts_with([](auto& o) { o.boundary_conditions = "ooxo"; });
    expect_throw([&] { (void)validate_holder_exponent_options(o_mv2); },
                 "holder_min_valid_scales must be between 3 and holder_n_window_scales (8)",
                 "min_valid_scales 2");
    expect_throw([&] { (void)validate_holder_exponent_options(o_mv9); },
                 "holder_min_valid_scales must be between 3 and holder_n_window_scales (8)",
                 "min_valid_scales 9 > K");
    expect_throw([&] { (void)validate_holder_exponent_options(o_neg); },
                 "holder_min_oscillation_metres must be finite and >= 0", "negative floor");
    expect_throw([&] { (void)validate_holder_exponent_options(o_nan); },
                 "holder_min_oscillation_metres must be finite and >= 0", "NaN floor");
    expect_throw([&] { (void)validate_holder_exponent_options(o_ns); },
                 "north and south must both be periodic", "pooo");
    expect_throw([&] { (void)validate_holder_exponent_options(o_ew); },
                 "east and west must both be periodic", "ooop");
    expect_throw([&] { (void)validate_holder_exponent_options(o_len); },
                 "must be four characters", "ooo");
    expect_throw([&] { (void)validate_holder_exponent_options(o_code); },
                 "is not one of o, n, p, b", "ooxo");
    // compute_holder_exponent validates too (it is the routine the bindings call).
    const lsdtt_raster_cpu dem = to_raster(make_random(20, 20, 3));
    expect_throw([&] { (void)compute_holder_exponent(dem, o_mv2); },
                 "holder_min_valid_scales", "compute_holder_exponent, min_valid_scales 2");
    expect_throw([&] { (void)compute_holder_exponent(dem, o_ns); },
                 "north and south", "compute_holder_exponent, pooo");
    // 'n' and 'b' are edges, accepted like 'o'.
    bool nb_ok = true;
    try
    {
        auto o = opts_with([](auto& oo) { oo.boundary_conditions = "nbon"; });
        (void)validate_holder_exponent_options(o);
    }
    catch (...) { nb_ok = false; }
    check(nb_ok, "boundary_conditions nbon (no periodic axis) accepted");
}

// =============================================================================
// metres_radii (decision A10': window radii given in metres)
// =============================================================================
bool same_bits(const std::vector<float>& a, const std::vector<float>& b);   // defined below

void run_metres_radii()
{
    // 1. Metres equal to pixel radii times the cell size give holder_window_radii
    //    exactly, over a sweep of (min, max, K) and several cell sizes (dyadic
    //    and not).
    bool sweep_ok = true;
    long long n_combos = 0;
    for (const double cs : {1.0, 0.5, 2.5, 30.0, 0.3})
        for (int lo = 1; lo <= 5; ++lo)
            for (int hi = lo + 1; hi <= 60; ++hi)
                for (int K = 2; K <= 16 && K <= hi - lo + 1; ++K)
                {
                    ++n_combos;
                    const std::vector<int> px = holder_window_radii(lo, hi, K);
                    const std::vector<int> m =
                        holder_window_radii_from_metres(lo * cs, hi * cs, K, cs);
                    if (m != px && sweep_ok)
                    {
                        std::cout << "  cs " << cs << " (" << lo << "," << hi << "," << K
                                  << "): metres gave";
                        for (int v : m) std::cout << " " << v;
                        std::cout << ", pixels gave";
                        for (int v : px) std::cout << " " << v;
                        std::cout << "\n";
                    }
                    sweep_ok = sweep_ok && (m == px);
                }
    check(sweep_ok, "holder_window_radii_from_metres(lo cs, hi cs, K, cs) = holder_window_radii(lo, hi, K) over " +
                        std::to_string(n_combos) + " combinations and 5 cell sizes");
    check(holder_window_radii_from_metres(30.0, 480.0, 8, 30.0) ==
              std::vector<int>({1, 2, 3, 4, 5, 7, 11, 16}),
          "30 to 480 m at 30 m = the pixel defaults {1,2,3,4,5,7,11,16}");

    // 2. The same metres at two resolutions: the radii in metres stay near the
    //    same physical scales. 10 to 160 m: {1..16} px at 10 m, {2..32} px at 5 m;
    //    pixels x cell size within half a cell of the geometric sequence except
    //    where forced apart.
    const std::vector<int> r10 = holder_window_radii_from_metres(10.0, 160.0, 8, 10.0);
    const std::vector<int> r5  = holder_window_radii_from_metres(10.0, 160.0, 8, 5.0);
    check(r10 == std::vector<int>({1, 2, 3, 4, 5, 7, 11, 16}), "10-160 m at 10 m = {1,2,3,4,5,7,11,16}");
    {
        // At 5 m: round(2 x 16^(k/7)) = round(2, 2.97, 4.42, 6.56, 9.75, 14.49, 21.53, 32)
        // = 2, 3, 4, 7, 10, 14, 22, 32 (no forcing needed).
        std::vector<int> expect;
        for (int k = 0; k < 8; ++k)
            expect.push_back(static_cast<int>(std::lround(10.0 * std::pow(16.0, k / 7.0) / 5.0)));
        check(r5 == expect, "10-160 m at 5 m = round(10 x 16^(k/7) / 5)");
        check(r5 == std::vector<int>({2, 3, 4, 7, 10, 14, 22, 32}), "10-160 m at 5 m = {2,3,4,7,10,14,22,32}");
        bool half_cell = true;
        for (int k = 0; k < 8; ++k)
            half_cell = half_cell &&
                std::fabs(r5[k] * 5.0 - 10.0 * std::pow(16.0, k / 7.0)) <= 2.5 + 1e-9;
        check(half_cell, "10-160 m at 5 m: every radius within half a cell of the metre scale");
    }

    // 3. Rounding is half away from zero (std::lround): 15 m at 30 m = 0.5 px -> 1.
    {
        const std::vector<int> r = holder_window_radii_from_metres(15.0, 480.0, 8, 30.0);
        check(r.front() == 1 && r.back() == 16, "15-480 m at 30 m: 0.5 px rounds to 1, 16 px at the top");
        bool inc = true;
        for (std::size_t k = 1; k < r.size(); ++k) inc = inc && r[k] > r[k - 1];
        check(inc && r.size() == 8, "15-480 m at 30 m: 8 strictly increasing radii");
    }
    // Forcing: 30 to 300 m at 30 m with 8 scales: 1..10 rounded {1,1,2,3,4,5,7,10}
    // forced to {1,2,3,4,5,6,7,10}? Worked out: ratio 10^(1/7);
    // round(10^(k/7)) = 1,1,2,3,4,5,7,10 -> forced 1,2,3,4,5,6,7,10.
    {
        std::vector<int> raw;
        for (int k = 0; k < 8; ++k) raw.push_back(static_cast<int>(std::lround(std::pow(10.0, k / 7.0))));
        check(raw == std::vector<int>({1, 1, 2, 3, 4, 5, 7, 10}), "raw rounding of 10^(k/7) as worked out");
        check(holder_window_radii_from_metres(30.0, 300.0, 8, 30.0) ==
                  std::vector<int>({1, 2, 3, 4, 5, 6, 7, 10}),
              "30-300 m at 30 m: forced strictly increasing = {1,2,3,4,5,6,7,10}");
    }

    // 4. The option checks.
    check(!validate_holder_window_radius_metres_options(1, 16, 8, 0.0, 0.0),
          "both metres 0: unset (false)");
    check(validate_holder_window_radius_metres_options(1, 16, 8, 30.0, 480.0),
          "both metres set: true");
    check(!validate_holder_window_radius_metres_options(3, 40, 8, 0.0, 0.0),
          "both metres 0 with non-default pixel radii: unset, no throw");
    const double nan = std::numeric_limits<double>::quiet_NaN();
    expect_throw([] { (void)validate_holder_window_radius_metres_options(1, 16, 8, 30.0, 0.0); },
                 "must be set together", "only min set");
    expect_throw([] { (void)validate_holder_window_radius_metres_options(1, 16, 8, 0.0, 480.0); },
                 "must be set together", "only max set");
    expect_throw([] { (void)validate_holder_window_radius_metres_options(1, 16, 8, -30.0, 480.0); },
                 "must be finite and > 0 (got -30 and 480)", "negative min");
    expect_throw([&] { (void)validate_holder_window_radius_metres_options(1, 16, 8, 30.0, nan); },
                 "must be finite and > 0", "NaN max");
    expect_throw([] { (void)validate_holder_window_radius_metres_options(1, 16, 8, 480.0, 30.0); },
                 "holder_min_window_radius_metres (480) must be less than holder_max_window_radius_metres (30)",
                 "min > max");
    expect_throw([] { (void)validate_holder_window_radius_metres_options(1, 16, 8, 30.0, 30.0); },
                 "must be less than", "min = max");
    expect_throw([] { (void)validate_holder_window_radius_metres_options(2, 16, 8, 30.0, 480.0); },
                 "must stay at their defaults (1 and 16)", "pixel min away from default");
    expect_throw([] { (void)validate_holder_window_radius_metres_options(1, 20, 8, 30.0, 480.0); },
                 "(got 1 and 20)", "pixel max away from default");
    expect_throw([] { (void)validate_holder_window_radius_metres_options(1, 16, 17, 30.0, 480.0); },
                 "holder_n_window_scales must be between 2 and 16 (got 17)", "K = 17");
    expect_throw([] { (void)holder_window_radii_from_metres(0.0, 0.0, 8, 30.0); },
                 "are not set (both 0)", "from_metres with both unset");
    expect_throw([] { (void)holder_window_radii_from_metres(30.0, 480.0, 8, 0.0); },
                 "need a cell size that is finite and > 0 (got 0)", "cell size 0");
    expect_throw([&] { (void)holder_window_radii_from_metres(30.0, 480.0, 8, nan); },
                 "need a cell size that is finite and > 0", "cell size NaN");
    expect_throw([] { (void)holder_window_radii_from_metres(14.9, 480.0, 8, 30.0); },
                 "the smallest radius must be at least 1 pixel", "min rounds to 0 px");
    expect_throw([] { (void)holder_window_radii_from_metres(30.0, 150.0, 8, 30.0); },
                 "at cell size 30 m the radii round to 1 to 5 pixels, too few for holder_n_window_scales (8) distinct radii",
                 "1..5 px for 8 scales");
    expect_throw([] { (void)holder_window_radii_from_metres(1.0, 1.0e12, 8, 1.0); },
                 "is more than 1e9 pixels", "radius beyond int range");
    // Boundary: exactly K distinct pixels is allowed (1..8 for 8 scales).
    check(holder_window_radii_from_metres(30.0, 240.0, 8, 30.0) ==
              std::vector<int>({1, 2, 3, 4, 5, 6, 7, 8}),
          "30-240 m at 30 m, 8 scales: exactly 1..8");

    // 5. holder_cell_size_metres: |dx|, square pixels only.
    {
        lsdtt_raster_meta m;
        m.n_rows = 4; m.n_cols = 4; m.cell_size = 30.0;
        check(holder_cell_size_metres(m) == 30.0, "cell size 30 (cell_size_y unset)");
        m.cell_size_y = 30.0 * (1.0 + 0.5e-4);
        check(holder_cell_size_metres(m) == 30.0, "dy within 1e-4 relative: accepted, returns dx");
        m.cell_size_y = 30.0 * (1.0 + 2.0e-4);
        expect_throw([&] { (void)holder_cell_size_metres(m); }, "need square pixels", "dy 2e-4 off");
        m.cell_size_y = 0.0;
        m.cell_size = -30.0;
        check(holder_cell_size_metres(m) == 30.0, "negative cell size: |dx|");
        m.cell_size = 0.0;
        expect_throw([&] { (void)holder_cell_size_metres(m); }, "finite and > 0", "cell size 0");
    }

    // 6. Explicit window_radii_pixels in compute_holder_exponent.
    const test_field f = make_random(61, 57, 21);
    const lsdtt_raster_cpu dem = to_raster(f);
    {
        // Explicit = the derived defaults: bitwise identical output.
        lsdtt_holder_exponent_options o = default_opts("oooo");
        const lsdtt_holder_exponent_result r_def = compute_holder_exponent(dem, o);
        o.window_radii_pixels = holder_window_radii(1, 16, 8);
        o.min_window_radius_pixels = 4;   // ignored when explicit radii are given
        o.max_window_radius_pixels = 9;
        const lsdtt_holder_exponent_result r_exp = compute_holder_exponent(dem, o);
        check(r_exp.diagnostics.radii_pixels == holder_window_radii(1, 16, 8),
              "explicit radii reported in diagnostics; pixel min/max ignored");
        check(same_bits(r_def.holder_exponent.get_data(), r_exp.holder_exponent.get_data()) &&
                  r_def.holder_exponent.get_mask() == r_exp.holder_exponent.get_mask() &&
                  same_bits(r_def.fit_r2.get_data(), r_exp.fit_r2.get_data()) &&
                  r_def.usable_scale_mask == r_exp.usable_scale_mask,
              "explicit radii = derived defaults: alpha, r^2 and scale mask bitwise identical");
    }
    {
        // Explicit radii that holder_window_radii cannot produce: against the
        // brute-force reference (which takes the radii directly).
        const std::vector<int> radii{2, 3, 5, 8, 13};
        lsdtt_holder_exponent_options o = default_opts("oooo");
        o.n_window_scales = 5;
        o.min_valid_scales = 3;
        o.window_radii_pixels = radii;
        const lsdtt_holder_exponent_result res = compute_holder_exponent(dem, o);
        check(res.diagnostics.radii_pixels == radii, "explicit {2,3,5,8,13}: diagnostics");
        const reference ref = brute_reference(f, radii, false, false, o.min_oscillation_metres,
                                              o.min_valid_scales);
        compare_with_reference(res, ref, radii, "explicit radii {2,3,5,8,13}");
    }
    {
        lsdtt_holder_exponent_options o;
        o.window_radii_pixels = {1, 2, 3};
        expect_throw([&] { (void)validate_holder_exponent_options(o); },
                     "3 radii given for holder_n_window_scales (8)", "explicit radii: wrong count");
        o.n_window_scales = 3;
        o.min_valid_scales = 3;
        o.window_radii_pixels = {0, 2, 3};
        expect_throw([&] { (void)validate_holder_exponent_options(o); },
                     "must be >= 1 pixel (got 0)", "explicit radii: 0");
        o.window_radii_pixels = {1, 3, 3};
        expect_throw([&] { (void)validate_holder_exponent_options(o); },
                     "strictly increasing (got 3 then 3)", "explicit radii: repeat");
        o.n_window_scales = 17;
        o.window_radii_pixels.assign(17, 1);
        expect_throw([&] { (void)validate_holder_exponent_options(o); },
                     "holder_n_window_scales must be between 2 and 16 (got 17)", "explicit radii: K 17");
    }
}

// =============================================================================
// plane
// =============================================================================
void run_plane()
{
    struct plane_case { double a, b, dx; int n_rows, n_cols; };
    const std::vector<plane_case> cases = {
        {0.25, 0.5, 2.0, 48, 48},
        {-0.375, 0.125, 1.0, 48, 40},
        {0.5, 0.0, 1.0, 40, 48},      // b = 0
        {0.0, -0.75, 4.0, 40, 40},    // a = 0
        {0.3, -0.7, 10.0, 48, 48},    // not exact in float: DEM-rounding term > 0
    };
    for (const plane_case& pc : cases)
    {
        test_field f = make_empty(pc.n_rows, pc.n_cols, pc.dx);
        for (int r = 0; r < f.n_rows; ++r)
            for (int c = 0; c < f.n_cols; ++c)
                f.z[f.idx(r, c)] = static_cast<float>(pc.a * c * pc.dx + pc.b * r * pc.dx);
        const std::string label = "plane a=" + fmt(pc.a) + " b=" + fmt(pc.b) + " dx=" + fmt(pc.dx);
        const lsdtt_holder_exponent_options o = default_opts("oooo");
        run_pair p = run_and_reference(f, o, label);

        bool edge_ok = true, alpha_ok = true, r2_ok = true, o_ok = true;
        double amin = 1e9, amax = -1e9, r2min = 2.0, max_dev = 0.0, max_bound = 0.0;
        long long n_alpha = 0, n_expected = 0;
        for (int r = 0; r < f.n_rows; ++r)
            for (int c = 0; c < f.n_cols; ++c)
            {
                const std::size_t i = f.idx(r, c);
                const std::uint16_t em = edge_mask(r, c, f.n_rows, f.n_cols, p.radii, false, false);
                if (p.res.usable_scale_mask[i] != em) edge_ok = false;
                if (popcount16(em) >= o.min_valid_scales) ++n_expected;
                // The reference O is the analytic 2 delta (|a| + |b|) dx up to DEM rounding.
                for (int k = 0; k < p.ref.K; ++k)
                    if (em & (1u << k))
                    {
                        const double oa = 2.0 * p.radii[k] * (std::fabs(pc.a) + std::fabs(pc.b)) * pc.dx;
                        const double ol = std::exp(p.ref.lg[i * p.ref.K + k]);
                        if (std::fabs(ol - oa) > oa * 4.0 * p.ref.rel_in[i * p.ref.K + k] + 1e-12)
                            o_ok = false;
                    }
                if (is_out_nodata(p.res.holder_exponent, i)) continue;
                ++n_alpha;
                const double a = p.res.holder_exponent.get_data()[i];
                const double bound = analytic_bound(p.ref, i, p.radii, 1.0);
                amin = std::min(amin, a);
                amax = std::max(amax, a);
                max_dev = std::max(max_dev, std::fabs(a - 1.0));
                max_bound = std::max(max_bound, bound);
                if (!(std::fabs(a - 1.0) <= bound))
                {
                    if (alpha_ok)
                        std::cout << "  " << label << " (" << r << "," << c << ") alpha " << a
                                  << " |alpha-1| > " << bound << "\n";
                    alpha_ok = false;
                }
                const double r2 = p.res.fit_r2.get_data()[i];
                r2min = std::min(r2min, r2);
                const double rb = r2_bound(p.ref.mask[i], &p.ref.lg[i * p.ref.K],
                                           centred_abscissae(p.radii));
                if (!(1.0 - r2 <= rb && r2 <= 1.0)) r2_ok = false;
            }
        check(o_ok, label + ": brute-force O = 2 delta (|a|+|b|) dx");
        check(edge_ok, label + ": mask = scales with delta <= distance to the nearest edge");
        check(n_alpha == n_expected, label + ": alpha at every cell with >= 4 scales inside the grid");
        check(alpha_ok, label + ": alpha = 1 within the float bound");
        check(r2_ok, label + ": r^2 = 1 within the float bound");
        std::cout << "  " << label << ": " << n_alpha << " cells, alpha min "
                  << fmt(amin, 10) << " max " << fmt(amax, 10) << " max|alpha-1| "
                  << fmt(max_dev, 3) << " (largest bound " << fmt(max_bound, 3)
                  << "), min r^2 " << fmt(r2min, 10) << "\n";
    }

    // holder_min_oscillation_metres: on z = 0.5 x (dx = 1) O_k = delta_k exactly,
    // so a floor of 4 m makes delta = 1..4 unusable everywhere (O <= floor) and
    // leaves {5, 7, 11, 16}: 4 scales, so alpha (= 1) only where all of them fit
    // inside the edges (distance >= 16), nodata elsewhere.
    {
        test_field f = make_empty(40, 48, 1.0);
        for (int r = 0; r < f.n_rows; ++r)
            for (int c = 0; c < f.n_cols; ++c)
                f.z[f.idx(r, c)] = static_cast<float>(0.5 * c);
        lsdtt_holder_exponent_options o = default_opts("oooo");
        o.min_oscillation_metres = 4.0;
        run_pair p = run_and_reference(f, o, "plane floor 4 m");
        bool mask_ok = true, alpha_ok = true;
        long long n_alpha = 0;
        for (int r = 0; r < f.n_rows; ++r)
            for (int c = 0; c < f.n_cols; ++c)
            {
                const std::size_t i = f.idx(r, c);
                const std::uint16_t want = static_cast<std::uint16_t>(
                    edge_mask(r, c, f.n_rows, f.n_cols, p.radii, false, false) & 0xF0);
                if (p.res.usable_scale_mask[i] != want) mask_ok = false;
                const bool has = !is_out_nodata(p.res.holder_exponent, i);
                if (has != (want == 0xF0)) alpha_ok = false;
                if (has)
                {
                    ++n_alpha;
                    const double a = p.res.holder_exponent.get_data()[i];
                    if (!(std::fabs(a - 1.0) <= analytic_bound(p.ref, i, p.radii, 1.0))) alpha_ok = false;
                }
            }
        check(mask_ok, "plane floor 4 m: scales with O = delta <= 4 unusable, the rest by the edge rule");
        check(alpha_ok && n_alpha == (40 - 32) * (48 - 32),
              "plane floor 4 m: alpha = 1 at exactly the " + std::to_string(n_alpha) +
                  " cells where all four remaining scales fit");
    }
}

// =============================================================================
// cusp
// =============================================================================
// Closed-form oscillation of |x - x0|^h at distance j cells from the cusp, with
// window half-width delta (cells), cell size dx.
double cusp_o(int j, int delta, double h, double dx)
{
    const double far = std::pow((j + delta) * dx, h);
    if (delta >= j) return far;
    return far - std::pow((j - delta) * dx, h);
}

void run_cusp()
{
    const int n_rows = 8, n_cols = 129, c0 = 64;
    const double dx = 2.5;
    for (double h : {0.3, 0.5, 0.7})
    {
        test_field f = make_empty(n_rows, n_cols, dx);
        for (int r = 0; r < n_rows; ++r)
            for (int c = 0; c < n_cols; ++c)
                f.z[f.idx(r, c)] = static_cast<float>(std::pow(std::abs(c - c0) * dx, h));
        const std::string label = "cusp h=" + fmt(h);
        // N/S periodic: z is constant along columns, so every row is interior.
        const lsdtt_holder_exponent_options o = default_opts("popo");
        run_pair p = run_and_reference(f, o, label);
        std::vector<double> xs;
        for (int d : p.radii) xs.push_back(std::log(static_cast<double>(d)));

        std::cout << "  " << label << ":";
        bool ok = true, r2_ok = true;
        for (int j : {0, 1, 2, 4, 8, 16, 32})
        {
            std::vector<double> ys;
            for (int d : p.radii) ys.push_back(std::log(cusp_o(j, d, h, dx)));
            const double expected = ls_slope(xs, ys);
            for (int side : {1, -1})
            {
                if (j == 0 && side < 0) continue;
                for (int r = 0; r < n_rows; ++r)
                {
                    const std::size_t i = f.idx(r, c0 + side * j);
                    const double a = p.res.holder_exponent.get_data()[i];
                    const double bound = analytic_bound(p.ref, i, p.radii, expected);
                    if (is_out_nodata(p.res.holder_exponent, i) ||
                        !(std::fabs(a - expected) <= bound))
                    {
                        if (ok)
                            std::cout << "\n  FAIL detail j=" << side * j << " row " << r
                                      << " alpha " << a << " expected " << expected
                                      << " bound " << bound << "\n";
                        ok = false;
                    }
                    if (j == 0)
                    {
                        const double rb = r2_bound(p.ref.mask[i], &p.ref.lg[i * p.ref.K],
                                                   centred_abscissae(p.radii));
                        if (!(1.0 - p.res.fit_r2.get_data()[i] <= rb)) r2_ok = false;
                    }
                }
            }
            const double a0 = p.res.holder_exponent.get_data()[f.idx(0, c0 + j)];
            std::cout << " j=" << j << ": " << fmt(a0, 8) << " (closed form "
                      << fmt(expected, 8) << ")";
            if (j == 0)
                check(expected == h || std::fabs(expected - h) < 1e-12,
                      label + ": closed form at x0 is h");
        }
        std::cout << "\n";
        check(ok, label + ": alpha at x0 = h and at distance j = the closed-form slope, within the float bound");
        check(r2_ok, label + ": r^2 = 1 at x0 within the float bound");
    }
}

// =============================================================================
// step
// =============================================================================
void run_step()
{
    const int n_rows = 8, n_cols = 65, c0 = 32;
    const float H = 10.0f;
    test_field f = make_empty(n_rows, n_cols, 1.0);
    for (int r = 0; r < n_rows; ++r)
        for (int c = 0; c < n_cols; ++c)
            f.z[f.idx(r, c)] = (c > c0) ? H : 0.0f;
    const lsdtt_holder_exponent_options o = default_opts("popo");
    run_pair p = run_and_reference(f, o, "step");

    bool mask_ok = true, alpha_ok = true, nodata_ok = true;
    double max_abs = 0.0;
    std::cout << "  step H=10, alpha (usable scales, r^2) by distance m from the step:\n";
    for (int c = 0; c < n_cols; ++c)
    {
        // m = cells between this one and the nearest cell across the step.
        const int m = (c <= c0) ? (c0 - c) : (c - c0 - 1);
        const int de = std::min(c, n_cols - 1 - c);
        std::uint16_t want = 0;
        for (int k = 0; k < p.ref.K; ++k)
            if (p.radii[k] >= m + 1 && p.radii[k] <= de) want = static_cast<std::uint16_t>(want | (1u << k));
        for (int r = 0; r < n_rows; ++r)
        {
            const std::size_t i = f.idx(r, c);
            if (p.res.usable_scale_mask[i] != want) mask_ok = false;
            const bool has = !is_out_nodata(p.res.holder_exponent, i);
            if (popcount16(want) < o.min_valid_scales)
            {
                if (has) nodata_ok = false;
                continue;
            }
            if (!has) { nodata_ok = false; continue; }
            const double a = p.res.holder_exponent.get_data()[i];
            const double bound = analytic_bound(p.ref, i, p.radii, 0.0);
            max_abs = std::max(max_abs, std::fabs(a));
            if (!(std::fabs(a) <= bound))
            {
                if (alpha_ok)
                    std::cout << "  step c=" << c << " alpha " << a << " bound " << bound << "\n";
                alpha_ok = false;
            }
        }
        if (c >= c0 - 6 && c <= c0 + 7)
        {
            const std::size_t i = f.idx(0, c);
            std::cout << "    c=" << c << " m=" << m << ": "
                      << (is_out_nodata(p.res.holder_exponent, i)
                              ? std::string("nodata")
                              : fmt(p.res.holder_exponent.get_data()[i], 6))
                      << " (" << popcount16(p.res.usable_scale_mask[i]) << " scales, r^2 "
                      << (is_out_nodata(p.res.fit_r2, i) ? std::string("nodata")
                                                          : fmt(p.res.fit_r2.get_data()[i], 6))
                      << ")\n";
        }
    }
    check(mask_ok, "step: usable scales are exactly delta >= m + 1 (and inside the E/W edges)");
    check(alpha_ok, "step: alpha = 0 within the float bound wherever >= 4 scales are usable");
    check(nodata_ok, "step: nodata exactly where fewer than 4 scales are usable");
    std::cout << "  step: max |alpha| = " << fmt(max_abs, 3) << "\n";
}

// =============================================================================
// parabola and ridge
// =============================================================================
void run_parabola_ridge()
{
    // --- Parabola z = (x - x0)^2, 1-D, dx = 1 (integers: exact in float).
    {
        const int n_rows = 8, n_cols = 129, c0 = 64;
        test_field f = make_empty(n_rows, n_cols, 1.0);
        for (int r = 0; r < n_rows; ++r)
            for (int c = 0; c < n_cols; ++c)
                f.z[f.idx(r, c)] = static_cast<float>((c - c0) * (c - c0));
        const lsdtt_holder_exponent_options o = default_opts("popo");
        run_pair p = run_and_reference(f, o, "parabola");
        std::vector<double> xs;
        for (int d : p.radii) xs.push_back(std::log(static_cast<double>(d)));
        bool ok = true;
        std::cout << "  parabola z = x^2:";
        for (int j : {0, 1, 2, 4, 8, 16, 32})
        {
            // delta >= j: O = (j + delta)^2; delta < j: (j+delta)^2 - (j-delta)^2 = 4 j delta.
            std::vector<double> ys;
            for (int d : p.radii)
                ys.push_back(std::log(d >= j ? double(j + d) * (j + d) : 4.0 * j * d));
            const double expected = ls_slope(xs, ys);
            for (int r = 0; r < n_rows; ++r)
            {
                const std::size_t i = f.idx(r, c0 + j);
                const double a = p.res.holder_exponent.get_data()[i];
                if (!(std::fabs(a - expected) <= analytic_bound(p.ref, i, p.radii, expected)))
                    ok = false;
            }
            std::cout << " j=" << j << ": " << fmt(p.res.holder_exponent.get_data()[f.idx(0, c0 + j)], 8)
                      << " (closed form " << fmt(expected, 8) << ")";
            if (j == 0) check(std::fabs(expected - 2.0) < 1e-12, "parabola: closed form at the vertex is 2");
        }
        std::cout << "\n";
        check(ok, "parabola: alpha = 2 at the vertex and the closed form at distance j, within the float bound");
    }

    // --- Ridge z = -y^2 + g x on a 41 x 41 grid, crest on row 20.
    for (double dx : {1.0, 0.5})
    {
        double previous = 3.0;
        bool monotone = true;
        std::cout << "  ridge z = -y^2 + g x, dx = " << dx << ", alpha on the crest:\n";
        for (double g : {0.0, 1.0 / 16.0, 0.5, 4.0, 32.0})
        {
            const int n = 41, r0 = 20;
            test_field f = make_empty(n, n, dx);
            for (int r = 0; r < n; ++r)
                for (int c = 0; c < n; ++c)
                {
                    const double y = (r - r0) * dx;
                    f.z[f.idx(r, c)] = static_cast<float>(-y * y + g * c * dx);
                }
            const std::string label = "ridge g=" + fmt(g) + " dx=" + fmt(dx);
            const lsdtt_holder_exponent_options o = default_opts("oooo");
            run_pair p = run_and_reference(f, o, label);
            std::vector<double> xs, ys;
            for (int d : p.radii)
            {
                xs.push_back(std::log(static_cast<double>(d)));
                ys.push_back(std::log(2.0 * g * d * dx + (d * dx) * (d * dx)));
            }
            const double expected = ls_slope(xs, ys);
            bool ok = true;
            double a_mid = 0.0;
            for (int c = 16; c <= n - 17; ++c)
            {
                const std::size_t i = f.idx(r0, c);
                const double a = p.res.holder_exponent.get_data()[i];
                if (is_out_nodata(p.res.holder_exponent, i) ||
                    !(std::fabs(a - expected) <= analytic_bound(p.ref, i, p.radii, expected)))
                    ok = false;
                a_mid = a;
            }
            check(ok, label + ": crest alpha = least-squares slope of log(2 g delta dx + (delta dx)^2), within the float bound");
            std::cout << "    g=" << std::setw(7) << g << ": alpha " << fmt(a_mid, 8)
                      << " (closed form " << fmt(expected, 8) << ")\n";
            if (g == 0.0)
                check(std::fabs(expected - 2.0) < 1e-12, label + ": g = 0 is a crest flat along it, alpha 2");
            else
                check(expected > 1.0 && expected < 2.0, label + ": 1 < alpha < 2");
            if (!(expected < previous)) monotone = false;
            previous = expected;
        }
        check(monotone, "ridge dx=" + fmt(dx) + ": crest alpha decreases toward 1 as g grows");
    }
}

// =============================================================================
// fbm
// =============================================================================
int run_fbm()
{
#ifndef LSDTT_HAS_FFTW
    std::cout << "fbm: built without FFTW; skipping\n";
    return 77;
#else
    const int n = 256, n_seeds = 20;
    // MEASURED on 2026-12-04 (Release, this driver, seeds 1..20, 256^2, pppp,
    // default radii {1,...,16}, every cell): the mean over seeds of the
    // per-seed median alpha, and its standard error (seed-to-seed sd / sqrt 20).
    //
    //   H     mean median   sd       SE        bias (mean - H)   variogram H
    //   0.3   0.547504      0.0109   0.002437  +0.247504         0.4031
    //   0.5   0.657527      0.01618  0.003617  +0.157527         0.5507
    //   0.7   0.767644      0.02145  0.004797  +0.067644         0.6993
    //
    // The estimator is biased UPWARD, most at small H. The variogram column
    // (report only, same surfaces, lags = the window radii) shows part of it is
    // the generator: at H = 0.3 the synthesised surface itself scales as
    // H ~ 0.40 over 1-16 pixels (the spectrum is cut at the grid Nyquist), at
    // H = 0.7 it is on target and the oscillation estimator alone is +0.07 high.
    // The bias is RECORDED, not hidden: the band is centred on H + measured
    // bias, half-width 4 measured standard errors,
    //     |mean median - H - measured bias| <= 4 SE,
    // so a change of more than ~0.01-0.02 in the mean median alpha fails. The
    // ordering of the three means is also asserted.
    struct fbm_band { double H, measured_bias, measured_se; };
    const std::vector<fbm_band> bands = {
        {0.3, 0.247504, 0.002437},
        {0.5, 0.157527, 0.003617},
        {0.7, 0.067644, 0.004797},
    };
    double previous_mean = -1.0;
    for (const fbm_band& b : bands)
    {
        const double beta = 2.0 * b.H + 2.0;
        std::vector<double> medians;
        double hv_sum = 0.0;
        for (int seed = 1; seed <= n_seeds; ++seed)
        {
            const lsdtt_raster_cpu dem =
                generate_power_law_fractal_surface_fft(n, n, 1.0, seed, beta, 0.0, 1.0, 0);
            // REPORT ONLY: H from the variogram of the same surface, gamma(L) ~
            // L^(2H), lags L = the window radii, both axes, periodic. Says
            // whether a bias belongs to the generator or the estimator.
            {
                const std::vector<float>& z = dem.get_data();
                std::vector<double> xs, ys;
                for (int L : {1, 2, 3, 4, 5, 7, 11, 16})
                {
                    double g = 0.0;
                    for (int r = 0; r < n; ++r)
                        for (int c = 0; c < n; ++c)
                        {
                            const double z0 = z[static_cast<std::size_t>(r) * n + c];
                            const double dc = z[static_cast<std::size_t>(r) * n + (c + L) % n] - z0;
                            const double dr = z[static_cast<std::size_t>((r + L) % n) * n + c] - z0;
                            g += dc * dc + dr * dr;
                        }
                    xs.push_back(std::log(static_cast<double>(L)));
                    ys.push_back(std::log(g));
                }
                hv_sum += 0.5 * ls_slope(xs, ys);
            }
            lsdtt_holder_exponent_options o;
            o.boundary_conditions = "pppp";
            const lsdtt_holder_exponent_result res = compute_holder_exponent(dem, o);
            std::vector<float> a;
            a.reserve(dem.get_data().size());
            for (std::size_t i = 0; i < res.holder_exponent.get_data().size(); ++i)
                if (res.holder_exponent.get_mask()[i]) a.push_back(res.holder_exponent.get_data()[i]);
            check(a.size() == dem.get_data().size(),
                  "fbm H=" + fmt(b.H) + " seed " + std::to_string(seed) + ": every cell has alpha under pppp");
            const std::size_t mid = a.size() / 2;
            std::nth_element(a.begin(), a.begin() + mid, a.end());
            double med = a[mid];
            if (a.size() % 2 == 0)
            {
                const float lower = *std::max_element(a.begin(), a.begin() + mid);
                med = 0.5 * (static_cast<double>(lower) + a[mid]);
            }
            medians.push_back(med);
        }
        double mean = 0.0;
        for (double m : medians) mean += m;
        mean /= n_seeds;
        double var = 0.0;
        for (double m : medians) var += (m - mean) * (m - mean);
        const double sd = std::sqrt(var / (n_seeds - 1));
        const double se = sd / std::sqrt(static_cast<double>(n_seeds));
        const double mn = *std::min_element(medians.begin(), medians.end());
        const double mx = *std::max_element(medians.begin(), medians.end());
        const double tol = 4.0 * b.measured_se;
        std::cout << "  fbm H=" << b.H << " (beta " << beta << "): mean median alpha "
                  << fmt(mean, 6) << " sd " << fmt(sd, 4) << " se " << fmt(se, 4)
                  << " range [" << fmt(mn, 5) << ", " << fmt(mx, 5) << "] bias "
                  << fmt(mean - b.H, 5) << "; band H + " << fmt(b.measured_bias, 6) << " +- "
                  << fmt(tol, 4) << "; variogram H " << fmt(hv_sum / n_seeds, 4) << "\n";
        check(std::fabs(mean - b.H - b.measured_bias) <= tol,
              "fbm H=" + fmt(b.H) + ": mean median alpha within 4 measured standard errors of H + measured bias");
        check(mean > previous_mean, "fbm H=" + fmt(b.H) + ": mean median alpha increases with H");
        previous_mean = mean;
    }
    return 0;
#endif
}

// =============================================================================
// threads
// =============================================================================
void add_nodata(test_field& f, unsigned seed, int pct)
{
    std::mt19937 rng(seed);
    std::uniform_int_distribution<int> p(0, 999);
    std::uniform_int_distribution<int> kind(1, 3);
    for (std::size_t i = 0; i < f.z.size(); ++i)
        if (p(rng) < pct) f.nodata[i] = static_cast<std::uint8_t>(kind(rng));
}

bool same_bits(const std::vector<float>& a, const std::vector<float>& b)
{
    return a.size() == b.size() &&
           (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(float)) == 0);
}

void run_threads()
{
    test_field f = make_random(97, 83, 11);
    add_nodata(f, 12, 4);   // 0.4% nodata, of all three kinds
    const lsdtt_raster_cpu dem = to_raster(f);
    for (const std::string bc : {"oooo", "pppp", "popo"})
    {
        lsdtt_holder_exponent_options o = default_opts(bc);
        o.n_threads = 1;
        const lsdtt_holder_exponent_result r1 = compute_holder_exponent(dem, o);
        for (int t : {3, 4})
        {
            o.n_threads = t;
            const lsdtt_holder_exponent_result rt = compute_holder_exponent(dem, o);
            const std::string l = bc + " threads " + std::to_string(t) + " vs 1";
            check(same_bits(r1.holder_exponent.get_data(), rt.holder_exponent.get_data()) &&
                      r1.holder_exponent.get_mask() == rt.holder_exponent.get_mask(),
                  l + ": alpha bitwise identical");
            check(same_bits(r1.fit_r2.get_data(), rt.fit_r2.get_data()) &&
                      r1.fit_r2.get_mask() == rt.fit_r2.get_mask(),
                  l + ": r^2 bitwise identical");
            check(r1.usable_scale_mask == rt.usable_scale_mask, l + ": usable-scale mask identical");
            check(r1.diagnostics.n_alpha_cells == rt.diagnostics.n_alpha_cells &&
                      r1.diagnostics.n_full_mask_cells == rt.diagnostics.n_full_mask_cells,
                  l + ": diagnostics counts identical");
        }
        // And the 1-thread run is right (so the invariance is not of a wrong answer).
        o.n_threads = 1;
        (void)run_and_reference(f, o, "threads field " + bc);
    }
}

// =============================================================================
// nodata
// =============================================================================
void run_nodata()
{
    const int n = 64;
    const test_field clean = make_random(n, n, 21);
    test_field f = clean;
    // One of each kind, a NaN block, and cells near the edges so that periodic
    // windows reach them across the boundary.
    f.nodata[f.idx(20, 20)] = 1;   // mask 0, value finite
    f.nodata[f.idx(40, 45)] = 2;   // the nodata value
    for (int r = 10; r < 12; ++r)
        for (int c = 50; c < 53; ++c)
            f.nodata[f.idx(r, c)] = 3;   // NaN
    f.nodata[f.idx(2, 61)] = 2;
    f.nodata[f.idx(62, 1)] = 1;
    std::vector<std::pair<int, int>> nd_cells;
    for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c)
            if (f.nodata[f.idx(r, c)]) nd_cells.push_back({r, c});

    for (const std::string bc : {"oooo", "pppp"})
    {
        const bool per = bc == "pppp";
        const lsdtt_holder_exponent_options o = default_opts(bc);
        run_pair p = run_and_reference(f, o, "nodata " + bc);
        const lsdtt_holder_exponent_result clean_res = compute_holder_exponent(to_raster(clean), o);

        // Explicit: a scale whose window holds nodata is never usable.
        long long n_pairs = 0;
        bool window_ok = true;
        auto cheb = [&](int r, int c, int rr, int cc) {
            int dr = std::abs(r - rr), dc = std::abs(c - cc);
            if (per) { dr = std::min(dr, n - dr); dc = std::min(dc, n - dc); }
            return std::max(dr, dc);
        };
        for (int r = 0; r < n; ++r)
            for (int c = 0; c < n; ++c)
            {
                const std::size_t i = f.idx(r, c);
                int dmin = std::numeric_limits<int>::max();
                for (auto& q : nd_cells) dmin = std::min(dmin, cheb(r, c, q.first, q.second));
                for (int k = 0; k < p.ref.K; ++k)
                    if (p.radii[k] >= dmin)
                    {
                        ++n_pairs;
                        if (p.res.usable_scale_mask[i] & (1u << k)) window_ok = false;
                    }
            }
        check(window_ok && n_pairs > 0,
              "nodata " + bc + ": no usable scale's window contains nodata (" +
                  std::to_string(n_pairs) + " (cell, scale) pairs checked)");

        long long n_far = 0, n_far_same = 0, n_near_changed = 0;
        for (int r = 0; r < n; ++r)
            for (int c = 0; c < n; ++c)
            {
                const std::size_t i = f.idx(r, c);
                int dmin = std::numeric_limits<int>::max();
                for (auto& q : nd_cells) dmin = std::min(dmin, cheb(r, c, q.first, q.second));
                const bool same =
                    p.res.usable_scale_mask[i] == clean_res.usable_scale_mask[i] &&
                    p.res.holder_exponent.get_mask()[i] == clean_res.holder_exponent.get_mask()[i] &&
                    std::memcmp(&p.res.holder_exponent.get_data()[i],
                                &clean_res.holder_exponent.get_data()[i], sizeof(float)) == 0;
                if (dmin > p.radii.back()) { ++n_far; if (same) ++n_far_same; }
                else if (!same) ++n_near_changed;
            }
        check(n_far > 0 && n_far == n_far_same,
              "nodata " + bc + ": alpha and mask bitwise unchanged at all " + std::to_string(n_far) +
                  " cells farther than delta_K from nodata");
        check(n_near_changed > 0, "nodata " + bc + ": nodata does change cells within delta_K (" +
                                      std::to_string(n_near_changed) + " changed)");

        bool in_out = true;
        for (auto& q : nd_cells)
        {
            const std::size_t i = f.idx(q.first, q.second);
            if (!is_out_nodata(p.res.holder_exponent, i) || !is_out_nodata(p.res.fit_r2, i) ||
                p.res.usable_scale_mask[i] != 0)
                in_out = false;
        }
        check(in_out, "nodata " + bc + ": every nodata input cell (mask 0, nodata value, NaN) is nodata in alpha and r^2, mask 0");
        check(p.res.diagnostics.n_input_valid_cells ==
                  static_cast<long long>(f.z.size() - nd_cells.size()),
              "nodata " + bc + ": diagnostics.n_input_valid_cells");
    }

    // A DEM that is all nodata gives all nodata, no throw.
    test_field all = make_random(20, 20, 5);
    for (auto& v : all.nodata) v = 2;
    const lsdtt_holder_exponent_result r = compute_holder_exponent(to_raster(all), default_opts("oooo"));
    check(r.diagnostics.n_alpha_cells == 0 && r.diagnostics.n_input_valid_cells == 0,
          "nodata: all-nodata DEM gives no alpha");
}

// =============================================================================
// affine
// =============================================================================
void run_affine()
{
    // Values on a 1/16 grid at integer coordinates: z, z + c and k z are all
    // exact in float, so window extremes and O transform exactly.
    const int n_rows = 61, n_cols = 57;
    test_field f = make_empty(n_rows, n_cols, 1.0);
    std::mt19937 rng(31);
    std::uniform_int_distribution<int> v(-256, 256);
    for (int r = 0; r < n_rows; ++r)
        for (int c = 0; c < n_cols; ++c)
            f.z[f.idx(r, c)] = static_cast<float>(v(rng) / 16.0 + 0.25 * c);
    add_nodata(f, 32, 5);

    for (const std::string bc : {"oooo", "pppp"})
    {
        const lsdtt_holder_exponent_options o = default_opts(bc);
        run_pair base = run_and_reference(f, o, "affine base " + bc);
        for (double c : {1024.0, -300.5})
        {
            test_field g = f;
            for (float& z : g.z) z = static_cast<float>(z + c);
            const lsdtt_holder_exponent_result r = compute_holder_exponent(to_raster(g), o);
            check(same_bits(r.holder_exponent.get_data(), base.res.holder_exponent.get_data()) &&
                      r.usable_scale_mask == base.res.usable_scale_mask,
                  "affine " + bc + ": z + " + fmt(c) + " gives bitwise the same alpha and mask "
                  "(O identical because the shift is exact)");
        }
        const std::vector<double> xc = centred_abscissae(base.radii);
        for (double k : {4.0, 3.0, 0.5})
        {
            test_field g = f;
            for (float& z : g.z) z = static_cast<float>(z * k);
            run_pair pk = run_and_reference(g, o, "affine " + fmt(k) + " z " + bc);
            bool ok = pk.res.usable_scale_mask == base.res.usable_scale_mask;
            double max_diff = 0.0;
            for (std::size_t i = 0; i < f.z.size(); ++i)
            {
                if (is_out_nodata(base.res.holder_exponent, i))
                {
                    if (!is_out_nodata(pk.res.holder_exponent, i)) ok = false;
                    continue;
                }
                // Each run is within its own sum bound of the same exact slope.
                const double b0 = sum_bound(base.ref.mask[i], &base.ref.lg[i * base.ref.K], xc, base.ref.alpha[i]);
                const double b1 = sum_bound(pk.ref.mask[i], &pk.ref.lg[i * pk.ref.K], xc, pk.ref.alpha[i]);
                const double d = std::fabs(static_cast<double>(pk.res.holder_exponent.get_data()[i]) -
                                           base.res.holder_exponent.get_data()[i]);
                max_diff = std::max(max_diff, d);
                if (!(d <= b0 + b1 + std::fabs(pk.ref.alpha[i] - base.ref.alpha[i]))) ok = false;
            }
            check(ok, "affine " + bc + ": " + fmt(k) + " z leaves alpha unchanged within the float-sum bounds");
            std::cout << "  affine " << bc << ": k = " << k << " max |alpha(kz) - alpha(z)| = "
                      << fmt(max_diff, 3) << "\n";
        }
    }
}

// =============================================================================
// fit_paths
// =============================================================================
void run_fit_paths()
{
    // Without nodata (many full-mask cells) and with 0.3% nodata (mostly
    // partial masks: the general path on both sides).
    struct fp_case { std::string bc; int nodata_pct; };
    for (const fp_case& fc : std::vector<fp_case>{{"oooo", 0}, {"pppp", 0}, {"oooo", 3}, {"pppp", 3}})
    {
        test_field f = make_random(80, 80, 41);
        if (fc.nodata_pct) add_nodata(f, 42, fc.nodata_pct);
        const std::string label = "fit paths " + fc.bc + " nodata " + std::to_string(fc.nodata_pct) + "/1000";
        lsdtt_holder_exponent_options o = default_opts(fc.bc);
        const lsdtt_holder_exponent_result fast = compute_holder_exponent(to_raster(f), o);
        o.force_general_fit_path = true;
        const run_pair gen = run_and_reference(f, o, label + " (general)");
        const std::uint16_t full = 0xFF;
        double max_diff = 0.0;
        long long n_full = 0, n_partial = 0, n_differ = 0;
        bool full_ok = true, partial_ok = true;
        for (std::size_t i = 0; i < f.z.size(); ++i)
        {
            const bool a_has = !is_out_nodata(fast.holder_exponent, i);
            const bool b_has = !is_out_nodata(gen.res.holder_exponent, i);
            if (a_has != b_has) { full_ok = false; continue; }
            if (!a_has) continue;
            const float a = fast.holder_exponent.get_data()[i];
            const float b = gen.res.holder_exponent.get_data()[i];
            if (fast.usable_scale_mask[i] == full)
            {
                ++n_full;
                const double d = std::fabs(static_cast<double>(a) - b);
                max_diff = std::max(max_diff, d);
                if (a != b) ++n_differ;
                // Both come from the same float S1, S2; the double arithmetic
                // differs by ~1e-15 relative, so at most one float ulp after
                // rounding: ulp(alpha) <= 2^-23 |alpha|.
                if (!(d <= std::ldexp(std::fabs(static_cast<double>(a)), -23))) full_ok = false;
            }
            else
            {
                ++n_partial;
                if (std::memcmp(&a, &b, sizeof(float)) != 0) partial_ok = false;
            }
        }
        check(n_full > 0 && full_ok, label + ": general vs precomputed weights within one float ulp on " +
                                         std::to_string(n_full) + " full-mask cells");
        check(partial_ok, label + ": " + std::to_string(n_partial) +
                              " partial-mask cells bitwise identical (same path)");
        std::cout << "  " << label << ": max |general - fast| = " << fmt(max_diff, 3)
                  << ", " << n_differ << " of " << n_full << " full-mask cells differ, "
                  << n_partial << " partial-mask cells\n";
    }
}

// =============================================================================
// step_r2_degenerate
// =============================================================================
// At every step cell with alpha the fit is exact: log O_k = log H at every
// usable scale, so the residual is zero and syy = 0, and r^2 must be 1.
// syy = S3 - S1^2 / n is formed from float sums, so there it is rounding noise
// of either sign; the fit treats syy <= 4 n 2^-24 S3 as zero (r^2 = 1) and
// clamps r^2 to [0, 1]. This mode pins r^2 = 1 at every fitted step cell.
//
// History: before that fix (2026-12-04) the same exact fits gave r^2 = 1 at
// only 2 of the 10 fitted columns (m = 4 on each side) and 5.1e-9, 4.3e-11,
// 1.3e-8, 1.3e-8 at m = 0, 1, 2, 3, so a cliff read as the worst fit.
void run_step_r2_degenerate()
{
    const int n_rows = 8, n_cols = 65, c0 = 32;
    test_field f = make_empty(n_rows, n_cols, 1.0);
    for (int r = 0; r < n_rows; ++r)
        for (int c = 0; c < n_cols; ++c)
            f.z[f.idx(r, c)] = (c > c0) ? 10.0f : 0.0f;
    const lsdtt_holder_exponent_result res = compute_holder_exponent(to_raster(f), default_opts("popo"));
    long long n_fit = 0, n_one = 0;
    double r2_min = 2.0;
    for (int c = 0; c < n_cols; ++c)
    {
        const std::size_t i = f.idx(0, c);
        if (is_out_nodata(res.holder_exponent, i)) continue;
        ++n_fit;
        const double r2 = res.fit_r2.get_data()[i];
        r2_min = std::min(r2_min, r2);
        if (r2 == 1.0) ++n_one;
        std::cout << "  step c=" << c << ": alpha " << fmt(res.holder_exponent.get_data()[i], 6)
                  << " r^2 " << fmt(r2, 6) << "\n";
    }
    check(n_fit > 0 && n_one == n_fit,
          "step: r^2 = 1 (the code's zero-variance convention) at every exact constant-O fit; got " +
              std::to_string(n_one) + " of " + std::to_string(n_fit) + " cells, min r^2 " + fmt(r2_min, 4));
}

// =============================================================================
// edges
// =============================================================================
void run_edges()
{
    const test_field f = make_random(37, 53, 51);
    struct edge_case { std::string bc; int lo, hi, K, min_valid; };
    const std::vector<edge_case> cases = {
        {"oooo", 1, 16, 8, 4}, {"pppp", 1, 16, 8, 4}, {"popo", 1, 16, 8, 4},
        {"opop", 1, 16, 8, 3}, {"nbnb", 1, 16, 8, 8}, {"pppp", 1, 30, 10, 4},
        {"oooo", 2, 12, 5, 3}, {"oooo", 3, 9, 7, 3},  {"popo", 1, 40, 16, 5},
    };
    for (const edge_case& ec : cases)
    {
        lsdtt_holder_exponent_options o = default_opts(ec.bc);
        o.min_window_radius_pixels = ec.lo;
        o.max_window_radius_pixels = ec.hi;
        o.n_window_scales = ec.K;
        o.min_valid_scales = ec.min_valid;
        const std::string label = "edges " + ec.bc + " radii(" + std::to_string(ec.lo) + "," +
                                  std::to_string(ec.hi) + "," + std::to_string(ec.K) +
                                  ") min_valid " + std::to_string(ec.min_valid);
        run_pair p = run_and_reference(f, o, label);
        bool edge_ok = true, nd_ok = true;
        long long n_alpha = 0;
        for (int r = 0; r < f.n_rows; ++r)
            for (int c = 0; c < f.n_cols; ++c)
            {
                const std::size_t i = f.idx(r, c);
                const std::uint16_t em = edge_mask(r, c, f.n_rows, f.n_cols, p.radii,
                                                   bc_periodic_rows(ec.bc), bc_periodic_cols(ec.bc));
                if (p.res.usable_scale_mask[i] != em) edge_ok = false;
                const bool has = !is_out_nodata(p.res.holder_exponent, i);
                if (has != (popcount16(em) >= ec.min_valid)) nd_ok = false;
                if (has) ++n_alpha;
            }
        check(edge_ok, label + ": mask = exactly the scales whose window fits inside the non-periodic edges");
        check(nd_ok, label + ": nodata exactly where fewer than min_valid scales fit");
        if (ec.bc == "pppp")
            check(n_alpha == static_cast<long long>(f.z.size()), label + ": every cell has alpha under pppp");
        std::cout << "  " << label << ": " << n_alpha << " of " << f.z.size() << " cells given alpha\n";
    }
}

// =============================================================================
// performance (reported, never asserted)
// =============================================================================
int run_performance(const std::vector<int>& sizes)
{
#ifndef NDEBUG
    std::cout << "performance: not an optimised (NDEBUG) build; timings would mean nothing\n";
    return 77;
#else
    for (int n : sizes)
    {
        // Plane plus hashed noise: cheap to build, no flat windows.
        lsdtt_raster_meta meta;
        meta.n_rows = n;
        meta.n_cols = n;
        meta.cell_size = 1.0;
        meta.no_data_value = k_nodata;
        std::vector<float> z(static_cast<std::size_t>(n) * n);
        std::mt19937 rng(7);
        std::uniform_real_distribution<float> noise(-1.0f, 1.0f);
        for (int r = 0; r < n; ++r)
            for (int c = 0; c < n; ++c)
                z[static_cast<std::size_t>(r) * n + c] = 0.01f * c + 0.02f * r + noise(rng);
        std::vector<std::uint8_t> mask(z.size(), 1);
        const lsdtt_raster_cpu dem(std::move(z), std::move(mask), meta);
        for (int t : {1, 4})
        {
            lsdtt_holder_exponent_options o;
            o.n_threads = t;
            const lsdtt_holder_exponent_result res = compute_holder_exponent(dem, o);
            const auto& d = res.diagnostics;
            std::cout << "performance " << n << "x" << n << " (" << static_cast<double>(n) * n
                      << " cells), K = " << d.radii_pixels.size() << ", threads " << t << "\n";
            std::cout << "  setup " << fmt(d.setup_seconds, 4) << " s\n";
            for (std::size_t k = 0; k < d.radii_pixels.size(); ++k)
                std::cout << "  scale " << k << " (delta " << d.radii_pixels[k] << "): "
                          << fmt(d.scale_seconds[k], 4) << " s\n";
            std::cout << "  fit " << fmt(d.fit_seconds, 4) << " s\n";
            std::cout << "  total " << fmt(d.total_seconds, 4) << " s ("
                      << fmt(1e9 * d.total_seconds / (static_cast<double>(n) * n), 4)
                      << " ns per cell)\n";
        }
    }
    return 0;
#endif
}

} // namespace

int main(int argc, char* argv[])
{
    const std::string mode = (argc > 1) ? argv[1] : "";
    try
    {
        if (mode == "radii")               run_radii();
        else if (mode == "metres_radii")   run_metres_radii();
        else if (mode == "plane")          run_plane();
        else if (mode == "cusp")           run_cusp();
        else if (mode == "step")           run_step();
        else if (mode == "step_r2_degenerate") run_step_r2_degenerate();
        else if (mode == "parabola_ridge") run_parabola_ridge();
        else if (mode == "fbm")
        {
            const int rc = run_fbm();
            if (rc == 77) return 77;
        }
        else if (mode == "threads")        run_threads();
        else if (mode == "nodata")         run_nodata();
        else if (mode == "affine")         run_affine();
        else if (mode == "fit_paths")      run_fit_paths();
        else if (mode == "edges")          run_edges();
        else if (mode == "performance")
        {
            std::vector<int> sizes;
            for (int a = 2; a < argc; ++a) sizes.push_back(std::stoi(argv[a]));
            if (sizes.empty()) sizes = {2000, 3200};
            return run_performance(sizes);
        }
        else
        {
            std::cerr << "Usage: lsdtt-test-spectral-analysis-holder-exponent "
                         "<radii|metres_radii|plane|cusp|step|step_r2_degenerate|parabola_ridge|fbm|threads|nodata|"
                         "affine|fit_paths|edges|performance [sizes...]>\n";
            return 2;
        }
    }
    catch (const std::exception& e)
    {
        std::cout << "FAIL: unexpected exception: " << e.what() << "\n";
        ++g_failures;
    }

    std::cout << mode << ": " << (g_checks - g_failures) << " / " << g_checks
              << " checks passed\n";
    std::cout << "RESULT: " << (g_failures == 0 ? "PASS" : "FAIL") << "\n";
    return g_failures == 0 ? 0 : 1;
}
