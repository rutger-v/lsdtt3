// test_spectral_analysis_holder_second_difference.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Tests for the pointwise Hölder exponent, second-difference estimator
// (src/cpu/lsdtt_holder_exponent_cpu.hpp, estimator::second_difference), plan
// WP A4, and for the below-floor (planar / flat) bookkeeping of both
// estimators.
//
// Every mode except fbm and performance also compares each cell with a
// BRUTE-FORCE reference written here from the definition, independently of the
// code under test: at radius delta, the second differences
//     D2_e = z(x0 + delta e) - 2 z(x0) + z(x0 - delta e)
// along e = (0,1), (1,0), (1,1), (1,-1) (row, column offsets), D = max(|D2_row|,
// |D2_col|, |D2_diag1| / 2, |D2_diag2| / 2); a scale is geometrically available
// when none of the 9 points is nodata or beyond a non-periodic edge (periodic
// axes take indices modulo n), usable when also D > floor; alpha is the
// least-squares slope of log D against log delta over the usable scales, in
// double. A cell is below the floor when >= min_valid scales are available and
// < min_valid usable. The usable-scale mask and the below-floor mask must match
// the reference EXACTLY; alpha within the float-rounding bound below.
//
// TOLERANCES. As for the oscillation estimator (the fit is the same code): the
// code keeps S1 = sum log D and S2 = sum (x_k - xbar) log D as float, each
// addition rounding to float (u = 2^-24), and stores alpha as float. With n
// usable scales
//     |dS1| <= n u sum |log D_k|,   |dS2| <= n u sum |(x_k - xbar) log D_k|
//     |d alpha| <= (n |dS2| + |sx| |dS1|) / (n sxx - sx^2) + u |alpha| + 1e-12
// (sx, sxx over the usable centred abscissae; 1e-12 covers the double log and
// arithmetic). D itself is exact in both the code and the reference: each D2 is
// a sum of three floats of similar magnitude, exact in double, and the halving
// is exact. Where an ANALYTIC alpha is compared, the float rounding of the DEM
// adds sum_k |w_k| u (|z+| + 2|z0| + |z-|)_k / |D2_k| (the winning direction's
// points), w_k = (x_k - xbar_m) / Sxx_m. Fixtures on dyadic values at integer
// coordinates are exact in float, so that term is 0 for them. No tolerance
// here is widened beyond these bounds.
//
// Modes (argv[1]):
//   plane          z = a x + b y (dyadic): D = 0 at every scale, alpha nodata
//                  everywhere, every cell with >= min_valid geometrically
//                  available scales flagged planar, n_below_floor_cells exact;
//                  nodata in the plane is not flagged and stops nearby flags.
//                  Oscillation on the same planes: no cell flagged; on a
//                  constant surface: the same cells flagged (flat).
//   parabola       z = x^2 and the isotropic paraboloid x^2 + y^2: alpha = 2
//                  at EVERY cell with alpha, not only the vertex; the
//                  oscillation alpha on the same parabola printed beside it.
//   cusp           |x - x0|^h, h = 0.3, 0.5, 0.7: alpha = h at x0; off x0 the
//                  closed-form slope (reported and asserted).
//   ridge          z = -y^2 + g x, g = 0 .. 1024, dx = 1 and 0.5: alpha = 2 on
//                  the crest (and everywhere) for every g; the trend cancels.
//   hillslope      steady 1-D diffusive profile z = C - x^2 / 2^6: alpha = 2;
//                  a planar hillslope of similar relief: planar flag.
//   fbm            fBm (beta = 2H + 2, pppp, 256^2), H = 0.3, 0.5, 0.7, 20
//                  seeds each: mean of the per-seed median alpha within a band
//                  measured from those seeds, increasing with H. Exit 77
//                  without FFTW.
//   threads        1, 3 and 4 threads bitwise identical (alpha, r^2, usable
//                  mask, below-floor mask, counts) with nodata and a planar
//                  block, under oooo, pppp and popo.
//   nodata         nodata (mask 0, the nodata value, NaN) never in a usable
//                  stencil (brute force); nodata in -> nodata out (alpha, r^2,
//                  below-floor mask); cells with an unchanged usable set are
//                  bitwise unchanged from the run without nodata.
//   affine         z + c bitwise unchanged (c exact in float), k z (k > 0)
//                  within the float-sum bound.
//   fit_paths      force_general_fit_path vs the precomputed weights: within
//                  one float ulp on full-mask cells, bitwise on the others.
//   below_floor_oscillation
//                  the oscillation estimator's below-floor mask and count
//                  against a brute-force window reference (constant block,
//                  nodata, oooo and pppp); alpha and r^2 bitwise unchanged by
//                  requesting the mask (both estimators); the mask is empty
//                  unless requested.
//   performance    REPORTS wall time per scale and in total for BOTH
//                  estimators, 1 and 4 threads, 3200^2 cells (or the sizes
//                  given after the mode). Never asserts. Exit 77 in a build
//                  without NDEBUG.
//
// Usage: lsdtt-test-spectral-analysis-holder-second-difference <mode> [sizes...]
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

using estimator = lsdtt_holder_exponent_options::estimator;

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

// Random field: plane trend plus uniform noise, both in float.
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

void add_nodata(test_field& f, unsigned seed, int per_mille)
{
    std::mt19937 rng(seed);
    std::uniform_int_distribution<int> p(0, 999);
    std::uniform_int_distribution<int> kind(1, 3);
    for (std::size_t i = 0; i < f.z.size(); ++i)
        if (p(rng) < per_mille) f.nodata[i] = static_cast<std::uint8_t>(kind(rng));
}

// Overwrites rows [r0, r1) x cols [c0, c1) with the dyadic plane
// 0.25 c - 0.125 r (exact in float), so D = 0 for stencils inside it.
void add_planar_block(test_field& f, int r0, int r1, int c0, int c1)
{
    for (int r = r0; r < r1; ++r)
        for (int c = c0; c < c1; ++c)
            f.z[f.idx(r, c)] = static_cast<float>(0.25 * c - 0.125 * r);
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

// -----------------------------------------------------------------------------
// Brute-force second-difference reference
// -----------------------------------------------------------------------------
struct reference
{
    int K = 0;
    std::vector<std::uint16_t> mask;    // usable scales
    std::vector<int> n_avail;           // geometrically available scales
    std::vector<std::uint8_t> below;    // 1 below the floor
    std::vector<double> lg;             // n_cells * K, log D where usable
    std::vector<double> rel_in;         // n_cells * K, DEM-rounding relative error of D
    std::vector<double> alpha;          // NaN where no fit
};

reference brute_reference(const test_field& f, const std::vector<int>& radii,
                          bool periodic_rows, bool periodic_cols, double floor_m,
                          int min_valid)
{
    reference ref;
    const int K = static_cast<int>(radii.size());
    ref.K = K;
    const std::size_t n = f.z.size();
    ref.mask.assign(n, 0);
    ref.n_avail.assign(n, 0);
    ref.below.assign(n, 0);
    ref.lg.assign(n * K, 0.0);
    ref.rel_in.assign(n * K, 0.0);
    ref.alpha.assign(n, std::numeric_limits<double>::quiet_NaN());
    auto wrap = [](int i, int m) { return ((i % m) + m) % m; };
    const int dirs[4][2] = {{0, 1}, {1, 0}, {1, 1}, {1, -1}};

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
                bool ok = true;
                double best = -1.0, best_rel = 0.0;
                for (const auto& e : dirs)
                {
                    double zz[2];
                    double absz = 0.0;
                    for (int s = 0; s < 2 && ok; ++s)
                    {
                        const int sign = s == 0 ? 1 : -1;
                        int rr = r + sign * d * e[0];
                        int cc = c + sign * d * e[1];
                        if (periodic_rows) rr = wrap(rr, f.n_rows);
                        else if (rr < 0 || rr >= f.n_rows) { ok = false; break; }
                        if (periodic_cols) cc = wrap(cc, f.n_cols);
                        else if (cc < 0 || cc >= f.n_cols) { ok = false; break; }
                        const std::size_t j = f.idx(rr, cc);
                        if (f.nodata[j] != 0) { ok = false; break; }
                        zz[s] = f.z[j];
                        absz += std::fabs(zz[s]);
                    }
                    if (!ok) break;
                    const double z0 = f.z[i];
                    const double d2 = std::fabs(zz[0] - 2.0 * z0 + zz[1]);
                    const double v = (e[0] != 0 && e[1] != 0) ? d2 / 2.0 : d2;
                    if (v > best)
                    {
                        best = v;
                        best_rel = d2 > 0.0 ? k_u * (absz + 2.0 * std::fabs(z0)) / d2 : 0.0;
                    }
                }
                if (!ok) continue;
                ++ref.n_avail[i];
                if (!(best > floor_m)) continue;
                ref.mask[i] = static_cast<std::uint16_t>(ref.mask[i] | (1u << k));
                ref.lg[i * K + k] = std::log(best);
                ref.rel_in[i * K + k] = best_rel;
                xs.push_back(std::log(static_cast<double>(d)));
                ys.push_back(std::log(best));
            }
            if (static_cast<int>(xs.size()) >= min_valid) ref.alpha[i] = ls_slope(xs, ys);
            else if (ref.n_avail[i] >= min_valid) ref.below[i] = 1;
        }
    }
    return ref;
}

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

bool same_bits(const std::vector<float>& a, const std::vector<float>& b)
{
    return a.size() == b.size() &&
           (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(float)) == 0);
}

std::string fmt(double v, int prec = 9)
{
    std::ostringstream s;
    s << std::setprecision(prec) << v;
    return s.str();
}

// Below-floor raster against a 0/1 reference: 1 / 0 at data cells, nodata
// (no_data_value, mask 0) at DEM nodata.
bool below_mask_matches(const lsdtt_holder_exponent_result& res, const test_field& f,
                        const std::vector<std::uint8_t>& below)
{
    const lsdtt_raster_cpu& b = res.below_floor_mask;
    if (b.get_data().size() != f.z.size() || b.get_mask().size() != f.z.size()) return false;
    for (std::size_t i = 0; i < f.z.size(); ++i)
    {
        if (f.nodata[i] != 0)
        {
            if (!is_out_nodata(b, i)) return false;
            continue;
        }
        if (b.get_mask()[i] != 1) return false;
        if (b.get_data()[i] != (below[i] ? 1.0f : 0.0f)) return false;
    }
    return true;
}

// Mask exactly, presence exactly, below-floor exactly, alpha within sum_bound.
void compare_with_reference(const lsdtt_holder_exponent_result& res, const reference& ref,
                            const test_field& f, const std::vector<int>& radii,
                            const std::string& label)
{
    const std::vector<double> xc = centred_abscissae(radii);
    const std::size_t n = ref.mask.size();
    int reported = 0;
    bool mask_ok = res.usable_scale_mask.size() == n;
    bool presence_ok = true, alpha_ok = true;
    for (std::size_t i = 0; i < n && mask_ok; ++i)
        if (res.usable_scale_mask[i] != ref.mask[i])
        {
            mask_ok = false;
            std::cout << "  " << label << " cell " << i << ": mask "
                      << res.usable_scale_mask[i] << " expected " << ref.mask[i] << "\n";
        }
    long long n_alpha = 0, n_full = 0, n_below = 0;
    const std::uint16_t full = static_cast<std::uint16_t>((1u << radii.size()) - 1u);
    for (std::size_t i = 0; i < n; ++i)
    {
        if (ref.below[i]) ++n_below;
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
        ++n_alpha;
        if (ref.mask[i] == full) ++n_full;
        const double a = res.holder_exponent.get_data()[i];
        const double bound = sum_bound(ref.mask[i], &ref.lg[i * ref.K], xc, ref.alpha[i]);
        if (!(std::fabs(a - ref.alpha[i]) <= bound))
        {
            alpha_ok = false;
            if (reported++ < 10)
                std::cout << "  " << label << " cell " << i << ": alpha " << a
                          << " reference " << ref.alpha[i] << " > bound " << bound << "\n";
        }
    }
    check(mask_ok, label + ": usable-scale mask equals the brute-force mask");
    check(presence_ok, label + ": alpha present exactly where the reference has >= min_valid scales");
    check(alpha_ok, label + ": alpha within the float-sum bound of the brute-force slope");
    if (res.fit_r2.get_data().size() == n)
    {
        bool r2_ok = true;
        for (std::size_t i = 0; i < n; ++i)
            if (is_out_nodata(res.holder_exponent, i) != is_out_nodata(res.fit_r2, i))
                r2_ok = false;
        check(r2_ok, label + ": r^2 is nodata exactly where alpha is");
    }
    check(res.diagnostics.n_alpha_cells == n_alpha, label + ": diagnostics.n_alpha_cells");
    check(res.diagnostics.n_full_mask_cells == n_full, label + ": diagnostics.n_full_mask_cells");
    check(res.diagnostics.n_below_floor_cells == n_below,
          label + ": diagnostics.n_below_floor_cells = brute-force count (" +
              std::to_string(n_below) + ")");
    if (!res.below_floor_mask.get_data().empty())
        check(below_mask_matches(res, f, ref.below),
              label + ": below-floor raster equals the brute-force flags, nodata at DEM nodata");
}

lsdtt_holder_exponent_options default_opts(const std::string& bc)
{
    lsdtt_holder_exponent_options o;
    o.estimator_choice = estimator::second_difference;
    o.boundary_conditions = bc;
    o.compute_fit_r2 = true;
    o.return_usable_scale_mask = true;
    o.compute_below_floor_mask = true;
    o.n_threads = 1;
    return o;
}

bool bc_periodic_rows(const std::string& bc) { return bc[0] == 'p'; }
bool bc_periodic_cols(const std::string& bc) { return bc[1] == 'p'; }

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
    check(p.res.diagnostics.chain_radii_pixels == p.radii,
          label + ": no dilation chain: chain_radii_pixels = the radii");
    compare_with_reference(p.res, p.ref, f, p.radii, label);
    return p;
}

// Analytic-vs-computed tolerance at one cell: sum bound plus DEM rounding. With
// exact_input (dyadic values at integer coordinates, so the float DEM IS the
// analytic surface) the DEM-rounding term is 0.
double analytic_bound(const reference& ref, std::size_t i, const std::vector<int>& radii,
                      double alpha, bool exact_input = false)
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
    return sum_bound(ref.mask[i], &ref.lg[i * K], xc, alpha) + (exact_input ? 0.0 : in);
}

// alpha = expected (within the bound) at every cell given alpha, and (if
// expected_count >= 0) at exactly that many cells. All callers use dyadic
// fixtures, so the bound has no DEM-rounding term.
void expect_alpha_everywhere(const run_pair& p, double expected, const std::string& label,
                             long long expected_count)
{
    const std::size_t n = p.ref.mask.size();
    long long n_alpha = 0;
    double max_dev = 0.0, max_bound = 0.0;
    bool ok = true;
    for (std::size_t i = 0; i < n; ++i)
    {
        if (is_out_nodata(p.res.holder_exponent, i)) continue;
        ++n_alpha;
        const double a = p.res.holder_exponent.get_data()[i];
        const double b = analytic_bound(p.ref, i, p.radii, expected, true);
        max_dev = std::max(max_dev, std::fabs(a - expected));
        max_bound = std::max(max_bound, b);
        if (!(std::fabs(a - expected) <= b))
        {
            if (ok) std::cout << "  " << label << " cell " << i << ": alpha " << a << "\n";
            ok = false;
        }
    }
    check(ok && n_alpha > 0, label + ": alpha = " + fmt(expected) +
                                 " within the float bound at every one of the " +
                                 std::to_string(n_alpha) + " cells given alpha");
    if (expected_count >= 0)
        check(n_alpha == expected_count,
              label + ": alpha at all " + std::to_string(expected_count) +
                  " cells with >= min_valid scales inside the grid (got " +
                  std::to_string(n_alpha) + ")");
    std::cout << "  " << label << ": " << n_alpha << " cells, max |alpha - " << expected
              << "| " << fmt(max_dev, 3) << " (largest bound " << fmt(max_bound, 3) << ")\n";
}

long long count_edge_cells(int n_rows, int n_cols, const std::vector<int>& radii,
                           const std::string& bc, int min_valid)
{
    long long n = 0;
    for (int r = 0; r < n_rows; ++r)
        for (int c = 0; c < n_cols; ++c)
            if (popcount16(edge_mask(r, c, n_rows, n_cols, radii, bc_periodic_rows(bc),
                                     bc_periodic_cols(bc))) >= min_valid)
                ++n;
    return n;
}

// =============================================================================
// plane
// =============================================================================
void run_plane()
{
    struct plane_case { double a, b, dx; int n_rows, n_cols; std::string bc; };
    const std::vector<plane_case> cases = {
        {0.25, 0.5, 2.0, 48, 48, "oooo"},
        {-0.375, 0.125, 1.0, 48, 40, "oooo"},
        {0.5, 0.0, 1.0, 40, 48, "oooo"},
        {-0.75, 0.0, 4.0, 40, 40, "popo"},   // constant along the periodic axis
    };
    for (const plane_case& pc : cases)
    {
        test_field f = make_empty(pc.n_rows, pc.n_cols, pc.dx);
        for (int r = 0; r < f.n_rows; ++r)
            for (int c = 0; c < f.n_cols; ++c)
                f.z[f.idx(r, c)] = static_cast<float>(pc.a * c * pc.dx + pc.b * r * pc.dx);
        const std::string label = "plane a=" + fmt(pc.a) + " b=" + fmt(pc.b) + " dx=" +
                                  fmt(pc.dx) + " " + pc.bc;
        const lsdtt_holder_exponent_options o = default_opts(pc.bc);
        run_pair p = run_and_reference(f, o, label);
        const long long n_expected =
            count_edge_cells(f.n_rows, f.n_cols, p.radii, pc.bc, o.min_valid_scales);
        bool flags_ok = true, usable_ok = true;
        for (int r = 0; r < f.n_rows; ++r)
            for (int c = 0; c < f.n_cols; ++c)
            {
                const std::size_t i = f.idx(r, c);
                const bool want = popcount16(edge_mask(r, c, f.n_rows, f.n_cols, p.radii,
                                                       bc_periodic_rows(pc.bc),
                                                       bc_periodic_cols(pc.bc))) >= o.min_valid_scales;
                if (p.res.below_floor_mask.get_data()[i] != (want ? 1.0f : 0.0f)) flags_ok = false;
                if (p.res.usable_scale_mask[i] != 0) usable_ok = false;
            }
        check(usable_ok && p.res.diagnostics.n_alpha_cells == 0,
              label + ": D = 0 at every scale, so no usable scale and alpha nodata everywhere");
        check(flags_ok, label + ": planar flag = 1 exactly at the cells with >= min_valid scales inside the grid");
        check(p.res.diagnostics.n_below_floor_cells == n_expected,
              label + ": n_below_floor_cells = " + std::to_string(n_expected));
        std::cout << "  " << label << ": " << p.res.diagnostics.n_below_floor_cells
                  << " planar cells of " << f.z.size() << "\n";

        // Oscillation on the same plane: O = 2 delta (|a| + |b|) dx > 0, no flag.
        lsdtt_holder_exponent_options oo = o;
        oo.estimator_choice = estimator::oscillation;
        const lsdtt_holder_exponent_result ro = compute_holder_exponent(to_raster(f), oo);
        check(ro.diagnostics.n_below_floor_cells == 0,
              label + ": oscillation flags no cell on a plane (O > 0)");
    }

    // Nodata inside a plane: nodata cells read nodata in the raster, cells whose
    // stencils hit it lose those scales; the brute force fixes the flags.
    {
        test_field f = make_empty(48, 48, 1.0);
        for (int r = 0; r < f.n_rows; ++r)
            for (int c = 0; c < f.n_cols; ++c)
                f.z[f.idx(r, c)] = static_cast<float>(0.25 * c - 0.5 * r);
        f.nodata[f.idx(24, 24)] = 1;
        f.nodata[f.idx(10, 30)] = 2;
        f.nodata[f.idx(35, 12)] = 3;
        run_pair p = run_and_reference(f, default_opts("oooo"), "plane with nodata oooo");
        const long long n_edge = count_edge_cells(48, 48, p.radii, "oooo", 4);
        check(p.res.diagnostics.n_below_floor_cells < n_edge &&
                  p.res.diagnostics.n_below_floor_cells > 0,
              "plane with nodata: fewer planar cells than without nodata (" +
                  std::to_string(p.res.diagnostics.n_below_floor_cells) + " < " +
                  std::to_string(n_edge) + ")");
    }

    // A constant surface under the OSCILLATION estimator: O = 0, the same
    // edge-rule cells are flagged (flat).
    {
        test_field f = make_empty(40, 44, 1.0);
        for (float& v : f.z) v = 12.5f;
        lsdtt_holder_exponent_options o = default_opts("oooo");
        o.estimator_choice = estimator::oscillation;
        const lsdtt_holder_exponent_result r = compute_holder_exponent(to_raster(f), o);
        const std::vector<int> radii = holder_window_radii(1, 16, 8);
        const long long n_expected = count_edge_cells(40, 44, radii, "oooo", 4);
        bool ok = true;
        for (int rr = 0; rr < 40; ++rr)
            for (int c = 0; c < 44; ++c)
            {
                const bool want = popcount16(edge_mask(rr, c, 40, 44, radii, false, false)) >= 4;
                if (r.below_floor_mask.get_data()[f.idx(rr, c)] != (want ? 1.0f : 0.0f)) ok = false;
            }
        check(ok && r.diagnostics.n_below_floor_cells == n_expected && r.diagnostics.n_alpha_cells == 0,
              "constant surface, oscillation: flat flag at exactly the " +
                  std::to_string(n_expected) + " cells with >= 4 scales inside the grid");
        lsdtt_holder_exponent_options s = default_opts("oooo");
        const lsdtt_holder_exponent_result rs = compute_holder_exponent(to_raster(f), s);
        check(rs.diagnostics.n_below_floor_cells == n_expected,
              "constant surface, second difference: the same cells flagged");
    }
}

// =============================================================================
// parabola
// =============================================================================
void run_parabola()
{
    // --- z = (x - x0)^2, 1-D along the rows, dx = 1 (integers: exact).
    {
        const int n_rows = 8, n_cols = 129, c0 = 64;
        test_field f = make_empty(n_rows, n_cols, 1.0);
        for (int r = 0; r < n_rows; ++r)
            for (int c = 0; c < n_cols; ++c)
                f.z[f.idx(r, c)] = static_cast<float>((c - c0) * (c - c0));
        const lsdtt_holder_exponent_options o = default_opts("popo");
        run_pair p = run_and_reference(f, o, "parabola x^2");
        expect_alpha_everywhere(p, 2.0, "parabola x^2",
                                count_edge_cells(n_rows, n_cols, p.radii, "popo", 4));
        lsdtt_holder_exponent_options oo = o;
        oo.estimator_choice = estimator::oscillation;
        const lsdtt_holder_exponent_result ro = compute_holder_exponent(to_raster(f), oo);
        std::cout << "  parabola x^2, alpha by distance j from the vertex (second_difference | oscillation):\n";
        for (int j : {0, 1, 2, 4, 8, 16, 32, 48})
        {
            const std::size_t i = f.idx(0, c0 + j);
            std::cout << "    j=" << std::setw(2) << j << ": "
                      << fmt(p.res.holder_exponent.get_data()[i], 8) << " | "
                      << (is_out_nodata(ro.holder_exponent, i) ? std::string("nodata")
                                                               : fmt(ro.holder_exponent.get_data()[i], 8))
                      << "\n";
        }
        const double osc32 = ro.holder_exponent.get_data()[f.idx(0, c0 + 32)];
        check(osc32 < 1.5, "parabola: the oscillation alpha 32 cells from the vertex is below 1.5 (" +
                               fmt(osc32, 6) + "), the contrast with second_difference");
    }
    // --- Isotropic paraboloid z = x^2 + y^2: all four normalised differences
    // tie at 2 delta^2.
    {
        const int n = 65, c0 = 32;
        test_field f = make_empty(n, n, 1.0);
        for (int r = 0; r < n; ++r)
            for (int c = 0; c < n; ++c)
                f.z[f.idx(r, c)] = static_cast<float>((c - c0) * (c - c0) + (r - c0) * (r - c0));
        const lsdtt_holder_exponent_options o = default_opts("oooo");
        run_pair p = run_and_reference(f, o, "paraboloid x^2 + y^2");
        expect_alpha_everywhere(p, 2.0, "paraboloid x^2 + y^2",
                                count_edge_cells(n, n, p.radii, "oooo", 4));
        bool d_ok = true;
        for (std::size_t i = 0; i < f.z.size(); ++i)
            for (int k = 0; k < p.ref.K; ++k)
                if (p.ref.mask[i] & (1u << k))
                {
                    const double want = std::log(2.0 * p.radii[k] * p.radii[k]);
                    if (p.ref.lg[i * p.ref.K + k] != want) d_ok = false;
                }
        check(d_ok, "paraboloid: brute-force D = 2 delta^2 exactly at every usable (cell, scale)");
    }
}

// =============================================================================
// cusp
// =============================================================================
// |D2_row| of |x - x0|^h at distance j (cells), lag delta, cell size dx.
double cusp_d(int j, int delta, double h, double dx)
{
    const double v = std::pow((j + delta) * dx, h) + std::pow(std::abs(j - delta) * dx, h) -
                     2.0 * std::pow(j * dx, h);
    return std::fabs(v);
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
        const lsdtt_holder_exponent_options o = default_opts("popo");
        run_pair p = run_and_reference(f, o, label);

        std::cout << "  " << label << ":";
        bool ok = true;
        for (int j : {0, 1, 2, 4, 8, 16, 32})
        {
            for (int side : {1, -1})
            {
                if (j == 0 && side < 0) continue;
                for (int r = 0; r < n_rows; ++r)
                {
                    const std::size_t i = f.idx(r, c0 + side * j);
                    // Closed form over the scales the reference found usable.
                    std::vector<double> xs, ys;
                    for (int k = 0; k < p.ref.K; ++k)
                        if (p.ref.mask[i] & (1u << k))
                        {
                            xs.push_back(std::log(static_cast<double>(p.radii[k])));
                            ys.push_back(std::log(cusp_d(j, p.radii[k], h, dx)));
                        }
                    if (xs.size() < 4) { ok = false; continue; }
                    const double expected = ls_slope(xs, ys);
                    const double a = p.res.holder_exponent.get_data()[i];
                    const double bound = analytic_bound(p.ref, i, p.radii, expected);
                    if (is_out_nodata(p.res.holder_exponent, i) ||
                        !(std::fabs(a - expected) <= bound))
                    {
                        if (ok)
                            std::cout << "\n  FAIL detail j=" << side * j << " alpha " << a
                                      << " expected " << expected << " bound " << bound << "\n";
                        ok = false;
                    }
                    if (r == 0 && side == 1)
                    {
                        std::cout << " j=" << j << ": " << fmt(a, 8) << " (closed form "
                                  << fmt(expected, 8) << ")";
                        if (j == 0)
                        {
                            check(std::fabs(expected - h) < 1e-12, label + ": closed form at x0 is h");
                            check(std::fabs(a - h) <= bound,
                                  label + ": alpha = h at x0 within the float bound (" + fmt(a, 9) + ")");
                        }
                    }
                }
            }
        }
        std::cout << "\n";
        check(ok, label + ": alpha at x0 = h and at distance j = the closed-form slope, within the float bound");
    }
}

// =============================================================================
// ridge
// =============================================================================
void run_ridge()
{
    for (double dx : {1.0, 0.5})
    {
        std::cout << "  ridge z = -y^2 + g x, dx = " << dx << ", alpha on the crest:\n";
        for (double g : {0.0, 1.0 / 16.0, 0.5, 4.0, 32.0, 1024.0})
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
            bool crest_ok = true;
            double a_mid = 0.0;
            for (int c = 16; c <= n - 17; ++c)
            {
                const std::size_t i = f.idx(r0, c);
                const double a = p.res.holder_exponent.get_data()[i];
                if (is_out_nodata(p.res.holder_exponent, i) ||
                    !(std::fabs(a - 2.0) <= analytic_bound(p.ref, i, p.radii, 2.0, true)))
                    crest_ok = false;
                a_mid = a;
            }
            check(crest_ok, label + ": alpha = 2 on the crest within the float bound");
            expect_alpha_everywhere(p, 2.0, label, count_edge_cells(n, n, p.radii, "oooo", 4));
            std::cout << "    g=" << std::setw(9) << g << ": crest alpha " << fmt(a_mid, 10) << "\n";
        }
    }
}

// =============================================================================
// hillslope
// =============================================================================
void run_hillslope()
{
    // Steady 1-D diffusive hillslope from a divide at c0: z = C - x^2 / 64
    // (dx = 1, so z on a 1/64 grid: exact), 128 cells, 64 m of relief per side.
    const int n_rows = 8, n_cols = 129, c0 = 64;
    const float C = 1024.0f;
    {
        test_field f = make_empty(n_rows, n_cols, 1.0);
        for (int r = 0; r < n_rows; ++r)
            for (int c = 0; c < n_cols; ++c)
                f.z[f.idx(r, c)] = C - static_cast<float>((c - c0) * (c - c0)) / 64.0f;
        const lsdtt_holder_exponent_options o = default_opts("popo");
        run_pair p = run_and_reference(f, o, "diffusive hillslope");
        expect_alpha_everywhere(p, 2.0, "diffusive hillslope z = C - x^2/64",
                                count_edge_cells(n_rows, n_cols, p.radii, "popo", 4));
        check(p.res.diagnostics.n_below_floor_cells == 0, "diffusive hillslope: no planar cell");
    }
    // Planar hillslope of the same relief (64 m over 64 cells each side of the
    // divide, |slope| = 1): planar flag everywhere except within delta of the
    // divide, where the kink is seen.
    {
        test_field f = make_empty(n_rows, n_cols, 1.0);
        for (int r = 0; r < n_rows; ++r)
            for (int c = 0; c < n_cols; ++c)
                f.z[f.idx(r, c)] = C - static_cast<float>(std::abs(c - c0));
        const lsdtt_holder_exponent_options o = default_opts("popo");
        run_pair p = run_and_reference(f, o, "planar hillslope");
        // A cell at distance j from the divide sees the kink at the scales
        // delta >= j (D = 2 (delta - j) > 0 for delta > j); the others are planar.
        bool ok = true;
        long long n_planar = 0;
        for (int c = 0; c < n_cols; ++c)
        {
            const int j = std::abs(c - c0);
            const std::uint16_t em = edge_mask(0, c, n_rows, n_cols, p.radii, true, false);
            int n_kink = 0;
            for (int k = 0; k < p.ref.K; ++k)
                if ((em & (1u << k)) && p.radii[k] > j) ++n_kink;
            const bool planar = popcount16(em) >= 4 && n_kink < 4;
            for (int r = 0; r < n_rows; ++r)
            {
                if (p.res.below_floor_mask.get_data()[f.idx(r, c)] != (planar ? 1.0f : 0.0f)) ok = false;
                if (planar) ++n_planar;
            }
        }
        check(ok, "planar hillslope: planar flag where fewer than 4 scales reach past the divide");
        check(n_planar > 0 && p.res.diagnostics.n_below_floor_cells == n_planar,
              "planar hillslope: n_below_floor_cells = " + std::to_string(n_planar));
        std::cout << "  planar hillslope: " << n_planar << " planar cells of " << f.z.size()
                  << ", " << p.res.diagnostics.n_alpha_cells << " with alpha (near the divide)\n";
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
    // default radii {1,...,16}, every cell; the same surfaces as the
    // oscillation estimator's fbm test): mean over seeds of the per-seed median
    // alpha, the seed-to-seed sd, and the standard error (sd / sqrt 20).
    //
    //   H     mean median   sd        SE         oscillation (A3)   variogram H (A3)
    //   0.3   0.406424      0.007539  0.001686   0.547504           0.4031
    //   0.5   0.562355      0.009946  0.002224   0.657527           0.5507
    //   0.7   0.736451      0.01308   0.002924   0.767644           0.6993
    //
    // The variogram column is the oscillation driver's report-only H of the
    // same surfaces over lags 1-16 pixels (the generator's own scaling there).
    // The band is centred on the measured mean, half-width 4 measured standard
    // errors; the ordering of the three means is also asserted. It does not
    // assert alpha ~ H.
    struct fbm_band { double H, measured_mean, measured_se; };
    const std::vector<fbm_band> bands = {
        {0.3, 0.406424, 0.001686},
        {0.5, 0.562355, 0.002224},
        {0.7, 0.736451, 0.002924},
    };
    double previous_mean = -1.0;
    for (const fbm_band& b : bands)
    {
        const double beta = 2.0 * b.H + 2.0;
        std::vector<double> medians;
        for (int seed = 1; seed <= n_seeds; ++seed)
        {
            const lsdtt_raster_cpu dem =
                generate_power_law_fractal_surface_fft(n, n, 1.0, seed, beta, 0.0, 1.0, 0);
            lsdtt_holder_exponent_options o;
            o.estimator_choice = estimator::second_difference;
            o.boundary_conditions = "pppp";
            const lsdtt_holder_exponent_result res = compute_holder_exponent(dem, o);
            std::vector<float> a;
            a.reserve(dem.get_data().size());
            for (std::size_t i = 0; i < res.holder_exponent.get_data().size(); ++i)
                if (res.holder_exponent.get_mask()[i]) a.push_back(res.holder_exponent.get_data()[i]);
            check(a.size() == dem.get_data().size(),
                  "fbm H=" + fmt(b.H) + " seed " + std::to_string(seed) +
                      ": every cell has alpha under pppp (" + std::to_string(a.size()) + ")");
            if (a.empty()) continue;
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
        mean /= static_cast<double>(medians.size());
        double var = 0.0;
        for (double m : medians) var += (m - mean) * (m - mean);
        const double sd = std::sqrt(var / (static_cast<double>(medians.size()) - 1.0));
        const double se = sd / std::sqrt(static_cast<double>(medians.size()));
        const double mn = *std::min_element(medians.begin(), medians.end());
        const double mx = *std::max_element(medians.begin(), medians.end());
        const double tol = 4.0 * b.measured_se;
        std::cout << "  fbm H=" << b.H << " (beta " << beta << "): mean median alpha "
                  << fmt(mean, 6) << " sd " << fmt(sd, 4) << " se " << fmt(se, 4)
                  << " range [" << fmt(mn, 5) << ", " << fmt(mx, 5) << "]; band "
                  << fmt(b.measured_mean, 6) << " +- " << fmt(tol, 4) << "\n";
        check(std::fabs(mean - b.measured_mean) <= tol,
              "fbm H=" + fmt(b.H) + ": mean median alpha within 4 measured standard errors of the measured mean");
        check(mean > previous_mean, "fbm H=" + fmt(b.H) + ": mean median alpha increases with H");
        previous_mean = mean;
    }
    return 0;
#endif
}

// =============================================================================
// threads
// =============================================================================
void run_threads()
{
    test_field f = make_random(97, 83, 11);
    add_planar_block(f, 20, 60, 15, 55);
    add_nodata(f, 12, 4);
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
            check(same_bits(r1.below_floor_mask.get_data(), rt.below_floor_mask.get_data()) &&
                      r1.below_floor_mask.get_mask() == rt.below_floor_mask.get_mask(),
                  l + ": below-floor mask identical");
            check(r1.diagnostics.n_alpha_cells == rt.diagnostics.n_alpha_cells &&
                      r1.diagnostics.n_full_mask_cells == rt.diagnostics.n_full_mask_cells &&
                      r1.diagnostics.n_below_floor_cells == rt.diagnostics.n_below_floor_cells,
                  l + ": diagnostics counts identical");
        }
        o.n_threads = 1;
        run_pair p = run_and_reference(f, o, "threads field " + bc);
        check(p.res.diagnostics.n_below_floor_cells > 0,
              "threads field " + bc + ": the planar block gives planar cells (" +
                  std::to_string(p.res.diagnostics.n_below_floor_cells) + ")");
    }
}

// =============================================================================
// nodata
// =============================================================================
void run_nodata()
{
    const int n = 64;
    test_field clean = make_random(n, n, 21);
    add_planar_block(clean, 30, 56, 6, 30);
    test_field f = clean;
    f.nodata[f.idx(20, 20)] = 1;
    f.nodata[f.idx(40, 45)] = 2;
    for (int r = 10; r < 12; ++r)
        for (int c = 50; c < 53; ++c)
            f.nodata[f.idx(r, c)] = 3;
    f.nodata[f.idx(2, 61)] = 2;
    f.nodata[f.idx(62, 1)] = 1;
    f.nodata[f.idx(43, 18)] = 2;   // inside the planar block
    long long n_nd = 0;
    for (auto v : f.nodata) if (v) ++n_nd;

    for (const std::string bc : {"oooo", "pppp"})
    {
        const lsdtt_holder_exponent_options o = default_opts(bc);
        run_pair p = run_and_reference(f, o, "nodata " + bc);
        run_pair pc = run_and_reference(clean, o, "nodata clean " + bc);

        long long n_same_set = 0, n_same = 0, n_changed = 0;
        for (std::size_t i = 0; i < f.z.size(); ++i)
        {
            if (f.nodata[i]) continue;
            if (p.ref.mask[i] == pc.ref.mask[i])
            {
                ++n_same_set;
                if (p.res.usable_scale_mask[i] == pc.res.usable_scale_mask[i] &&
                    std::memcmp(&p.res.holder_exponent.get_data()[i],
                                &pc.res.holder_exponent.get_data()[i], sizeof(float)) == 0)
                    ++n_same;
            }
            else ++n_changed;
        }
        check(n_same_set > 0 && n_same == n_same_set,
              "nodata " + bc + ": alpha bitwise unchanged at all " + std::to_string(n_same_set) +
                  " cells whose usable scales are unchanged");
        check(n_changed > 0, "nodata " + bc + ": nodata removes scales at " +
                                 std::to_string(n_changed) + " cells");

        bool in_out = true;
        for (std::size_t i = 0; i < f.z.size(); ++i)
            if (f.nodata[i] &&
                (!is_out_nodata(p.res.holder_exponent, i) || !is_out_nodata(p.res.fit_r2, i) ||
                 !is_out_nodata(p.res.below_floor_mask, i) || p.res.usable_scale_mask[i] != 0))
                in_out = false;
        check(in_out, "nodata " + bc + ": every nodata input cell is nodata in alpha, r^2 and the below-floor raster");
        check(p.res.diagnostics.n_input_valid_cells == static_cast<long long>(f.z.size()) - n_nd,
              "nodata " + bc + ": diagnostics.n_input_valid_cells");
    }

    test_field all = make_random(20, 20, 5);
    for (auto& v : all.nodata) v = 2;
    const lsdtt_holder_exponent_result r = compute_holder_exponent(to_raster(all), default_opts("oooo"));
    check(r.diagnostics.n_alpha_cells == 0 && r.diagnostics.n_input_valid_cells == 0 &&
              r.diagnostics.n_below_floor_cells == 0,
          "nodata: all-nodata DEM gives no alpha and no planar cell");
}

// =============================================================================
// affine
// =============================================================================
void run_affine()
{
    const int n_rows = 61, n_cols = 57;
    test_field f = make_empty(n_rows, n_cols, 1.0);
    std::mt19937 rng(31);
    std::uniform_int_distribution<int> v(-256, 256);
    for (int r = 0; r < n_rows; ++r)
        for (int c = 0; c < n_cols; ++c)
            f.z[f.idx(r, c)] = static_cast<float>(v(rng) / 16.0 + 0.25 * c);
    add_planar_block(f, 5, 30, 5, 30);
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
                      same_bits(r.fit_r2.get_data(), base.res.fit_r2.get_data()) &&
                      r.usable_scale_mask == base.res.usable_scale_mask &&
                      same_bits(r.below_floor_mask.get_data(), base.res.below_floor_mask.get_data()),
                  "affine " + bc + ": z + " + fmt(c) + " gives bitwise the same alpha, r^2, mask and planar flags");
        }
        const std::vector<double> xc = centred_abscissae(base.radii);
        for (double k : {4.0, 3.0, 0.5})
        {
            test_field g = f;
            for (float& z : g.z) z = static_cast<float>(z * k);
            run_pair pk = run_and_reference(g, o, "affine " + fmt(k) + " z " + bc);
            bool ok = pk.res.usable_scale_mask == base.res.usable_scale_mask &&
                      pk.res.diagnostics.n_below_floor_cells == base.res.diagnostics.n_below_floor_cells;
            double max_diff = 0.0;
            for (std::size_t i = 0; i < f.z.size(); ++i)
            {
                if (is_out_nodata(base.res.holder_exponent, i))
                {
                    if (!is_out_nodata(pk.res.holder_exponent, i)) ok = false;
                    continue;
                }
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
// below_floor_oscillation
// =============================================================================
void run_below_floor_oscillation()
{
    // A random field with a constant block (O = 0 for windows inside it) and
    // nodata of all kinds.
    test_field f = make_random(70, 66, 61);
    for (int r = 15; r < 55; ++r)
        for (int c = 10; c < 50; ++c)
            f.z[f.idx(r, c)] = 3.0f;
    add_nodata(f, 62, 3);
    const std::vector<int> radii = holder_window_radii(1, 16, 8);
    auto wrap = [](int i, int m) { return ((i % m) + m) % m; };

    for (const std::string bc : {"oooo", "pppp"})
    {
        const bool pr = bc_periodic_rows(bc), pcl = bc_periodic_cols(bc);
        // Brute force: available = window inside the non-periodic edges and free
        // of nodata; usable = also O > floor.
        std::vector<std::uint8_t> below(f.z.size(), 0);
        long long n_below = 0;
        for (int r = 0; r < f.n_rows; ++r)
            for (int c = 0; c < f.n_cols; ++c)
            {
                if (f.nodata[f.idx(r, c)]) continue;
                int n_av = 0, n_us = 0;
                for (int d : radii)
                {
                    if (!pr && (r - d < 0 || r + d > f.n_rows - 1)) continue;
                    if (!pcl && (c - d < 0 || c + d > f.n_cols - 1)) continue;
                    bool nd = false;
                    float hi = -std::numeric_limits<float>::infinity();
                    float lo = std::numeric_limits<float>::infinity();
                    for (int rr = r - d; rr <= r + d && !nd; ++rr)
                        for (int cc = c - d; cc <= c + d; ++cc)
                        {
                            const std::size_t j = f.idx(pr ? wrap(rr, f.n_rows) : rr,
                                                        pcl ? wrap(cc, f.n_cols) : cc);
                            if (f.nodata[j]) { nd = true; break; }
                            hi = std::max(hi, f.z[j]);
                            lo = std::min(lo, f.z[j]);
                        }
                    if (nd) continue;
                    ++n_av;
                    if (static_cast<double>(hi) - static_cast<double>(lo) > 1.0e-6) ++n_us;
                }
                if (n_av >= 4 && n_us < 4) { below[f.idx(r, c)] = 1; ++n_below; }
            }

        lsdtt_holder_exponent_options o;
        o.boundary_conditions = bc;
        o.compute_fit_r2 = true;
        o.compute_below_floor_mask = true;
        o.n_threads = 3;
        const lsdtt_holder_exponent_result with = compute_holder_exponent(to_raster(f), o);
        check(below_mask_matches(with, f, below),
              "oscillation " + bc + ": below-floor raster equals the brute-force window flags");
        check(with.diagnostics.n_below_floor_cells == n_below && n_below > 0,
              "oscillation " + bc + ": n_below_floor_cells = brute-force count " + std::to_string(n_below));
        std::cout << "  oscillation " << bc << ": " << n_below << " flat cells of "
                  << f.z.size() << "\n";

        for (estimator e : {estimator::oscillation, estimator::second_difference})
        {
            lsdtt_holder_exponent_options a = o;
            a.estimator_choice = e;
            const lsdtt_holder_exponent_result r1 = compute_holder_exponent(to_raster(f), a);
            a.compute_below_floor_mask = false;
            const lsdtt_holder_exponent_result r0 = compute_holder_exponent(to_raster(f), a);
            const std::string l = holder_estimator_name(e) + " " + bc;
            check(same_bits(r0.holder_exponent.get_data(), r1.holder_exponent.get_data()) &&
                      same_bits(r0.fit_r2.get_data(), r1.fit_r2.get_data()),
                  l + ": alpha and r^2 bitwise unchanged by compute_below_floor_mask");
            check(r0.below_floor_mask.get_data().empty() && !r1.below_floor_mask.get_data().empty(),
                  l + ": the below-floor raster is returned only when requested");
            check(r0.diagnostics.n_below_floor_cells == r1.diagnostics.n_below_floor_cells,
                  l + ": n_below_floor_cells computed either way");
        }
    }

    // Estimator names round-trip; an unknown name is refused.
    check(holder_estimator_from_name("oscillation") == estimator::oscillation &&
              holder_estimator_from_name("second_difference") == estimator::second_difference &&
              holder_estimator_name(estimator::second_difference) == "second_difference",
          "estimator names round-trip");
    bool threw = false;
    std::string msg;
    try { (void)holder_estimator_from_name("wavelet"); }
    catch (const std::invalid_argument& e) { threw = true; msg = e.what(); }
    check(threw && msg.find("holder_estimator_algorithm_choice must be one of: oscillation, "
                            "second_difference (got \"wavelet\")") != std::string::npos,
          "unknown estimator name refused with the option and allowed values named");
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
        // The oscillation estimator's performance construction: plane plus noise.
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
        for (estimator e : {estimator::oscillation, estimator::second_difference})
            for (int t : {1, 4})
            {
                lsdtt_holder_exponent_options o;
                o.estimator_choice = e;
                o.n_threads = t;
                const lsdtt_holder_exponent_result res = compute_holder_exponent(dem, o);
                const auto& d = res.diagnostics;
                std::cout << "performance " << holder_estimator_name(e) << " " << n << "x" << n
                          << " (" << static_cast<double>(n) * n << " cells), K = "
                          << d.radii_pixels.size() << ", threads " << t << "\n";
                std::cout << "  setup " << fmt(d.setup_seconds, 4) << " s\n";
                for (std::size_t k = 0; k < d.radii_pixels.size(); ++k)
                    std::cout << "  scale " << k << " (delta " << d.radii_pixels[k] << "): "
                              << fmt(d.scale_seconds[k], 4) << " s\n";
                std::cout << "  fit " << fmt(d.fit_seconds, 4) << " s\n";
                std::cout << "  total " << fmt(d.total_seconds, 4) << " s ("
                          << fmt(1e9 * d.total_seconds / (static_cast<double>(n) * n), 4)
                          << " ns per cell), " << d.n_alpha_cells << " cells given alpha\n";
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
        if (mode == "plane")               run_plane();
        else if (mode == "parabola")       run_parabola();
        else if (mode == "cusp")           run_cusp();
        else if (mode == "ridge")          run_ridge();
        else if (mode == "hillslope")      run_hillslope();
        else if (mode == "fbm")
        {
            const int rc = run_fbm();
            if (rc == 77) return 77;
        }
        else if (mode == "threads")        run_threads();
        else if (mode == "nodata")         run_nodata();
        else if (mode == "affine")         run_affine();
        else if (mode == "fit_paths")      run_fit_paths();
        else if (mode == "below_floor_oscillation") run_below_floor_oscillation();
        else if (mode == "performance")
        {
            std::vector<int> sizes;
            for (int a = 2; a < argc; ++a) sizes.push_back(std::stoi(argv[a]));
            if (sizes.empty()) sizes = {3200};
            return run_performance(sizes);
        }
        else
        {
            std::cerr << "Usage: lsdtt-test-spectral-analysis-holder-second-difference "
                         "<plane|parabola|cusp|ridge|hillslope|fbm|threads|nodata|affine|"
                         "fit_paths|below_floor_oscillation|performance [sizes...]>\n";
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
