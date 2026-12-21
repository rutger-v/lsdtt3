// test_void_fill.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Void filling (src/cpu/lsdtt_raster_nodata_filling_cpu):
//
//   * regression: fill_interior_nodata (laplacian and iterative_weighted_average)
//     output hashes on in-memory synthetic DEMs (laplacian re-pinned
//     2026-12-06 for the double CG without restart); the same through
//     apply_interior_nodata_method, which still refuses the new method names;
//   * fill_voids(laplacian | iterative_weighted_average) == fill_interior_nodata;
//   * delta_surface: constant and linear offsets (exact for interior voids,
//     bounded for an edge void), a +30 m rim outlier (robust vs plain delta),
//     rim cells with no secondary solved; secondary_direct's step of exactly c;
//   * the sea flood (nodata / ~0 m secondary, salt pan, estuary), sea and land
//     mask overrides; flat_minimum; an all-void primary; secondary gaps;
//   * refusals (scope all, missing secondary, grid mismatch) and code counts.
//
// All data are synthetic and built in memory; no fixture files.
//
// Usage:
//   lsdtt-test-void-fill                 run every check
//   lsdtt-test-void-fill --print-hashes  print the regression hashes and exit
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_nodata_filling_cpu.hpp"

using namespace lsdtt;

namespace {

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
    else
    {
        std::cout << "ok:   " << what << "\n";
    }
}

constexpr double k_nodata = -9999.0;
constexpr double k_pi     = 3.14159265358979323846;

lsdtt_raster_meta make_meta(int nrows, int ncols, double cell = 10.0)
{
    lsdtt_raster_meta m;
    m.n_rows        = nrows;
    m.n_cols        = ncols;
    m.cell_size     = cell;
    m.x_min         = 500000.0;
    m.y_min         = 4100000.0;
    m.no_data_value = k_nodata;
    return m;
}

// Tilted plane plus sinusoid; every cell valid.
std::vector<float> plane_sinusoid(int nrows, int ncols, double cell)
{
    std::vector<float> z(static_cast<std::size_t>(nrows) * ncols);
    for (int r = 0; r < nrows; ++r)
        for (int c = 0; c < ncols; ++c)
            z[static_cast<std::size_t>(r) * ncols + c] = static_cast<float>(
                1000.0 + 0.3 * c * cell - 0.2 * r * cell +
                15.0 * std::sin(2.0 * k_pi * c / 37.0) * std::cos(2.0 * k_pi * r / 23.0));
    return z;
}

lsdtt_raster_cpu make_raster(std::vector<float> z, const std::vector<uint8_t>& is_void,
                             const lsdtt_raster_meta& meta)
{
    std::vector<uint8_t> mask(z.size(), uint8_t{1});
    for (std::size_t i = 0; i < z.size(); ++i)
    {
        if (is_void[i])
        {
            z[i]    = static_cast<float>(meta.no_data_value);
            mask[i] = 0;
        }
    }
    return lsdtt_raster_cpu(std::move(z), std::move(mask), meta);
}

// FNV-1a 64 over the raw float bytes then the mask bytes.
std::uint64_t fnv1a(const lsdtt_raster_cpu& r)
{
    std::uint64_t h = 1469598103934665603ULL;
    auto eat = [&](const unsigned char* p, std::size_t n) {
        for (std::size_t i = 0; i < n; ++i)
        {
            h ^= p[i];
            h *= 1099511628211ULL;
        }
    };
    eat(reinterpret_cast<const unsigned char*>(r.get_data().data()),
        r.get_data().size() * sizeof(float));
    eat(r.get_mask().data(), r.get_mask().size());
    return h;
}

std::string hex(std::uint64_t v)
{
    std::ostringstream os;
    os << "0x" << std::hex << std::setw(16) << std::setfill('0') << v;
    return os.str();
}

// -----------------------------------------------------------------------------
// Regression DEMs
// -----------------------------------------------------------------------------

// A: 128 x 128 plane + sinusoid; a disc void of radius 20 px, a 3-px-wide strip,
// a 5 x 5 square, and an edge-connected notch that must stay nodata.
lsdtt_raster_cpu regression_dem_a()
{
    const int n = 128;
    const lsdtt_raster_meta meta = make_meta(n, n);
    std::vector<uint8_t> v(static_cast<std::size_t>(n) * n, 0);
    for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c)
        {
            const double dr = r - 60.0, dc = c - 60.0;
            bool hole = dr * dr + dc * dc <= 20.0 * 20.0;
            hole = hole || (r >= 100 && r <= 102 && c >= 20 && c <= 90);
            hole = hole || (r >= 15 && r <= 19 && c >= 100 && c <= 104);
            hole = hole || (r >= 30 && r <= 40 && c <= 4);
            v[static_cast<std::size_t>(r) * n + c] = hole ? 1 : 0;
        }
    return make_raster(plane_sinusoid(n, n, meta.cell_size), v, meta);
}

// B: 40 x 57, steeper; a diagonal void, an L-shaped void and single-pixel holes.
lsdtt_raster_cpu regression_dem_b()
{
    const int nr = 40, nc = 57;
    const lsdtt_raster_meta meta = make_meta(nr, nc, 2.0);
    std::vector<float> z(static_cast<std::size_t>(nr) * nc);
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
            z[static_cast<std::size_t>(r) * nc + c] = static_cast<float>(
                250.0 + 3.1 * c - 1.7 * r + 0.05 * (c - 28) * (c - 28) +
                4.0 * std::sin(0.4 * r + 0.25 * c));
    std::vector<uint8_t> v(z.size(), 0);
    for (int k = 0; k < 18; ++k)
        for (int w = 0; w < 2; ++w)
            v[static_cast<std::size_t>(8 + k) * nc + 10 + k + w] = 1;
    for (int r = 20; r <= 32; ++r) v[static_cast<std::size_t>(r) * nc + 40] = 1;
    for (int c = 40; c <= 50; ++c) v[static_cast<std::size_t>(32) * nc + c] = 1;
    v[static_cast<std::size_t>(5) * nc + 50]  = 1;
    v[static_cast<std::size_t>(35) * nc + 5]  = 1;
    v[static_cast<std::size_t>(2) * nc + 2]   = 1;
    return make_raster(std::move(z), v, meta);
}

struct hash_case
{
    const char*        name;
    int                dem;      // 0 = A, 1 = B
    nodata_fill_method method;
    std::uint64_t      pinned;
};

// iterative_weighted_average: pinned 2026-12-05 from fill_interior_nodata as it
// stood before work package C1, built Release in build_c1.
// laplacian: re-pinned 2026-12-06 when fill_interior_nodata moved from the
// float CG with a restart every 50 iterations (which stalls at max_iter on a
// ~1000 px void) to the double CG without restart. Against the old pins
// (A 0x5b783837182f3074, B 0x71dbed8819a4f99f), measured at -O3: DEM A 1409
// cells changed, max |diff| 2.1e-3 m (mean 5.2e-4 m); DEM B 26 cells,
// max 6.1e-5 m.
const hash_case k_hash_cases[] = {
    {"A laplacian",                  0, nodata_fill_method::laplacian,                  0x59605c0dd1c76b03ULL},
    {"A iterative_weighted_average", 0, nodata_fill_method::iterative_weighted_average, 0x589cc04143054b9dULL},
    {"B laplacian",                  1, nodata_fill_method::laplacian,                  0x3100ab11f9d2318aULL},
    {"B iterative_weighted_average", 1, nodata_fill_method::iterative_weighted_average, 0x9483811a1d5bb03fULL},
};

lsdtt_raster_cpu regression_dem(int which)
{
    return which == 0 ? regression_dem_a() : regression_dem_b();
}

void test_regression_hashes(bool print_only)
{
    for (const hash_case& hc : k_hash_cases)
    {
        const lsdtt_raster_cpu dem = regression_dem(hc.dem);
        const lsdtt_raster_cpu out = fill_interior_nodata(dem, hc.method, 10000, 1e-6f, 1);
        const std::uint64_t h = fnv1a(out);
        std::cout << "HASH " << hc.name << " " << hex(h) << "\n";
        if (!print_only)
            check(h == hc.pinned, std::string("regression hash ") + hc.name +
                                  " = " + hex(h) + " (pinned " + hex(hc.pinned) + ")");
    }
}

// apply_interior_nodata_method (the 25 analysis CLIs) goes through the same
// solver: its output carries the same pinned hash, and the new method
// names are still refused with the existing message.
void test_apply_interior_nodata_method()
{
    for (int which = 0; which < 2; ++which)
    {
        lsdtt_raster_cpu dem = regression_dem(which);
        apply_interior_nodata_method(dem, "fill", "laplacian", 10000, 1);
        const std::uint64_t pinned = which == 0 ? k_hash_cases[0].pinned : k_hash_cases[2].pinned;
        check(fnv1a(dem) == pinned,
              std::string("apply_interior_nodata_method laplacian hash on DEM ") +
              (which == 0 ? "A" : "B") + " = " + hex(fnv1a(dem)));
    }
    for (const char* name : {"delta_surface", "secondary_direct", "flat_minimum"})
    {
        lsdtt_raster_cpu dem = regression_dem(1);
        std::string msg;
        try { apply_interior_nodata_method(dem, "fill", name, 100, 1); }
        catch (const std::invalid_argument& e) { msg = e.what(); }
        check(msg == std::string("nodata_fill_method_choice must be laplacian or "
                                 "iterative_weighted_average, not '") + name + "'",
              std::string("apply_interior_nodata_method refuses ") + name +
              " with the existing message: " + msg);
    }
}

// =============================================================================
// fill_voids
// =============================================================================

bool same_bits(const lsdtt_raster_cpu& a, const lsdtt_raster_cpu& b)
{
    return a.get_data().size() == b.get_data().size() &&
           std::memcmp(a.get_data().data(), b.get_data().data(),
                       a.get_data().size() * sizeof(float)) == 0 &&
           a.get_mask() == b.get_mask();
}

// The counts add up to n_void and match the code raster; valid primary cells
// are unchanged; filled cells are valid, left and sea cells are nodata.
void check_counts(const lsdtt_void_fill_result& res, const lsdtt_raster_cpu& primary,
                  const std::string& name)
{
    std::int64_t n[7] = {0, 0, 0, 0, 0, 0, 0};
    bool other_code = false, valid_changed = false, mask_wrong = false;
    const int nr = primary.n_rows(), nc = primary.n_cols();
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
        {
            const uint8_t code = res.code(r, c);
            if (code > 6) { other_code = true; continue; }
            ++n[code];
            const std::size_t i = static_cast<std::size_t>(r) * nc + c;
            const bool pvalid = primary.get_mask()[i] != 0;
            if ((code == 0) != pvalid) other_code = true;
            if (code == 0 && std::memcmp(&res.filled.get_data()[i], &primary.get_data()[i],
                                         sizeof(float)) != 0)
                valid_changed = true;
            const bool want_valid = code != 4 && code != 6;
            if ((res.filled.get_mask()[i] != 0) != want_valid) mask_wrong = true;
            if (!want_valid && res.filled.get_data()[i] != static_cast<float>(k_nodata))
                mask_wrong = true;
        }
    const std::int64_t n_void = n[1] + n[2] + n[3] + n[4] + n[5] + n[6];
    check(!other_code && n_void == res.n_void &&
          res.n_void == res.n_filled_algorithmic + res.n_filled_secondary +
                        res.n_flat_minimum + res.n_left + res.n_sea &&
          res.n_filled_algorithmic == n[1] && res.n_secondary_delta == n[2] &&
          res.n_secondary_direct == n[3] && res.n_left == n[4] &&
          res.n_flat_minimum == n[5] && res.n_sea == n[6] &&
          res.n_filled_secondary == n[2] + n[3],
          name + ": counts sum to n_void = " + std::to_string(res.n_void) +
          " and match the code raster (1:" + std::to_string(n[1]) + " 2:" +
          std::to_string(n[2]) + " 3:" + std::to_string(n[3]) + " 4:" +
          std::to_string(n[4]) + " 5:" + std::to_string(n[5]) + " 6:" +
          std::to_string(n[6]) + ")");
    check(!valid_changed, name + ": valid primary cells unchanged");
    check(!mask_wrong, name + ": output mask valid exactly where filled");
}

std::int64_t count_code(const lsdtt_void_fill_result& res, uint8_t code)
{
    std::int64_t n = 0;
    for (uint8_t v : res.code.get_vector()) n += v == code;
    return n;
}

// The analytic-test world: 64 x 64 at 10 m, truth = plane + sinusoid.
constexpr int k_n = 64;

std::vector<float> truth64() { return plane_sinusoid(k_n, k_n, 10.0); }

std::size_t idx(int r, int c) { return static_cast<std::size_t>(r) * k_n + c; }

bool in_disc(int r, int c, double r0, double c0, double rad)
{
    return (r - r0) * (r - r0) + (c - c0) * (c - c0) <= rad * rad;
}

// Interior disc void of radius 10 at (32, 32).
std::vector<uint8_t> disc_void()
{
    std::vector<uint8_t> v(static_cast<std::size_t>(k_n) * k_n, 0);
    for (int r = 0; r < k_n; ++r)
        for (int c = 0; c < k_n; ++c)
            v[idx(r, c)] = in_disc(r, c, 32, 32, 10) ? 1 : 0;
    return v;
}

lsdtt_raster_cpu raster_from(const std::vector<float>& z, const std::vector<uint8_t>* is_void = nullptr)
{
    const lsdtt_raster_meta meta = make_meta(k_n, k_n);
    std::vector<uint8_t> none(z.size(), 0);
    return make_raster(z, is_void ? *is_void : none, meta);
}

// Max |filled - truth| over cells with the given code.
double max_err(const lsdtt_void_fill_result& res, const std::vector<float>& truth,
               uint8_t code)
{
    double e = 0.0;
    for (std::size_t i = 0; i < truth.size(); ++i)
        if (res.code.get_vector()[i] == code)
            e = std::max(e, std::abs(static_cast<double>(res.filled.get_data()[i]) - truth[i]));
    return e;
}

lsdtt_void_fill_options opts(const std::string& method, const std::string& scope = "interior")
{
    lsdtt_void_fill_options o;
    o.method    = method;
    o.scope     = scope;
    o.n_threads = 1;
    return o;
}

// fill_voids(laplacian | iterative_weighted_average, no secondary, no masks)
// is fill_interior_nodata, bit for bit; the edge notch of DEM A stays nodata.
void test_fill_voids_matches_fill_interior_nodata()
{
    for (int which = 0; which < 2; ++which)
        for (const char* m : {"laplacian", "iterative_weighted_average"})
        {
            const lsdtt_raster_cpu dem = regression_dem(which);
            const lsdtt_raster_cpu ref = fill_interior_nodata(
                dem, parse_nodata_fill_method(m), 10000, 1e-6f, 1);
            const lsdtt_void_fill_result res = fill_voids(dem, nullptr, nullptr, nullptr, opts(m));
            const std::string name = std::string("fill_voids ") + m + " on DEM " + (which ? "B" : "A");
            check(same_bits(res.filled, ref), name + " == fill_interior_nodata bitwise");
            check_counts(res, dem, name);
            if (which == 0)
                check(res.n_left == 55 && res.n_filled_algorithmic == 1495,
                      name + ": edge notch (55 cells) left as code 4, 1495 filled, got " +
                      std::to_string(res.n_left) + " / " + std::to_string(res.n_filled_algorithmic));
        }

    // Thread count does not change the result (the only threaded pass is
    // iterative_weighted_average, which writes per cell).
    const lsdtt_raster_cpu dem = regression_dem(0);
    lsdtt_void_fill_options o1 = opts("iterative_weighted_average");
    lsdtt_void_fill_options o4 = o1;
    o4.n_threads = 4;
    check(same_bits(fill_voids(dem, nullptr, nullptr, nullptr, o1).filled,
                    fill_voids(dem, nullptr, nullptr, nullptr, o4).filled),
          "iterative_weighted_average: 1 thread == 4 threads bitwise");
}

// secondary = primary + c: delta_surface recovers the primary in an interior
// void. Tolerance 1e-3 m: the secondary is rounded to float (spacing 6e-5 m at
// ~1000 m) and so is the fill, so a few float spacings, not solver error, is
// what is left.
void test_constant_offset()
{
    const std::vector<float> truth = truth64();
    std::vector<float> s(truth.size());
    for (std::size_t i = 0; i < s.size(); ++i) s[i] = truth[i] + 7.5f;
    const std::vector<uint8_t> v = disc_void();
    const lsdtt_raster_cpu prim = raster_from(truth, &v);
    const lsdtt_raster_cpu sec  = raster_from(s);
    const lsdtt_void_fill_result res = fill_voids(prim, &sec, nullptr, nullptr, opts("delta_surface"));
    const double e = max_err(res, truth, 2);
    std::cout << "MEASURED constant offset: max |fill - truth| = " << e
              << " m, rim " << res.n_rim << ", rejected " << res.n_rim_rejected
              << ", CG " << res.solver_iterations << " it\n";
    check(res.n_secondary_delta == count_code(res, 2) && res.n_secondary_delta > 300 &&
          res.n_left == 0 && res.n_sea == 0,
          "constant offset: every void cell filled by secondary + delta");
    check(e <= 1e-3, "constant offset: max |fill - truth| = " + std::to_string(e) + " <= 1e-3 m");
    check(res.n_rim_rejected == 0, "constant offset: no rim cell rejected (MAD floor)");
    check(std::abs(res.rim_delta_median + 7.5) < 1e-3, "constant offset: rim delta median = -7.5");
    check_counts(res, prim, "constant offset");
}

// secondary = primary + a*col + b*row + c0. delta is linear, so harmonic under
// the 8-neighbour operator: with delta_ring_pixels = 0 the interior fill is
// exact to float rounding and solver tolerance. The ring median (ring 2) is
// biased next to the void because the ring is one-sided there; that error is
// measured and bounded by |grad delta| x ring radius.
std::vector<float> linear_secondary(const std::vector<float>& truth, double a, double b, double c0)
{
    std::vector<float> s(truth.size());
    for (int r = 0; r < k_n; ++r)
        for (int c = 0; c < k_n; ++c)
            s[idx(r, c)] = static_cast<float>(truth[idx(r, c)] + a * c + b * r + c0);
    return s;
}

void test_linear_offset()
{
    const double a = 0.3, b = -0.2, c0 = 4.0;
    const std::vector<float> truth = truth64();
    const std::vector<float> s = linear_secondary(truth, a, b, c0);
    const std::vector<uint8_t> v = disc_void();
    const lsdtt_raster_cpu prim = raster_from(truth, &v);
    const lsdtt_raster_cpu sec  = raster_from(s);

    lsdtt_void_fill_options o = opts("delta_surface");
    o.delta_ring_pixels = 0;
    const lsdtt_void_fill_result res = fill_voids(prim, &sec, nullptr, nullptr, o);
    const double e0 = max_err(res, truth, 2);
    std::cout << "MEASURED linear offset, ring 0: max |fill - truth| = " << e0 << " m, CG "
              << res.solver_iterations << " it, rel residual " << res.solver_residual << "\n";
    check(e0 <= 2e-3, "linear offset, interior void, ring 0: exact to 2e-3 m (got " +
                      std::to_string(e0) + ")");
    check(res.n_rim_rejected == 0, "linear offset ring 0: no rim cell rejected");
    check_counts(res, prim, "linear offset ring 0");

    // Float instance, no restart (the C2 switches) still solves it.
    lsdtt_void_fill_options of = o;
    of.solver_detail.use_double       = false;
    of.solver_detail.restart_interval = 0;
    const double ef = max_err(fill_voids(prim, &sec, nullptr, nullptr, of), truth, 2);
    std::cout << "MEASURED linear offset, ring 0, float CG no restart: max err = " << ef << " m\n";
    check(ef <= 1e-2, "linear offset: float CG instance without restart within 1e-2 m");

    const lsdtt_void_fill_result res2 = fill_voids(prim, &sec, nullptr, nullptr, opts("delta_surface"));
    const double e2 = max_err(res2, truth, 2);
    const double bound = std::sqrt(a * a + b * b) * 2.0;
    std::cout << "MEASURED linear offset, ring 2: max |fill - truth| = " << e2
              << " m (bound |grad| x 2 px = " << bound << " m)\n";
    check(e2 <= bound, "linear offset, ring 2: error bounded by |grad delta| x ring");

    // Edge void, scope all: the zero-flux raster edge breaks exactness. By the
    // maximum principle delta stays within the range of the accepted rim
    // deltas, so |fill - truth| <= that range.
    std::vector<uint8_t> ve(truth.size(), 0);
    for (int r = 20; r < 40; ++r)
        for (int c = 0; c < 8; ++c) ve[idx(r, c)] = 1;
    const lsdtt_raster_cpu prim_e = raster_from(truth, &ve);
    lsdtt_void_fill_options oe = opts("delta_surface", "all");
    oe.delta_ring_pixels = 0;
    const lsdtt_void_fill_result re = fill_voids(prim_e, &sec, nullptr, nullptr, oe);
    double dmin = 1e30, dmax = -1e30;
    for (int r = 0; r < k_n; ++r)
        for (int c = 0; c < k_n; ++c)
        {
            if (ve[idx(r, c)]) continue;
            bool rim = false;
            for (int dr = -1; dr <= 1; ++dr)
                for (int dc = -1; dc <= 1; ++dc)
                {
                    const int rr = r + dr, cc = c + dc;
                    if (rr >= 0 && rr < k_n && cc >= 0 && cc < k_n && ve[idx(rr, cc)]) rim = true;
                }
            if (!rim) continue;
            const double d = -(a * c + b * r + c0);
            dmin = std::min(dmin, d);
            dmax = std::max(dmax, d);
        }
    const double ee = max_err(re, truth, 2);
    std::cout << "MEASURED linear offset, edge void, scope all: max |fill - truth| = " << ee
              << " m (rim delta range " << dmax - dmin << " m)\n";
    check(re.n_secondary_delta == 160 && re.n_left == 0,
          "linear offset edge void scope all: all 160 cells filled by secondary + delta");
    check(ee <= (dmax - dmin) + 1e-3, "linear offset edge void: error within the rim delta range");
    check_counts(re, prim_e, "linear offset edge void");
}

// One rim cell with a +30 m secondary (canopy). The robust delta (ring 2,
// 3-MAD cut) ignores it; a plain 1-pixel delta (ring 0, no cut) does not.
void test_rim_outlier()
{
    const std::vector<float> truth = truth64();
    std::vector<float> s(truth.size());
    for (std::size_t i = 0; i < s.size(); ++i) s[i] = truth[i] + 5.0f;
    // (32, 21) is valid and 8-adjacent to the disc void (32, 22).
    s[idx(32, 21)] += 30.0f;
    const std::vector<uint8_t> v = disc_void();
    const lsdtt_raster_cpu prim = raster_from(truth, &v);
    const lsdtt_raster_cpu sec  = raster_from(s);

    const lsdtt_void_fill_result robust = fill_voids(prim, &sec, nullptr, nullptr, opts("delta_surface"));
    lsdtt_void_fill_options plain_o = opts("delta_surface");
    plain_o.delta_ring_pixels  = 0;
    plain_o.delta_outlier_mads = 0.0;
    const lsdtt_void_fill_result plain = fill_voids(prim, &sec, nullptr, nullptr, plain_o);
    lsdtt_void_fill_options cut_o = opts("delta_surface");
    cut_o.delta_ring_pixels = 0;
    const lsdtt_void_fill_result cut = fill_voids(prim, &sec, nullptr, nullptr, cut_o);

    const double er = max_err(robust, truth, 2);
    const double ep = max_err(plain, truth, 2);
    const double ec = max_err(cut, truth, 2);
    std::cout << "MEASURED rim outlier +30 m: robust (ring 2, 3 MAD) max err = " << er
              << " m; plain (ring 0, no cut) max err = " << ep
              << " m; ring 0 with the 3-MAD cut max err = " << ec
              << " m (rejected " << cut.n_rim_rejected << ")\n";
    check(er <= 1e-3, "rim outlier: robust delta ignores it (max err <= 1e-3 m)");
    check(ep >= 1.0, "rim outlier: plain 1-pixel delta does not (max err >= 1 m)");
    check(cut.n_rim_rejected == 1 && ec <= 1e-3,
          "rim outlier: ring 0 + MAD cut rejects exactly that cell, which is then solved");
    check_counts(robust, prim, "rim outlier robust");
}

// A delta that trends steeply along a long void (Simon, 2026-12-06: the rim
// cut is a moving-window median). Strip void rows 30-33, cols 4-59; delta =
// A exp(x / L) cos(y / L) (harmonic in the continuum; L = 8 px, so it grows
// ~e^7 along the strip, to ~20 m at the east end). One median and MAD for the
// whole void put the east end beyond 3 MADs and reject it; the window (100 m
// = 10 px here) compares each rim cell with its neighbours along the rim.
void test_rim_trend_window()
{
    const std::vector<float> truth = truth64();
    std::vector<float> s(truth.size());
    std::vector<uint8_t> v(truth.size(), 0);
    const double L = 8.0, A = 20.0 / std::exp(56.0 / L);
    for (int r = 0; r < k_n; ++r)
        for (int c = 0; c < k_n; ++c)
        {
            const double d = A * std::exp((c - 4) / L) * std::cos((r - 31.5) / L);
            s[idx(r, c)] = static_cast<float>(truth[idx(r, c)] - d);   // primary - secondary = d
            if (r >= 30 && r <= 33 && c >= 4 && c <= 59) v[idx(r, c)] = 1;
        }
    const lsdtt_raster_cpu prim = raster_from(truth, &v);
    const lsdtt_raster_cpu sec  = raster_from(s);

    lsdtt_void_fill_options win = opts("delta_surface");
    win.delta_ring_pixels = 0;
    win.delta_outlier_window_metres = 100.0;
    lsdtt_void_fill_options whole = win;
    whole.delta_outlier_window_metres = 1e9;   // one window over the whole void
    lsdtt_void_fill_options none = win;
    none.delta_outlier_mads = 0.0;

    const lsdtt_void_fill_result rw = fill_voids(prim, &sec, nullptr, nullptr, win);
    const lsdtt_void_fill_result rv = fill_voids(prim, &sec, nullptr, nullptr, whole);
    const lsdtt_void_fill_result rn = fill_voids(prim, &sec, nullptr, nullptr, none);
    const double ew = max_err(rw, truth, 2), ev = max_err(rv, truth, 2), en = max_err(rn, truth, 2);
    std::cout << "MEASURED trending rim delta (0..20 m along a 56-px void): window 100 m: "
              << rw.n_rim_rejected << " rejected, max err " << ew << " m; whole void: "
              << rv.n_rim_rejected << " rejected, max err " << ev << " m; no cut: max err "
              << en << " m\n";
    check(rv.n_rim_rejected > 0, "rim trend: one median per void rejects the steep end");
    check(rw.n_rim_rejected < rv.n_rim_rejected / 4,
          "rim trend: the moving window rejects far fewer rim cells");
    check(ew <= en + 1e-3 && ew * 5.0 < ev,
          "rim trend: the window's error is that of no cut, and under a fifth of one median per void");
    check_counts(rw, prim, "rim trend window");
}

// Rim cells with no secondary carry no delta: they are solved, not fixed.
// With a constant offset c the solve is exact only if those cells are
// unknowns (fixing them at any other delta would put an error of that size
// into the void next to them). Their off-rim valid neighbours have no delta
// and are zero-flux, so a LINEAR delta is no longer exact there: measured and
// bounded by the rim delta range (maximum principle).
void test_rim_without_secondary()
{
    const std::vector<float> truth = truth64();
    const std::vector<uint8_t> v = disc_void();
    const lsdtt_raster_cpu prim = raster_from(truth, &v);
    std::vector<uint8_t> svoid(truth.size(), 0);
    // Rim cells (32, 21), (31, 21) and (21, 32) with secondary nodata.
    for (auto rc : {std::pair<int,int>{32, 21}, {31, 21}, {21, 32}}) svoid[idx(rc.first, rc.second)] = 1;
    lsdtt_void_fill_options o = opts("delta_surface");
    o.delta_ring_pixels = 0;

    std::vector<float> sc(truth.size());
    for (std::size_t i = 0; i < sc.size(); ++i) sc[i] = truth[i] + 5.0f;
    const lsdtt_raster_cpu sec_c = raster_from(sc, &svoid);
    const lsdtt_void_fill_result rc = fill_voids(prim, &sec_c, nullptr, nullptr, o);
    const double ec = max_err(rc, truth, 2);

    const lsdtt_raster_cpu sec_l = raster_from(linear_secondary(truth, 0.3, -0.2, 4.0), &svoid);
    const lsdtt_void_fill_result rl = fill_voids(prim, &sec_l, nullptr, nullptr, o);
    const double el = max_err(rl, truth, 2);
    std::cout << "MEASURED rim without secondary: " << rc.n_rim_no_delta
              << " rim cells with no delta; constant offset max |fill - truth| = " << ec
              << " m; linear offset max |fill - truth| = " << el << " m\n";
    check(rc.n_rim_no_delta == 3 && rl.n_rim_no_delta == 3,
          "rim without secondary: 3 rim cells carry no delta");
    check(ec <= 1e-3, "rim without secondary: solved, not fixed (constant offset exact to 1e-3 m)");
    const double range = 2.0 * 11.0 * std::sqrt(0.3 * 0.3 + 0.2 * 0.2);  // rim diameter x |grad|
    check(el <= range, "rim without secondary: linear offset bounded by the rim delta range (" +
                       std::to_string(range) + " m)");
    check_counts(rc, prim, "rim without secondary");
}

// secondary_direct pastes the secondary: a step of exactly c at the rim.
// Dyadic values so primary + c is exact in float.
void test_secondary_direct_step()
{
    std::vector<float> z(static_cast<std::size_t>(k_n) * k_n);
    for (int r = 0; r < k_n; ++r)
        for (int c = 0; c < k_n; ++c) z[idx(r, c)] = 1000.0f + 0.5f * c - 0.25f * r;
    std::vector<float> s(z.size());
    for (std::size_t i = 0; i < z.size(); ++i) s[i] = z[i] + 4.0f;
    const std::vector<uint8_t> v = disc_void();
    const lsdtt_raster_cpu prim = raster_from(z, &v);
    const lsdtt_raster_cpu sec  = raster_from(s);
    const lsdtt_void_fill_result res = fill_voids(prim, &sec, nullptr, nullptr, opts("secondary_direct"));
    bool exact = true;
    for (std::size_t i = 0; i < z.size(); ++i)
        if (res.code.get_vector()[i] == 3 && res.filled.get_data()[i] - z[i] != 4.0f) exact = false;
    check(exact && res.n_secondary_direct == count_code(res, 3) && res.n_secondary_direct > 300,
          "secondary_direct: every filled cell is truth + 4 exactly (a step of exactly c)");
    check_counts(res, prim, "secondary_direct");
}

template <typename F>
std::string thrown_message(F f)
{
    try { f(); }
    catch (const std::invalid_argument& e) { return e.what(); }
    catch (const std::exception& e) { return std::string("WRONG TYPE: ") + e.what(); }
    return "";
}

bool contains(const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; }

void test_refusals()
{
    const std::vector<float> truth = truth64();
    const std::vector<uint8_t> v = disc_void();
    const lsdtt_raster_cpu prim = raster_from(truth, &v);
    const lsdtt_raster_cpu sec  = raster_from(truth);

    std::string m = thrown_message([&] { fill_voids(prim, nullptr, nullptr, nullptr, opts("delta_surface", "all")); });
    check(contains(m, "needs a secondary"), "scope all + delta_surface without a secondary refused: " + m);
    m = thrown_message([&] { fill_voids(prim, nullptr, nullptr, nullptr, opts("secondary_direct", "all")); });
    check(contains(m, "needs a secondary"), "scope all + secondary_direct without a secondary refused: " + m);
    m = thrown_message([&] { fill_voids(prim, nullptr, nullptr, nullptr, opts("laplacian", "all")); });
    check(contains(m, "scope_choice all"), "scope all + laplacian without a secondary refused: " + m);
    m = thrown_message([&] { fill_voids(prim, &sec, nullptr, nullptr, opts("laplacian", "all")); });
    check(contains(m, "scope_choice all"), "scope all + laplacian refused even with a secondary: " + m);
    m = thrown_message([&] { fill_voids(prim, &sec, nullptr, nullptr, opts("flat_minimum", "all")); });
    check(contains(m, "scope_choice all"), "scope all + flat_minimum refused: " + m);
    m = thrown_message([&] { fill_voids(prim, nullptr, nullptr, nullptr, opts("delta_surface")); });
    check(contains(m, "needs a secondary"), "delta_surface without a secondary refused: " + m);
    m = thrown_message([&] { fill_voids(prim, nullptr, nullptr, nullptr, opts("secondary_direct")); });
    check(contains(m, "needs a secondary"), "secondary_direct without a secondary refused: " + m);
    m = thrown_message([&] { fill_voids(prim, &sec, nullptr, nullptr, opts("bilinear")); });
    check(contains(m, "nodata_fill_method_choice must be laplacian, iterative_weighted_average, "
                      "delta_surface, secondary_direct or flat_minimum, not 'bilinear'"),
          "unknown method refused: " + m);
    m = thrown_message([&] { fill_voids(prim, &sec, nullptr, nullptr, opts("delta_surface", "edge")); });
    check(contains(m, "nodata_fill_scope_choice must be interior or all, not 'edge'"),
          "unknown scope refused: " + m);

    // Grid mismatch: size, origin (half a pixel), cell size, EPSG, mask shape.
    auto shifted = [&](auto edit) {
        lsdtt_raster_meta meta = sec.get_meta();
        edit(meta);
        std::vector<float>   d(static_cast<std::size_t>(meta.n_rows) * meta.n_cols, 500.0f);
        std::vector<uint8_t> k(d.size(), 1);
        return lsdtt_raster_cpu(std::move(d), std::move(k), meta);
    };
    const lsdtt_raster_cpu s_cols  = shifted([](lsdtt_raster_meta& mm) { mm.n_cols += 1; });
    const lsdtt_raster_cpu s_x     = shifted([](lsdtt_raster_meta& mm) { mm.x_min += 5.0; });
    const lsdtt_raster_cpu s_y     = shifted([](lsdtt_raster_meta& mm) { mm.y_min -= 0.1; });
    const lsdtt_raster_cpu s_cell  = shifted([](lsdtt_raster_meta& mm) { mm.cell_size = 10.01; });
    const lsdtt_raster_cpu s_tiny  = shifted([](lsdtt_raster_meta& mm) { mm.x_min += 1e-6; });
    lsdtt_raster_cpu prim_epsg = prim;
    for (const lsdtt_raster_cpu* bad : {&s_cols, &s_x, &s_y, &s_cell})
    {
        m = thrown_message([&] { fill_voids(prim, bad, nullptr, nullptr, opts("delta_surface")); });
        check(contains(m, "not on the primary DEM's grid"), "grid mismatch refused: " + m);
    }
    m = thrown_message([&] { fill_voids(prim, &s_tiny, nullptr, nullptr, opts("delta_surface")); });
    check(m.empty(), "a 1e-6 m origin difference is the same grid");
    {
        lsdtt_raster_meta pm = prim.get_meta();
        pm.epsg_code = 32630;
        lsdtt_raster_meta sm = sec.get_meta();
        sm.epsg_code = 32631;
        const lsdtt_raster_cpu p2(std::vector<float>(prim.get_data()), std::vector<uint8_t>(prim.get_mask()), pm);
        const lsdtt_raster_cpu s2(std::vector<float>(sec.get_data()), std::vector<uint8_t>(sec.get_mask()), sm);
        m = thrown_message([&] { fill_voids(p2, &s2, nullptr, nullptr, opts("delta_surface")); });
        check(contains(m, "EPSG"), "different EPSG refused: " + m);
    }
    const lsdtt_array2d<uint8_t> small_mask(k_n - 1, k_n, uint8_t{0});
    m = thrown_message([&] { fill_voids(prim, &sec, &small_mask, nullptr, opts("delta_surface")); });
    check(contains(m, "sea mask"), "sea mask of the wrong shape refused: " + m);
    m = thrown_message([&] { fill_voids(prim, &sec, nullptr, &small_mask, opts("delta_surface")); });
    check(contains(m, "land mask"), "land mask of the wrong shape refused: " + m);
}

// The sea. Land everywhere (truth + 400 m so it is far from 0 m) except where
// a test cuts a void.
void test_sea()
{
    std::vector<float> land = truth64();
    for (float& x : land) x -= 600.0f;   // ~400-1000 m
    const lsdtt_raster_meta meta = make_meta(k_n, k_n);

    // Edge strip, cols 0-5: secondary nodata -> sea; secondary 0.2 m -> sea.
    std::vector<uint8_t> strip(land.size(), 0);
    for (int r = 0; r < k_n; ++r)
        for (int c = 0; c <= 5; ++c) strip[idx(r, c)] = 1;
    const lsdtt_raster_cpu prim = raster_from(land, &strip);
    {
        const lsdtt_raster_cpu sec = raster_from(land, &strip);   // secondary nodata on the strip
        const lsdtt_void_fill_result res = fill_voids(prim, &sec, nullptr, nullptr, opts("delta_surface", "all"));
        check(res.n_sea == 6 * k_n && count_code(res, 6) == 6 * k_n,
              "sea: edge void with secondary nodata -> code 6 (" + std::to_string(res.n_sea) + ")");
        check_counts(res, prim, "sea nodata secondary");
    }
    {
        std::vector<float> s = land;
        for (std::size_t i = 0; i < s.size(); ++i) if (strip[i]) s[i] = 0.2f;
        const lsdtt_raster_cpu sec = raster_from(s);
        const lsdtt_void_fill_result res = fill_voids(prim, &sec, nullptr, nullptr, opts("delta_surface", "all"));
        check(res.n_sea == 6 * k_n, "sea: edge void with secondary 0.2 m -> code 6");
        lsdtt_void_fill_options o = opts("delta_surface", "all");
        o.sea_tolerance_metres = 0.1;
        const lsdtt_void_fill_result r2 = fill_voids(prim, &sec, nullptr, nullptr, o);
        check(r2.n_sea == 0 && r2.n_filled_secondary == 6 * k_n,
              "sea: 0.2 m with a 0.1 m tolerance is not sea; filled");
    }

    // Edge-cut salt pan at -80 m, scope all: filled, not sea.
    {
        std::vector<float> t = land;
        std::vector<uint8_t> pan(land.size(), 0);
        for (int r = 0; r < k_n; ++r)
            for (int c = 0; c < k_n; ++c)
                if (in_disc(r, c, 32, 0, 12))
                {
                    pan[idx(r, c)] = 1;
                    t[idx(r, c)]   = -80.0f;
                }
        std::vector<float> s = t;
        for (float& x : s) x += 2.0f;    // secondary 2 m above the truth: -78 m in the pan
        const lsdtt_raster_cpu p  = raster_from(t, &pan);
        const lsdtt_raster_cpu sc = raster_from(s);
        const lsdtt_void_fill_result res = fill_voids(p, &sc, nullptr, nullptr, opts("delta_surface", "all"));
        const std::int64_t n_pan = std::count(pan.begin(), pan.end(), uint8_t{1});
        check(res.n_sea == 0 && res.n_filled_secondary == n_pan,
              "sea: edge-cut salt pan at -80 m with scope all is filled (" +
              std::to_string(res.n_filled_secondary) + " / " + std::to_string(n_pan) + "), none sea");
        const lsdtt_void_fill_result ri = fill_voids(p, &sc, nullptr, nullptr, opts("delta_surface"));
        check(ri.n_left == n_pan && ri.n_sea == 0, "sea: the same pan with scope interior is left (code 4)");
        check_counts(res, p, "salt pan");
    }

    // Estuary joined to a river void, rows 30-33, cols 0-29 from the west edge:
    // secondary 0.1 m in cols 0-9 (the estuary), 10 m in cols 10-14 (a river
    // reach), 0.0 m in cols 15-29 (a 0 m lake behind it). Only cols 0-9 are sea.
    std::vector<uint8_t> river(land.size(), 0);
    std::vector<float> s_river = land;
    for (int r = 30; r <= 33; ++r)
        for (int c = 0; c <= 29; ++c)
        {
            river[idx(r, c)]   = 1;
            s_river[idx(r, c)] = c <= 9 ? 0.1f : (c <= 14 ? 10.0f : 0.0f);
        }
    const lsdtt_raster_cpu prim_r = raster_from(land, &river);
    const lsdtt_raster_cpu sec_r  = raster_from(s_river);
    {
        const lsdtt_void_fill_result res = fill_voids(prim_r, &sec_r, nullptr, nullptr, opts("delta_surface", "all"));
        bool ok = true;
        for (int r = 30; r <= 33; ++r)
            for (int c = 0; c <= 29; ++c)
            {
                const uint8_t code = res.code(r, c);
                if ((c <= 9) != (code == 6)) ok = false;
                if (c > 9 && code != 2 && code != 3) ok = false;
            }
        check(ok && res.n_sea == 40, "sea: estuary + river: only the 0.1 m part reached from the edge "
                                     "(40 cells) is sea; the river and the 0 m lake behind are filled");
        check_counts(res, prim_r, "estuary");
    }
    // min_elevation (fetch-raster nodata_fill_min_elevation): the flood's sea
    // is secondary < min_elevation; the about-0 m band is off.
    {
        lsdtt_void_fill_options o = opts("delta_surface", "all");
        o.min_elevation = -50.0;
        const lsdtt_void_fill_result res = fill_voids(prim_r, &sec_r, nullptr, nullptr, o);
        check(res.n_sea == 0 && res.n_left == 0,
              "min_elevation -50: the 0.1 m estuary is not sea (band off); all filled");
        std::vector<float> s = s_river;
        for (int r = 30; r <= 33; ++r)
            for (int c = 0; c <= 9; ++c) s[idx(r, c)] = -60.0f;
        const lsdtt_raster_cpu sec_low = raster_from(s);
        const lsdtt_void_fill_result r2 = fill_voids(prim_r, &sec_low, nullptr, nullptr, o);
        check(r2.n_sea == 40, "min_elevation -50: the -60 m reach from the edge is sea (40 cells), "
                              "the river behind is not");
        o.min_elevation = -100.0;
        const lsdtt_void_fill_result r3 = fill_voids(prim_r, &sec_low, nullptr, nullptr, o);
        check(r3.n_sea == 0, "min_elevation -100: -60 m land is filled");
        check_counts(r2, prim_r, "min elevation");
    }
    // land_mask on col 5 of the river: cols 0-4 sea; col 5 and beyond not.
    {
        lsdtt_array2d<uint8_t> landm(k_n, k_n, uint8_t{0});
        for (int r = 30; r <= 33; ++r) landm(r, 5) = 1;
        const lsdtt_void_fill_result res = fill_voids(prim_r, &sec_r, nullptr, &landm, opts("delta_surface", "all"));
        bool ok = true;
        for (int r = 30; r <= 33; ++r)
            for (int c = 0; c <= 29; ++c)
                if ((c <= 4) != (res.code(r, c) == 6)) ok = false;
        check(ok && res.n_sea == 20, "sea: land_mask prevents sea and blocks the flood (20 sea cells)");
        check_counts(res, prim_r, "land mask");
    }
    // sea_mask forces sea: on an interior void (laplacian, no secondary) and
    // on a valid cell, which stays valid and unchanged.
    {
        const std::vector<uint8_t> v = disc_void();
        const lsdtt_raster_cpu p = raster_from(land, &v);
        lsdtt_array2d<uint8_t> seam(k_n, k_n, uint8_t{0});
        for (int r = 0; r < k_n; ++r)
            for (int c = 0; c < k_n; ++c)
                if (in_disc(r, c, 32, 32, 4) || r == 0) seam(r, c) = 1;
        const lsdtt_void_fill_result res = fill_voids(p, nullptr, &seam, nullptr, opts("laplacian"));
        std::int64_t n_core = 0;
        bool ok = true;
        for (int r = 0; r < k_n; ++r)
            for (int c = 0; c < k_n; ++c)
            {
                if (in_disc(r, c, 32, 32, 4)) { ++n_core; if (res.code(r, c) != 6) ok = false; }
                else if (v[idx(r, c)] && res.code(r, c) != 1) ok = false;
                if (r == 0 && res.code(r, c) != 0) ok = false;
            }
        check(ok && res.n_sea == n_core, "sea_mask forces code 6 on voids (" + std::to_string(n_core) +
                                         "), the rest of the void is filled, valid cells stay valid");
        check_counts(res, p, "sea mask");
        lsdtt_array2d<uint8_t> landm(k_n, k_n, uint8_t{1});
        const lsdtt_void_fill_result r2 = fill_voids(p, nullptr, &seam, &landm, opts("laplacian"));
        check(r2.n_sea == n_core, "sea_mask wins over land_mask on the same cell");
    }
}

// flat_minimum: each component is set to its rim minimum exactly.
void test_flat_minimum()
{
    const std::vector<float> truth = truth64();
    std::vector<uint8_t> v(truth.size(), 0);
    for (int r = 0; r < k_n; ++r)
        for (int c = 0; c < k_n; ++c)
            if (in_disc(r, c, 20, 20, 6) || in_disc(r, c, 45, 45, 8)) v[idx(r, c)] = 1;
    const lsdtt_raster_cpu prim = raster_from(truth, &v);
    const lsdtt_void_fill_result res = fill_voids(prim, nullptr, nullptr, nullptr, opts("flat_minimum"));
    bool ok = true;
    for (int which = 0; which < 2; ++which)
    {
        const double r0 = which ? 45 : 20, rad = which ? 8 : 6;
        float m = 1e30f;
        for (int r = 0; r < k_n; ++r)
            for (int c = 0; c < k_n; ++c)
            {
                if (v[idx(r, c)]) continue;
                for (int dr = -1; dr <= 1; ++dr)
                    for (int dc = -1; dc <= 1; ++dc)
                        if (in_disc(r + dr, c + dc, r0, r0, rad)) m = std::min(m, truth[idx(r, c)]);
            }
        for (int r = 0; r < k_n; ++r)
            for (int c = 0; c < k_n; ++c)
                if (in_disc(r, c, r0, r0, rad) &&
                    (res.code(r, c) != 5 || res.filled.get_data()[idx(r, c)] != m))
                    ok = false;
        std::cout << "MEASURED flat_minimum component " << which << ": rim minimum " << m << " m\n";
    }
    check(ok, "flat_minimum: each component equals its rim minimum exactly (code 5)");
    check_counts(res, prim, "flat_minimum");
}

// All-void primary with a secondary, scope all: no rim delta anywhere, so the
// secondary goes in directly (code 3), none left.
void test_all_void()
{
    std::vector<float> s = truth64();
    std::vector<uint8_t> all(s.size(), 1);
    const lsdtt_raster_cpu prim = raster_from(s, &all);
    const lsdtt_raster_cpu sec  = raster_from(s);
    const lsdtt_void_fill_result res = fill_voids(prim, &sec, nullptr, nullptr, opts("delta_surface", "all"));
    check(res.n_secondary_direct == k_n * k_n && res.n_left == 0 && res.n_sea == 0 &&
          res.n_secondary_no_anchor == k_n * k_n && same_bits(res.filled, sec),
          "all-void primary, scope all: every cell = secondary (code 3), none left");
    check(contains(res.summary, "took the secondary directly"),
          "all-void primary: the summary says the secondary went in directly: " + res.summary);
    check_counts(res, prim, "all void");
}

// Target voids the secondary misses: interior -> Laplacian on elevations
// (code 1); edge-connected (scope all) and not sea -> left (code 4).
void test_secondary_gaps()
{
    const std::vector<float> truth = truth64();
    std::vector<float> s(truth.size());
    for (std::size_t i = 0; i < s.size(); ++i) s[i] = truth[i] + 3.0f;
    std::vector<uint8_t> v = disc_void();
    std::vector<uint8_t> sgap(truth.size(), 0);
    for (int r = 0; r < k_n; ++r)
        for (int c = 0; c < k_n; ++c)
        {
            if (in_disc(r, c, 32, 32, 3)) sgap[idx(r, c)] = 1;          // core of the interior void
            if (r >= 50 && r <= 60 && c <= 10) v[idx(r, c)] = 1;      // an edge void
            if (r >= 54 && r <= 56 && c >= 4 && c <= 6) sgap[idx(r, c)] = 1;  // a gap inside it
        }
    const lsdtt_raster_cpu prim = raster_from(truth, &v);
    const lsdtt_raster_cpu sec  = raster_from(s, &sgap);
    for (const char* m : {"delta_surface", "secondary_direct"})
    {
        const lsdtt_void_fill_result res = fill_voids(prim, &sec, nullptr, nullptr, opts(m, "all"));
        bool ok = true;
        for (int r = 0; r < k_n; ++r)
            for (int c = 0; c < k_n; ++c)
            {
                if (in_disc(r, c, 32, 32, 3) && res.code(r, c) != 1) ok = false;
                if (r >= 54 && r <= 56 && c >= 4 && c <= 6 && res.code(r, c) != 4) ok = false;
            }
        const double e1 = max_err(res, truth, 1);
        std::cout << "MEASURED " << m << " secondary gap in an interior void: Laplacian max err "
                  << e1 << " m, elevation CG " << res.elevation_solver_iterations << " it\n";
        check(ok && res.n_filled_algorithmic == 29 && res.n_left == 9 && res.n_sea == 0,
              std::string(m) + ": interior secondary gap -> code 1 (29), edge gap -> code 4 (9)");
        check_counts(res, prim, std::string(m) + " secondary gaps");
    }
}

} // namespace

int main(int argc, char** argv)
{
    bool print_hashes = false;
    for (int i = 1; i < argc; ++i)
        if (std::strcmp(argv[i], "--print-hashes") == 0) print_hashes = true;

    if (print_hashes)
    {
        test_regression_hashes(true);
        return 0;
    }

    test_regression_hashes(false);
    test_apply_interior_nodata_method();
    test_fill_voids_matches_fill_interior_nodata();
    test_constant_offset();
    test_linear_offset();
    test_rim_outlier();
    test_rim_trend_window();
    test_rim_without_secondary();
    test_secondary_direct_step();
    test_refusals();
    test_sea();
    test_flat_minimum();
    test_all_void();
    test_secondary_gaps();

    std::cout << "\n" << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    std::cout << (g_failures == 0 ? "RESULT: PASS" : "RESULT: FAIL") << "\n";
    return g_failures == 0 ? 0 : 1;
}
