// test_flat_resolution.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Unit tests for Barnes et al. (2014b) flat resolution
// (src/cpu/lsdtt_raster_flat_resolution_cpu.hpp).
//
// Hermetic: all inputs are built in-process, nothing is read from disk --
// except in the real-terrain mode (--real-terrain <crop.tif>), which reads
// the committed Copernicus GLO-30 crop from tests/data.
//
// Checks:
//   F1  step_up_float32(z, k) is BITWISE equal to k looped
//       std::nextafter(z, +inf) calls, including the sign of zero, the
//       denormals, the crossing from negative to positive values, and the
//       documented overflow / NaN behaviour.
//   F2  compute_barnes2014b_flat_mask on the valley: counts, low-edge
//       positions, and the mask equal to the frozen RichDEM ResolveFlats raise
//       (in float32 ULPs) element by element. Also the open-flat-edge, interior
//       nodata and two-terrace fixtures, whose interior values equal RichDEM's.
//   F3  Descent property of the mask on the valley, the terraces, and a filled
//       256 x 256 integer-quantised fractal: every NO_FLOW cell has a lower
//       same-label neighbour, and steps to a NO_FLOW towards-parent are 1-3.
//   F11a An unfilled input throws std::invalid_argument with the exact message.
//   F17 Edge cases (labels and mask): tiny rasters, all nodata, one elevation
//       everywhere, two separate flats at the same elevation, a diagonal-only
//       join, several outlets, NaN nodata and validity from the mask array,
//       and n_threads 1 vs 4.
//
// Resolver checks (resolve_flats_barnes2014b, barnes2014b_float_step):
//   RichDEM  The per-cell raise in float32 ULPs equals RichDEM ResolveFlats on
//       Step 0 fixtures 1-5 and the -50 / 4000 m valleys, border included.
//   F4  Routability: lsdtt3's D8 builds, validate() passes, and every valid
//       non-exit cell has a strictly lower neighbour.
//   F5  Convergence on the valley (pinned D8 accumulation profile), against
//       the parallel flow of the default fill_pits(1e-4).
//   F8  Rim one ULP above a big flat: RichDEM's 701 pairs, 232 cells; and a
//       knob inside a flat that a single pass (max_rounds 1, no final pass)
//       strands and the router refuses, while the default rounds route it.
//   F9  Near zero: the guard keeps every float32 D8 slope >= 2^-23/(sqrt2 L);
//       without it some are exactly 0. Floors -50 and -0.0.
//   F10 Idempotence; F12 n_threads 1 vs 4 bitwise; F13 interior nodata hole;
//   F16 border cells never raised; F17 edge cases through the resolver;
//   F18 near_zero_guard_step bound; method dispatch; no-outlet message.
//   Pair rule: a cell two ULPs up ends level with a neighbour; RichDEM's 8
//       pairs (>=), not 7.
//
// Resolver checks (barnes2014b_gradient):
//   F6  Valley: every D8 step on the flat has S >= min_slope EXACTLY (double,
//       router path lengths); raise == mask * u_q with u_q = ceil(u/q) q by
//       hand; towards drops in [u_q, 3 u_q]; nothing capped or fallen back.
//   F7  A 60 x 60 flat under an interior rim 0.01 m higher: capped, gradient
//       below min_slope, the rim never reached, routable. F7b: a rim 3 ULPs
//       up gives a quantised cap of 0 and the float-step result bitwise.
//   F19 Quantisation: 1 m cells at 4000 m (u < ULP, u_q = q); a raise across
//       1024 m (reported min_effective_gradient == measured).
//   F20 A ramp across 1024 m from a floor that is an odd multiple of q/2:
//       half-ULP ties round level, verification (a) fails and the region falls
//       back to float steps, uncapped (capped 0, fallback 1) and with a
//       positive cap (capped 1, fallback 1); even-multiple controls verify.
//   F4/F5/F10/F12/F16/F17 re-run for this option; the min_slope error
//       message; fractal statistics.
//
// Dispatch and shared parameter (Step 5):
//   F14 fill_pits(r, s, inline_gradient) is bitwise fill_pits(r, s) (and the
//       same through n_threads, the radix queue, the non-periodic
//       boundary-conditions overload, min_slope 0, and the
//       diagnostics-returning variant) on the valley, the unfilled fractal and
//       two fixtures with interior nodata; periodic + inline_gradient is still
//       the periodic fill.
//   Barnes dispatch: fill_pits(r, 1e-4, barnes2014b_*) is bitwise
//       resolve_flats_barnes2014b(fill_pits_reconstruction(r)); the
//       diagnostics variant returns the resolver's diagnostics; routable.
//   F11b A periodic edge with a barnes2014b option throws the exact message;
//       so does a no-flux edge (dispatch checks).
//   parse_flat_resolution_choice round trip and exact error;
//       declare_fill_flat_resolution_parameter's key and default.
//
// MFD weights (Step 9):
//   F15 MFD with exponent 8 on the float-step valley (floor 100 m, 10 m cells):
//       the graph builds, every weight is finite, each cell's weights sum to 1
//       within 1e-6, no spurious sinks, and all area reaches the outlets. Single
//       cells where the old float sum of S^p underflowed to 0 (S ~ 1e-7),
//       was subnormal (1/total_w = +inf) or overflowed (S = 1e5) now match
//       (S_k/S_max)^p normalised in double; an ordinary cell is bitwise
//       unchanged.
//
// Rounds and the final pass (Step 11b; resolve_flats_barnes2014b "Rounds"):
//   F29 max_rounds 1 with the final pass off is bitwise the pre-loop resolver
//       (frozen fingerprints); on fixtures that strand nothing the defaults
//       equal it, raster and every diagnostic.
//   F21 / F22 A knob or rim a few ULPs above a flat, and a terrace a few ULPs
//       above the next: round 1 strands cells (the router refuses them); the
//       defaults route, with pinned rounds, and leave drained flats untouched.
//   F23 Cascades of 3, 5, 8 terraces: per-round invariants (nothing lowered,
//       stranded cells raised, m_k increasing); the final pass changes no cell
//       on a strictly descending path to an exit. F25: the final pass keeps
//       the near-zero guard. F26: gradient diagnostics recounted from
//       per-round outputs. F27: rounds >= 2 never raise low edges.
//
// Real terrain (Step 11d; --real-terrain <crop.tif>, unit_flat_resolution_real_terrain):
//   The committed lakeland crop: the single pass strands rim cells (a) and
//       low edges (b) (pinned) and the router refuses it; the defaults take
//       4 rounds plus the final pass (pinned) and route (F4, F10, F12, the
//       round-1 equivalence); fill_pits dispatch == the resolver; gradient
//       diagnostics recounted (F26); inline_gradient control routes.
//
// Usage: lsdtt-test-flat-resolution [--real-terrain <crop.tif>]
// Prints one PASS/FAIL line per check and a final "RESULT: PASS|FAIL".
// -----------------------------------------------------------------------------

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <utility>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "lsdtt_common_parameters.hpp"
#include "lsdtt_data_loader.hpp"
#include "lsdtt_flowgraph_cpu.hpp"
#include "lsdtt_flowinfo_cpu.hpp"
#include "lsdtt_raster_cpu.hpp"
#include "lsdtt_raster_flat_resolution_cpu.hpp"
#include "lsdtt_raster_flow_preprocessing_cpu.hpp"
#include "lsdtt_raster_synthetic_surfaces_cpu.hpp"
#include "../../src/utils/lsdtt_grid_neighbours.hpp"

namespace
{

// =============================================================================
// Tiny check harness (same shape as tests/cpp/test_flow_properties.cpp)
// =============================================================================
int g_n_checks = 0;
int g_n_failed = 0;

void check(const std::string& name, bool ok, const std::string& detail = "")
{
    ++g_n_checks;
    if (!ok) ++g_n_failed;
    std::cout << (ok ? "PASS" : "FAIL") << "  " << name;
    if (!ok && !detail.empty()) std::cout << "   [" << detail << "]";
    std::cout << "\n";
}

std::uint32_t bits_of(float x)
{
    std::uint32_t b;
    std::memcpy(&b, &x, sizeof b);
    return b;
}

float float_of(std::uint32_t b)
{
    float x;
    std::memcpy(&x, &b, sizeof x);
    return x;
}

std::string hex_bits(float x)
{
    std::ostringstream os;
    os << "0x" << std::hex << std::setw(8) << std::setfill('0') << bits_of(x);
    return os.str();
}

// The reference: k successive nextafter(z, +inf) calls.
float looped_nextafter(float z, std::int32_t k)
{
    const float up = std::numeric_limits<float>::infinity();
    for (std::int32_t i = 0; i < k; ++i) z = std::nextafter(z, up);
    return z;
}

// Compare step_up_float32 with the loop for every z in zs and every k in ks.
// Reports one line per k, listing the first mismatch if there is one.
void check_against_loop(const std::string& label,
                        const std::vector<float>& zs,
                        const std::vector<std::int32_t>& ks)
{
    for (std::int32_t k : ks) {
        int n_bad = 0;
        std::string first;
        for (float z : zs) {
            const float got = lsdtt::step_up_float32(z, k);
            const float ref = looped_nextafter(z, k);
            if (bits_of(got) != bits_of(ref)) {
                if (n_bad == 0) {
                    std::ostringstream os;
                    os << "z=" << hex_bits(z) << " got " << hex_bits(got)
                       << " want " << hex_bits(ref);
                    first = os.str();
                }
                ++n_bad;
            }
        }
        std::ostringstream name;
        name << "F1 " << label << " k=" << k << " (" << zs.size()
             << " values) bitwise == looped nextafter";
        check(name.str(), n_bad == 0,
              std::to_string(n_bad) + " mismatches; first: " + first);
    }
}


// =============================================================================
// Raster fixtures for the flat-mask checks (F2, F3, F11a, F17)
// =============================================================================
constexpr double k_nodata = -9999.0;

// A float32 grid with its own validity, built up cell by cell and then turned
// into a raster. Validity is set explicitly so that the tests can make the
// data value of an invalid cell anything (including a real elevation).
struct grid_f
{
    int nr = 0;
    int nc = 0;
    std::vector<float>        z;
    std::vector<std::uint8_t> valid;

    grid_f(int n_rows, int n_cols, float fill)
        : nr(n_rows), nc(n_cols),
          z(static_cast<std::size_t>(n_rows) * n_cols, fill),
          valid(static_cast<std::size_t>(n_rows) * n_cols, 1) {}

    float& at(int r, int c) { return z[static_cast<std::size_t>(r) * nc + c]; }

    void fill_box(int r0, int r1, int c0, int c1, float v)   // inclusive bounds
    {
        for (int r = r0; r <= r1; ++r)
            for (int c = c0; c <= c1; ++c) at(r, c) = v;
    }

    void set_nodata(int r, int c, float data_value)
    {
        at(r, c) = data_value;
        valid[static_cast<std::size_t>(r) * nc + c] = 0;
    }

    lsdtt::lsdtt_raster_cpu raster(double cell_size = 10.0,
                                   double nodata = k_nodata) const
    {
        lsdtt::lsdtt_raster_meta meta;
        meta.n_rows        = nr;
        meta.n_cols        = nc;
        meta.cell_size     = cell_size;
        meta.no_data_value = nodata;
        meta.set_default_synthetic_georeference();
        lsdtt::lsdtt_raster_cpu out;
        std::vector<float>        zc = z;
        std::vector<std::uint8_t> vc = valid;
        out.set_from_vectors(std::move(zc), std::move(vc), meta);
        return out;
    }
};

// Step 0 fixture 1: 11 x 24, walls at floor + 10 on all four sides, floor in
// [1:10, 1:23], outlet floor - 1 at (5, 0).
grid_f make_valley(float floor = 100.0f, int nr = 11, int nc = 24)
{
    grid_f g(nr, nc, floor + 10.0f);
    g.fill_box(1, nr - 2, 1, nc - 2, floor);
    g.at(nr / 2, 0) = floor - 1.0f;
    return g;
}

// Step 0 fixture 2: the outlet replaced by an open flat edge on the border.
grid_f make_open_flat_edge()
{
    grid_f g = make_valley();
    g.at(5, 0) = 110.0f;
    g.fill_box(4, 6, 0, 0, 100.0f);
    return g;
}

// Step 0 fixture 3: the valley with a nodata cell at (5, 12).
grid_f make_valley_with_hole(float hole_data_value = static_cast<float>(k_nodata))
{
    grid_f g = make_valley();
    g.set_nodata(5, 12, hole_data_value);
    return g;
}

// Step 0 fixture 4: an upper terrace (105) spilling east onto a lower terrace
// (100) that drains through an outlet (99) at (5, 23).
grid_f make_two_terraces()
{
    grid_f g(11, 24, 120.0f);
    g.fill_box(1, 9, 1, 11, 105.0f);
    g.fill_box(1, 9, 12, 22, 100.0f);
    g.at(5, 23) = 99.0f;
    return g;
}

// 256 x 256 diamond-square surface quantised to whole metres (so it has many
// equal-elevation cells), optionally depression-filled with true flats.
lsdtt::lsdtt_raster_cpu make_quantised_fractal(bool filled)
{
    lsdtt::lsdtt_raster_meta meta;
    meta.n_rows        = 256;
    meta.n_cols        = 256;
    meta.cell_size     = 10.0;
    meta.no_data_value = k_nodata;
    meta.set_default_synthetic_georeference();
    lsdtt::lsdtt_raster_cpu dem = lsdtt::generate_diamond_square_surface(
        meta, /*seed=*/2014, /*roughness=*/0.55, /*initial_scale=*/1.0,
        /*target_mean=*/100.0, /*target_stddev=*/15.0);
    for (float& v : dem.get_data()) v = std::round(v);
    return filled ? lsdtt::fill_pits_reconstruction(dem) : dem;
}

// Row-major literal -> flat vector.
template <std::size_t NC>
std::vector<std::int32_t> flatten(const std::vector<std::array<std::int32_t, NC>>& rows)
{
    std::vector<std::int32_t> out;
    for (const auto& row : rows) out.insert(out.end(), row.begin(), row.end());
    return out;
}

// Element-by-element comparison, reporting the first mismatch.
void check_grid_equal(const std::string& name, const std::vector<std::int32_t>& got,
                      const std::vector<std::int32_t>& want, int nc)
{
    std::string detail;
    int n_bad = 0;
    if (got.size() != want.size())
    {
        detail = "size " + std::to_string(got.size()) + " vs " + std::to_string(want.size());
        n_bad = 1;
    }
    else
    {
        for (std::size_t k = 0; k < got.size(); ++k)
        {
            if (got[k] == want[k]) continue;
            if (n_bad == 0)
            {
                detail = "first at (" + std::to_string(k / nc) + "," + std::to_string(k % nc) +
                         ") got " + std::to_string(got[k]) + " want " + std::to_string(want[k]);
            }
            ++n_bad;
        }
        if (n_bad > 0) detail = std::to_string(n_bad) + " cells differ; " + detail;
    }
    check(name, n_bad == 0, detail);
}

std::string counts_string(const lsdtt::barnes2014b_flat_mask& m)
{
    std::ostringstream os;
    os << "regions " << m.n_flat_regions << ", flat cells " << m.n_flat_cells
       << ", no_flow " << m.n_no_flow << ", low " << m.n_low_edge
       << ", high " << m.n_high_edge << ", max_mask " << m.max_mask
       << ", max_H " << m.max_H << ", max_T " << m.max_T;
    return os.str();
}

// Asserts the four Step 0 counts that RichDEM also prints.
void check_counts(const std::string& name, const lsdtt::barnes2014b_flat_mask& m,
                  std::int64_t regions, std::int64_t no_flow, std::int64_t low,
                  std::int64_t high)
{
    check(name + ": regions " + std::to_string(regions) + ", no_flow " +
              std::to_string(no_flow) + ", low edges " + std::to_string(low) +
              ", high edges " + std::to_string(high),
          m.n_flat_regions == regions && m.n_no_flow == no_flow &&
              m.n_low_edge == low && m.n_high_edge == high && m.n_no_outlet_cells == 0,
          counts_string(m));
}

// -----------------------------------------------------------------------------
// Independent reference for the descent checks (F3, F6): drain status, low
// edges and the towards distance t, recomputed from the raster with validity
// from the mask array. t is a plain FIFO BFS from the low edges through
// same-label NO_FLOW cells.
// -----------------------------------------------------------------------------
struct towards_reference
{
    std::vector<std::uint8_t> no_flow;
    std::vector<std::uint8_t> low;
    std::vector<std::int32_t> t;
};

towards_reference compute_towards_reference(const lsdtt::lsdtt_raster_cpu& dem,
                                            const std::vector<std::int32_t>& label)
{
    const int nr = dem.get_meta().n_rows;
    const int nc = dem.get_meta().n_cols;
    const std::vector<float>&        Z = dem.get_data();
    const std::vector<std::uint8_t>& V = dem.get_mask();
    const std::size_t n = Z.size();
    const auto& dr = lsdtt::grid::d8_clockwise_row;
    const auto& dc = lsdtt::grid::d8_clockwise_col;

    towards_reference ref;
    std::vector<std::uint8_t>& no_flow = ref.no_flow;
    std::vector<std::uint8_t>& low     = ref.low;
    no_flow.assign(n, 0);
    low.assign(n, 0);
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
        {
            const std::size_t k = static_cast<std::size_t>(r) * nc + c;
            if (!V[k]) continue;
            bool drains = false;
            for (int d = 0; d < 8; ++d)
            {
                const int rr = r + dr[d], cc = c + dc[d];
                if (rr < 0 || rr >= nr || cc < 0 || cc >= nc) { drains = true; continue; }
                const std::size_t q = static_cast<std::size_t>(rr) * nc + cc;
                if (!V[q] || Z[q] < Z[k]) drains = true;
            }
            no_flow[k] = drains ? 0 : 1;
        }
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
        {
            const std::size_t k = static_cast<std::size_t>(r) * nc + c;
            if (!V[k] || no_flow[k]) continue;
            for (int d = 0; d < 8; ++d)
            {
                const int rr = r + dr[d], cc = c + dc[d];
                if (rr < 0 || rr >= nr || cc < 0 || cc >= nc) continue;
                const std::size_t q = static_cast<std::size_t>(rr) * nc + cc;
                if (no_flow[q] && Z[q] == Z[k]) low[k] = 1;
            }
        }

    std::vector<std::int32_t>& t = ref.t;
    t.assign(n, 0);
    std::vector<std::size_t> queue;
    for (std::size_t k = 0; k < n; ++k)
        if (low[k]) { t[k] = 1; queue.push_back(k); }
    for (std::size_t head = 0; head < queue.size(); ++head)
    {
        const std::size_t k = queue[head];
        const int r = static_cast<int>(k / nc), c = static_cast<int>(k % nc);
        for (int d = 0; d < 8; ++d)
        {
            const int rr = r + dr[d], cc = c + dc[d];
            if (rr < 0 || rr >= nr || cc < 0 || cc >= nc) continue;
            const std::size_t q = static_cast<std::size_t>(rr) * nc + cc;
            if (!no_flow[q] || t[q] != 0 || label[q] != label[k]) continue;
            t[q] = t[k] + 1;
            queue.push_back(q);
        }
    }
    return ref;
}

// F3 checks against the reference:
//   * every NO_FLOW cell has a same-label neighbour that is a low edge or has a
//     mask at least 1 lower;
//   * the step to every NO_FLOW towards-parent (same label, t one less) is in
//     {1, 2, 3}, and the step to a low-edge parent is at least 2;
//   * every NO_FLOW cell is labelled and has mask >= 4 (t >= 2).
void check_descent(const std::string& name, const lsdtt::lsdtt_raster_cpu& dem,
                   const lsdtt::barnes2014b_flat_mask& m)
{
    const int nr = dem.get_meta().n_rows;
    const int nc = dem.get_meta().n_cols;
    const auto& dr = lsdtt::grid::d8_clockwise_row;
    const auto& dc = lsdtt::grid::d8_clockwise_col;

    const towards_reference ref = compute_towards_reference(dem, m.flat_region_label);
    const std::vector<std::uint8_t>& no_flow = ref.no_flow;
    const std::vector<std::uint8_t>& low     = ref.low;
    const std::vector<std::int32_t>& t       = ref.t;

    std::int64_t n_checked = 0, n_no_lower = 0, n_bad_step = 0, n_bad_low_step = 0,
                 n_unlabelled = 0;
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
        {
            const std::size_t k = static_cast<std::size_t>(r) * nc + c;
            if (!no_flow[k]) continue;
            ++n_checked;
            const std::int32_t lab = m.flat_region_label[k];
            if (lab <= 0 || t[k] < 2 || m.mask[k] < 4) ++n_unlabelled;
            bool has_lower = false;
            for (int d = 0; d < 8; ++d)
            {
                const int rr = r + dr[d], cc = c + dc[d];
                const std::size_t q = static_cast<std::size_t>(rr) * nc + cc;
                if (m.flat_region_label[q] != lab) continue;   // NO_FLOW: always in-grid
                if (low[q] || m.mask[q] <= m.mask[k] - 1) has_lower = true;
                if (t[q] != t[k] - 1) continue;                 // not a towards-parent
                const std::int32_t step = m.mask[k] - m.mask[q];
                if (low[q])
                {
                    if (step < 2) ++n_bad_low_step;
                }
                else if (step < 1 || step > 3)
                {
                    ++n_bad_step;
                }
            }
            if (!has_lower) ++n_no_lower;
        }

    check("F3 " + name + ": every NO_FLOW cell (" + std::to_string(n_checked) +
              ") has a lower same-label neighbour or a low-edge neighbour",
          n_checked > 0 && n_no_lower == 0, std::to_string(n_no_lower) + " without");
    check("F3 " + name + ": steps to NO_FLOW towards-parents in {1,2,3}, to low-edge"
              " parents >= 2",
          n_bad_step == 0 && n_bad_low_step == 0,
          std::to_string(n_bad_step) + " bad interior, " +
              std::to_string(n_bad_low_step) + " bad low-edge");
    check("F3 " + name + ": every NO_FLOW cell is labelled with t >= 2 and mask >= 4",
          n_unlabelled == 0, std::to_string(n_unlabelled) + " cells");
}

// True when f throws std::invalid_argument whose what() contains needle.
template <class F>
bool expect_invalid_argument_containing(F f, const std::string& needle)
{
    try { f(); }
    catch (const std::invalid_argument& e)
    {
        return std::string(e.what()).find(needle) != std::string::npos;
    }
    catch (...) { return false; }
    return false;
}

// Runs compute_barnes2014b_flat_mask and returns the what() of the
// std::invalid_argument it throws ("" if it does not throw, "<other>" if it
// throws something else).
std::string mask_error(const lsdtt::lsdtt_raster_cpu& dem)
{
    try
    {
        (void)lsdtt::compute_barnes2014b_flat_mask(dem);
    }
    catch (const std::invalid_argument& e)
    {
        return e.what();
    }
    catch (...)
    {
        return "<other exception>";
    }
    return "";
}

std::string no_outlet_message(std::int64_t n_cells, std::int64_t n_regions)
{
    return "lsdtt::compute_barnes2014b_flat_mask: " + std::to_string(n_cells) +
           " flat cell(s) in " + std::to_string(n_regions) +
           " flat region(s) have no outlet; the input must be depression-filled first"
           " (fill_pits_reconstruction or fill_pits with min_slope 0)";
}

bool same_result(const lsdtt::barnes2014b_flat_mask& a, const lsdtt::barnes2014b_flat_mask& b)
{
    return a.flat_region_label == b.flat_region_label && a.mask == b.mask &&
           a.n_flat_regions == b.n_flat_regions && a.n_flat_cells == b.n_flat_cells &&
           a.n_no_flow == b.n_no_flow && a.n_low_edge == b.n_low_edge &&
           a.n_high_edge == b.n_high_edge && a.n_no_outlet_cells == b.n_no_outlet_cells &&
           a.max_mask == b.max_mask && a.max_H == b.max_H && a.max_T == b.max_T;
}

// =============================================================================
// F2: the valley mask equals the frozen RichDEM raise; Step 0 fixtures 2-4
// =============================================================================
// Expected masks. The valley literal is the RichDEM 2.3.0 ResolveFlats raise
// in float32 ULPs on Step 0 fixture 1, frozen on 2026-10-09. The other three are
// the Barnes mask as specified, which equals RichDEM's raise on every interior
// cell (Step 0); on the open flat edge RichDEM leaves the three border low edges
// at (4..6, 0) unraised where the mask is 2 (the resolver's border rule).
const std::vector<std::array<std::int32_t, 24>> k_valley_mask = {
    { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
    { 0, 12, 12, 12, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 46, 48,  0},
    { 0, 10,  9,  9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45, 48,  0},
    { 0,  8,  7,  8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 45, 48,  0},
    { 0,  2,  7,  8,  9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 42, 45, 48,  0},
    { 0,  2,  6,  8,  9, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 39, 42, 45, 48,  0},
    { 0,  2,  7,  8,  9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 42, 45, 48,  0},
    { 0,  8,  7,  8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 45, 48,  0},
    { 0, 10,  9,  9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45, 48,  0},
    { 0, 12, 12, 12, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 46, 48,  0},
    { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
};
const std::vector<std::array<std::int32_t, 24>> k_open_flat_edge_mask = {
    { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
    { 0, 12, 12, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 46, 48, 50,  0},
    { 0, 10,  9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45, 47, 50,  0},
    { 0,  8,  9, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 47, 50,  0},
    { 2,  8,  9, 10, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 44, 47, 50,  0},
    { 2,  7,  9, 10, 11, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 41, 44, 47, 50,  0},
    { 2,  8,  9, 10, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 44, 47, 50,  0},
    { 0,  8,  9, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 47, 50,  0},
    { 0, 10,  9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45, 47, 50,  0},
    { 0, 12, 12, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 46, 48, 50,  0},
    { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
};
const std::vector<std::array<std::int32_t, 24>> k_valley_hole_mask = {
    { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
    { 0, 12, 12, 12, 12, 14, 16, 14, 12, 12, 12, 12, 12, 12, 12, 12, 12, 14, 16, 18, 20, 22, 24,  0},
    { 0, 10,  9,  9, 11, 13, 15, 13, 11,  9,  9,  9,  9,  9,  9,  9, 11, 13, 15, 17, 19, 21, 24,  0},
    { 0,  8,  7,  8, 10, 12, 14, 12, 10,  8,  6,  6,  6,  6,  6,  8, 10, 12, 14, 16, 18, 21, 24,  0},
    { 0,  2,  7,  8,  9, 11, 13, 11,  9,  7,  5,  2,  2,  2,  5,  7,  9, 11, 13, 15, 18, 21, 24,  0},
    { 0,  2,  6,  8,  9, 10, 12, 10,  8,  6,  4,  2,  0,  2,  4,  6,  8, 10, 12, 15, 18, 21, 24,  0},
    { 0,  2,  7,  8,  9, 11, 13, 11,  9,  7,  5,  2,  2,  2,  5,  7,  9, 11, 13, 15, 18, 21, 24,  0},
    { 0,  8,  7,  8, 10, 12, 14, 12, 10,  8,  6,  6,  6,  6,  6,  8, 10, 12, 14, 16, 18, 21, 24,  0},
    { 0, 10,  9,  9, 11, 13, 15, 13, 11,  9,  9,  9,  9,  9,  9,  9, 11, 13, 15, 17, 19, 21, 24,  0},
    { 0, 12, 12, 12, 12, 14, 16, 14, 12, 12, 12, 12, 12, 12, 12, 12, 12, 14, 16, 18, 20, 22, 24,  0},
    { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
};
const std::vector<std::array<std::int32_t, 24>> k_two_terraces_mask = {
    { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
    { 0, 26, 24, 22, 20, 18, 16, 14, 12, 10,  8,  2, 26, 24, 22, 20, 18, 16, 14, 12, 12, 12, 12,  0},
    { 0, 26, 23, 21, 19, 17, 15, 13, 11,  9,  7,  2, 26, 23, 21, 19, 17, 15, 13, 11,  9,  9, 10,  0},
    { 0, 26, 23, 20, 18, 16, 14, 12, 10,  8,  6,  2, 26, 23, 20, 18, 16, 14, 12, 10,  8,  7,  8,  0},
    { 0, 26, 23, 20, 17, 15, 13, 11,  9,  7,  5,  2, 26, 23, 20, 17, 15, 13, 11,  9,  8,  7,  2,  0},
    { 0, 26, 23, 20, 17, 14, 12, 10,  8,  6,  4,  2, 26, 23, 20, 17, 14, 12, 10,  9,  8,  6,  2,  0},
    { 0, 26, 23, 20, 17, 15, 13, 11,  9,  7,  5,  2, 26, 23, 20, 17, 15, 13, 11,  9,  8,  7,  2,  0},
    { 0, 26, 23, 20, 18, 16, 14, 12, 10,  8,  6,  2, 26, 23, 20, 18, 16, 14, 12, 10,  8,  7,  8,  0},
    { 0, 26, 23, 21, 19, 17, 15, 13, 11,  9,  7,  2, 26, 23, 21, 19, 17, 15, 13, 11,  9,  9, 10,  0},
    { 0, 26, 24, 22, 20, 18, 16, 14, 12, 10,  8,  2, 26, 24, 22, 20, 18, 16, 14, 12, 12, 12, 12,  0},
    { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
};

void run_f2_checks()
{
    std::cout << "\n=== F2: valley mask vs frozen RichDEM raise; Step 0 fixtures 2-4 ===\n";

    {
        const lsdtt::lsdtt_raster_cpu dem = make_valley().raster();
        const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(dem);
        check_counts("F2 valley", m, 1, 195, 3, 55);
        check("F2 valley: 198 flat cells, max_mask 48",
              m.n_flat_cells == 198 && m.max_mask == 48, counts_string(m));

        // mask == 2 exactly on the low edges (NO_FLOW cells have t >= 2, so >= 4).
        std::vector<std::int64_t> twos;
        for (std::int64_t k = 0; k < static_cast<std::int64_t>(m.mask.size()); ++k)
            if (m.mask[k] == 2) twos.push_back(k);
        check("F2 valley: low edges (mask 2) are exactly (4,1), (5,1), (6,1)",
              twos == std::vector<std::int64_t>{4 * 24 + 1, 5 * 24 + 1, 6 * 24 + 1});

        // No border cell is in a flat region here, so the pure mask is 0 on the
        // border, as RichDEM's raise is.
        bool border_zero = true;
        for (int r = 0; r < 11; ++r)
            for (int c = 0; c < 24; ++c)
                if ((r == 0 || r == 10 || c == 0 || c == 23) &&
                    (m.mask[r * 24 + c] != 0 || m.flat_region_label[r * 24 + c] != 0))
                    border_zero = false;
        check("F2 valley: border cells unlabelled with mask 0", border_zero);
        check_grid_equal("F2 valley: mask == Appendix A frozen literal (11 x 24)",
                         m.mask, flatten(k_valley_mask), 24);
    }
    {
        const lsdtt::lsdtt_raster_cpu dem = make_open_flat_edge().raster();
        const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(dem);
        check_counts("F2 open flat edge", m, 1, 198, 3, 57);
        check("F2 open flat edge: border low edges (4..6,0) have the pure mask 2",
              m.mask[4 * 24] == 2 && m.mask[5 * 24] == 2 && m.mask[6 * 24] == 2);
        check_grid_equal("F2 open flat edge: mask == expected (interior == RichDEM)",
                         m.mask, flatten(k_open_flat_edge_mask), 24);
    }
    {
        const lsdtt::lsdtt_raster_cpu dem = make_valley_with_hole().raster();
        const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(dem);
        check_counts("F2 interior nodata", m, 1, 186, 11, 55);
        bool ring_of_twos = m.mask[5 * 24 + 12] == 0 && m.flat_region_label[5 * 24 + 12] == 0;
        for (int d = 0; d < 8; ++d)
        {
            const int k = (5 + lsdtt::grid::d8_clockwise_row[d]) * 24 +
                          (12 + lsdtt::grid::d8_clockwise_col[d]);
            if (m.mask[k] != 2) ring_of_twos = false;
        }
        check("F2 interior nodata: hole unlabelled, ring of 2s around it", ring_of_twos);
        check_grid_equal("F2 interior nodata: mask == expected (== RichDEM)",
                         m.mask, flatten(k_valley_hole_mask), 24);
    }
    {
        const lsdtt::lsdtt_raster_cpu dem = make_two_terraces().raster();
        const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(dem);
        check_counts("F2 two terraces", m, 2, 186, 12, 60);
        check("F2 two terraces: the terraces carry different labels",
              m.flat_region_label[5 * 24 + 5] > 0 && m.flat_region_label[5 * 24 + 17] > 0 &&
                  m.flat_region_label[5 * 24 + 5] != m.flat_region_label[5 * 24 + 17]);
        check_grid_equal("F2 two terraces: mask == expected (== RichDEM)",
                         m.mask, flatten(k_two_terraces_mask), 24);
    }
}


// =============================================================================
// F3: descent property
// =============================================================================
void run_f3_checks()
{
    std::cout << "\n=== F3: mask descent property ===\n";

    for (const auto& [name, g] : std::vector<std::pair<std::string, grid_f>>{
             {"valley", make_valley()}, {"two terraces", make_two_terraces()},
             {"interior nodata", make_valley_with_hole()}})
    {
        const lsdtt::lsdtt_raster_cpu dem = g.raster();
        check_descent(name, dem, lsdtt::compute_barnes2014b_flat_mask(dem));
    }

    const lsdtt::lsdtt_raster_cpu fractal = make_quantised_fractal(/*filled=*/true);
    const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(fractal);
    std::cout << "      filled quantised fractal 256 x 256: " << counts_string(m) << "\n";
    check("F3 filled fractal: no flat without an outlet", m.n_no_outlet_cells == 0);
    check("F3 filled fractal: more than 10 flat regions (exercises many flats)",
          m.n_flat_regions > 10, counts_string(m));
    check_descent("filled fractal", fractal, m);
}


// =============================================================================
// F11a: unfilled input
// =============================================================================
void run_f11a_checks()
{
    std::cout << "\n=== F11a: unfilled input throws the exact message ===\n";

    {
        // Open valley with one interior pit cell below the floor: the pit is
        // the only NO_FLOW cell no low edge reaches.
        grid_f g = make_valley();
        g.at(5, 12) = 95.0f;
        const std::string got = mask_error(g.raster());
        check("F11a interior pit: 1 cell in 1 region", got == no_outlet_message(1, 1),
              "got '" + got + "'");
    }
    {
        // Two separate single-cell pits: 2 cells in 2 regions.
        grid_f g = make_valley();
        g.at(3, 6)  = 95.0f;
        g.at(7, 17) = 95.0f;
        const std::string got = mask_error(g.raster());
        check("F11a two separate pits: 2 cells in 2 regions", got == no_outlet_message(2, 2),
              "got '" + got + "'");
    }
    {
        // Walls closing the outlet: the whole 9 x 22 floor has no outlet.
        grid_f g = make_valley();
        g.at(5, 0) = 110.0f;
        const std::string got = mask_error(g.raster());
        check("F11a closed valley: 198 cells in 1 region", got == no_outlet_message(198, 1),
              "got '" + got + "'");
    }
    {
        // Closed valley split by a wall at column 12: 9 x 11 + 9 x 10 cells.
        grid_f g = make_valley();
        g.at(5, 0) = 110.0f;
        g.fill_box(1, 9, 12, 12, 110.0f);
        const std::string got = mask_error(g.raster());
        check("F11a closed valley split in two: 189 cells in 2 regions",
              got == no_outlet_message(189, 2), "got '" + got + "'");
    }
    {
        // The fractal before filling: it must throw this message (the counts
        // are surface-specific, so only the shape of the message is checked).
        const std::string got = mask_error(make_quantised_fractal(/*filled=*/false));
        const std::string prefix = "lsdtt::compute_barnes2014b_flat_mask: ";
        const std::string suffix =
            " flat region(s) have no outlet; the input must be depression-filled first"
            " (fill_pits_reconstruction or fill_pits with min_slope 0)";
        check("F11a unfilled fractal throws the no-outlet message",
              got.size() > prefix.size() + suffix.size() &&
                  got.compare(0, prefix.size(), prefix) == 0 &&
                  got.compare(got.size() - suffix.size(), suffix.size(), suffix) == 0,
              "got '" + got + "'");
        std::cout << "      " << got << "\n";
    }
}


// =============================================================================
// F17: edge cases (labels and mask)
// =============================================================================
void run_f17_checks()
{
    std::cout << "\n=== F17: edge cases (labels and mask) ===\n";

    {
        // 1 x 1 and 2 x 2: every cell is on the border, so nothing is NO_FLOW.
        for (int n : {1, 2})
        {
            const grid_f g(n, n, 50.0f);
            const std::string err = mask_error(g.raster());
            const lsdtt::barnes2014b_flat_mask m =
                lsdtt::compute_barnes2014b_flat_mask(g.raster());
            const std::string sz = std::to_string(n) + "x" + std::to_string(n);
            check("F17 " + sz + " all equal: no throw, no flat region, mask all 0",
                  err.empty() && m.n_flat_regions == 0 && m.n_no_flow == 0 &&
                      m.n_low_edge == 0 &&
                      m.mask == std::vector<std::int32_t>(n * n, 0) &&
                      m.flat_region_label == std::vector<std::int32_t>(n * n, 0),
                  counts_string(m));
        }
    }
    {
        // 3 x 3 all equal: the centre is NO_FLOW, the eight border cells are
        // low edges (t = 1, mask 2), no high edges, so the centre is 2 x 2 = 4.
        const grid_f g(3, 3, 50.0f);
        const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(g.raster());
        check_counts("F17 3x3 all equal", m, 1, 1, 8, 0);
        check("F17 3x3 all equal: mask 2 on the border, 4 at the centre, one label",
              m.mask == std::vector<std::int32_t>{2, 2, 2, 2, 4, 2, 2, 2, 2} &&
                  m.flat_region_label == std::vector<std::int32_t>(9, 1) &&
                  m.n_flat_cells == 9 && m.max_T == 2 && m.max_H == 0 && m.max_mask == 4,
              counts_string(m));
    }
    {
        grid_f g(5, 6, 0.0f);
        for (int r = 0; r < 5; ++r)
            for (int c = 0; c < 6; ++c) g.set_nodata(r, c, static_cast<float>(k_nodata));
        const std::string err = mask_error(g.raster());
        const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(g.raster());
        check("F17 all nodata: no throw, zero regions, mask all 0",
              err.empty() && m.n_flat_regions == 0 && m.n_flat_cells == 0 &&
                  m.n_no_flow == 0 && m.mask == std::vector<std::int32_t>(30, 0),
              counts_string(m));
    }
    {
        // One elevation everywhere, 6 x 7: all 22 border cells are low edges,
        // the 4 x 5 interior is NO_FLOW with t = 2 on its outer ring and 3 inside.
        const grid_f g(6, 7, 7.0f);
        const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(g.raster());
        check_counts("F17 one elevation everywhere", m, 1, 20, 22, 0);
        std::vector<std::int32_t> want(42, 2);
        for (int r = 1; r <= 4; ++r)
            for (int c = 1; c <= 5; ++c)
                want[r * 7 + c] = (r >= 2 && r <= 3 && c >= 2 && c <= 4) ? 6 : 4;
        check_grid_equal("F17 one elevation everywhere: mask = 2t (2 / 4 / 6)", m.mask, want, 7);
        check("F17 one elevation everywhere: 42 cells in one label, max_T 3",
              m.n_flat_cells == 42 && m.max_T == 3 &&
                  m.flat_region_label == std::vector<std::int32_t>(42, 1),
              counts_string(m));
    }
    {
        // Two flats at the SAME elevation separated by a one-cell wall (wider
        // walls would themselves be flats at the wall height), each with its own
        // outlet and a different width. Each must get its own label and its own
        // H: its mask must equal the mask of the same flat computed alone.
        auto flats = [](bool left, bool right)
        {
            grid_f g(9, 15, 110.0f);
            if (left)  { g.fill_box(1, 7, 1, 3, 100.0f);  g.at(4, 0)  = 99.0f; }
            if (right) { g.fill_box(1, 7, 5, 13, 100.0f); g.at(4, 14) = 99.0f; }
            return g;
        };
        const lsdtt::barnes2014b_flat_mask both  = lsdtt::compute_barnes2014b_flat_mask(flats(true, true).raster());
        const lsdtt::barnes2014b_flat_mask left  = lsdtt::compute_barnes2014b_flat_mask(flats(true, false).raster());
        const lsdtt::barnes2014b_flat_mask right = lsdtt::compute_barnes2014b_flat_mask(flats(false, true).raster());
        // The single-flat rasters leave the other flat's area as a plateau at
        // 110, which is a flat region of its own; take from each only the cells
        // of the region labelled at its own floor.
        const std::int32_t alone_l = left.flat_region_label[4 * 15 + 2];
        const std::int32_t alone_r = right.flat_region_label[4 * 15 + 10];
        std::vector<std::int32_t> separate(both.mask.size(), 0);
        for (std::size_t k = 0; k < separate.size(); ++k)
        {
            if (left.flat_region_label[k] == alone_l)  separate[k] = left.mask[k];
            if (right.flat_region_label[k] == alone_r) separate[k] = right.mask[k];
        }
        const std::int32_t lab_l = both.flat_region_label[4 * 15 + 2];
        const std::int32_t lab_r = both.flat_region_label[4 * 15 + 10];
        check("F17 two same-elevation flats: 2 regions with distinct labels",
              both.n_flat_regions == 2 && lab_l > 0 && lab_r > 0 && lab_l != lab_r,
              counts_string(both));
        check("F17 two same-elevation flats: the two flats have different H (" +
                  std::to_string(left.max_H) + " vs " + std::to_string(right.max_H) + ")",
              left.max_H != right.max_H && both.max_H == std::max(left.max_H, right.max_H));
        check_grid_equal("F17 two same-elevation flats: mask == each flat computed alone",
                         both.mask, separate, 15);
    }
    {
        // Flat A (rows 1-3, cols 1-4) has the only outlet; flat B (rows 4-7,
        // cols 5-10) touches A only diagonally, (3,4)-(4,5). 8-connectivity makes
        // them one region; with 4-connectivity B would have no outlet. The
        // background rises to the south-east (200 + r + c), so every background
        // cell drains and none forms a flat of its own.
        grid_f g(9, 12, 0.0f);
        for (int r = 0; r < 9; ++r)
            for (int c = 0; c < 12; ++c) g.at(r, c) = 200.0f + r + c;
        g.fill_box(1, 3, 1, 4, 100.0f);
        g.fill_box(4, 7, 5, 10, 100.0f);
        g.at(2, 0) = 99.0f;
        const lsdtt::lsdtt_raster_cpu dem = g.raster();
        const std::string err = mask_error(dem);
        const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(dem);
        bool one_label = true;
        for (int r = 0; r < 9; ++r)
            for (int c = 0; c < 12; ++c)
                if (g.z[r * 12 + c] == 100.0f && m.flat_region_label[r * 12 + c] != 1)
                    one_label = false;
        check("F17 diagonal-only join: no throw, one region covering both flats",
              err.empty() && m.n_flat_regions == 1 && m.n_flat_cells == 12 + 24 && one_label,
              counts_string(m));
        check_descent("diagonal-only join", dem, m);
    }
    {
        // The valley with outlets at both ends: multi-source towards BFS. The
        // fixture is mirror-symmetric (c -> 23 - c), so the mask must be too,
        // and the farthest cell from either outlet is at t = 11.
        grid_f g = make_valley();
        g.at(5, 23) = 99.0f;
        const lsdtt::lsdtt_raster_cpu dem = g.raster();
        const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(dem);
        bool symmetric = true;
        for (int r = 0; r < 11; ++r)
            for (int c = 0; c < 24; ++c)
                if (m.mask[r * 24 + c] != m.mask[r * 24 + (23 - c)]) symmetric = false;
        check("F17 two outlets: one region, 6 low edges, max_T 11",
              m.n_flat_regions == 1 && m.n_low_edge == 6 && m.max_T == 11 &&
                  m.mask[5 * 24 + 1] == 2 && m.mask[5 * 24 + 22] == 2,
              counts_string(m));
        check("F17 two outlets: mask mirror-symmetric", symmetric);
        check_descent("two outlets", dem, m);
    }
    {
        // NaN nodata, and validity taken from the mask array: the same hole as
        // Step 0 fixture 3 with (a) NaN as nodata value and data, and (b) a real
        // elevation (the floor value, 100) as the data under the invalid cell.
        const lsdtt::barnes2014b_flat_mask ref =
            lsdtt::compute_barnes2014b_flat_mask(make_valley_with_hole().raster());
        const float nan = std::numeric_limits<float>::quiet_NaN();
        const lsdtt::barnes2014b_flat_mask m_nan = lsdtt::compute_barnes2014b_flat_mask(
            make_valley_with_hole(nan).raster(10.0, std::numeric_limits<double>::quiet_NaN()));
        const lsdtt::barnes2014b_flat_mask m_real =
            lsdtt::compute_barnes2014b_flat_mask(make_valley_with_hole(100.0f).raster());
        check("F17 NaN nodata: identical to the -9999 hole fixture", same_result(m_nan, ref),
              counts_string(m_nan));
        check("F17 validity from the mask array: data 100 under an invalid cell is ignored",
              same_result(m_real, ref), counts_string(m_real));
    }
    {
        // Determinism: thread count does not change anything.
        const lsdtt::lsdtt_raster_cpu fractal = make_quantised_fractal(/*filled=*/true);
        const lsdtt::barnes2014b_flat_mask m1 = lsdtt::compute_barnes2014b_flat_mask(fractal, 1);
        const lsdtt::barnes2014b_flat_mask m4 = lsdtt::compute_barnes2014b_flat_mask(fractal, 4);
        check("F17 filled fractal: n_threads 1 vs 4 identical labels, mask and diagnostics",
              same_result(m1, m4));
    }
}



// =============================================================================
// Resolver (Step 3): barnes2014b_float_step
// =============================================================================

// RichDEM 2.3.0 ResolveFlats raise in float32 ULPs on Step 0 fixture 2 (open
// flat edge) and fixture 5 (mesa with no high edges), frozen 2026-10-09. Both
// differ from the pure mask only on the raster border, which RichDEM never
// modifies. Fixtures 1 and 4 use k_valley_mask and k_two_terraces_mask above,
// which ARE RichDEM's grids; fixture 3 and the -50 / 4000 m valleys matched the
// pure mask on every cell in Step 0.
const std::vector<std::array<std::int32_t, 24>> k_richdem_open_flat_edge_ulp = {
    { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
    { 0, 12, 12, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 46, 48, 50,  0},
    { 0, 10,  9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45, 47, 50,  0},
    { 0,  8,  9, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 47, 50,  0},
    { 0,  8,  9, 10, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 44, 47, 50,  0},
    { 0,  7,  9, 10, 11, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 41, 44, 47, 50,  0},
    { 0,  8,  9, 10, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 44, 47, 50,  0},
    { 0,  8,  9, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 47, 50,  0},
    { 0, 10,  9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45, 47, 50,  0},
    { 0, 12, 12, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 46, 48, 50,  0},
    { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
};
const std::vector<std::array<std::int32_t, 24>> k_richdem_mesa_ulp = {
    { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
    { 0,  4,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  4,  0},
    { 0,  4,  7,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  7,  4,  0},
    { 0,  4,  7,  2,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  2,  7,  4,  0},
    { 0,  4,  7,  2,  4,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  4,  2,  7,  4,  0},
    { 0,  4,  7,  2,  4,  6,  8,  8,  8,  8,  8,  8,  8,  8,  8,  8,  8,  8,  6,  4,  2,  7,  4,  0},
    { 0,  4,  7,  2,  4,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  4,  2,  7,  4,  0},
    { 0,  4,  7,  2,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  4,  2,  7,  4,  0},
    { 0,  4,  7,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  2,  7,  4,  0},
    { 0,  4,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  5,  4,  0},
    { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
};

// Step 0 fixture 5: a mesa top at 100 (rows 2-8, cols 3-20) on a background
// at 90. The background is itself a flat draining to the border; the mesa has
// no high edges.
grid_f make_mesa()
{
    grid_f g(11, 24, 90.0f);
    g.fill_box(2, 8, 3, 20, 100.0f);
    return g;
}

// Step 0 fixture 6: 41 x 81, floor 100, every border cell one ULP above the
// floor, outlet 99 at (20, 0).
grid_f make_rim_1ulp()
{
    grid_f g(41, 81, 100.0f);
    const float rim = std::nextafter(100.0f, std::numeric_limits<float>::infinity());
    for (int c = 0; c < 81; ++c) { g.at(0, c) = rim; g.at(40, c) = rim; }
    for (int r = 0; r < 41; ++r) { g.at(r, 0) = rim; g.at(r, 80) = rim; }
    g.at(20, 0) = 99.0f;
    return g;
}

// Step 11b fixtures (round-1 failures of Appendix B, in miniature).
//
// Category (a): the valley with a one-cell knob at (5,12) one ULP above the
// floor. The flat around it is raised by >= 4 ULP, stranding it.
grid_f make_knob()
{
    grid_f g = make_valley();
    g.at(5, 12) = std::nextafter(100.0f, std::numeric_limits<float>::infinity());
    return g;
}

// Category (b): fixture 4's geometry with the upper terrace only gap_ulps
// float32 steps above the lower one (100). The lower terrace's float-step
// raise lifts its west cells above the upper terrace's low edges (col 11).
grid_f make_ulp_terraces(int gap_ulps)
{
    grid_f g(11, 24, 120.0f);
    g.fill_box(1, 9, 1, 11, lsdtt::step_up_float32(100.0f, gap_ulps));
    g.fill_box(1, 9, 12, 22, 100.0f);
    g.at(5, 23) = 99.0f;
    return g;
}

// A cascade of k terraces of width w side by side (west highest), each `gap`
// float32 steps above the next (gap x 2^-23 m when |floor| < 1, the near-zero
// guard's unit), draining in series to an outlet at floor - 1 on the east
// border. Walls at floor + 20.
grid_f make_cascade(int k, int gap, float floor = 100.0f, int w = 6)
{
    const int nc = k * w + 2;
    grid_f g(11, nc, floor + 20.0f);
    for (int i = 0; i < k; ++i)
    {
        const int   n_steps = gap * (k - 1 - i);
        const float z = std::fabs(floor) < 1.0f
                            ? static_cast<float>(static_cast<double>(floor) + n_steps / 8388608.0)
                            : lsdtt::step_up_float32(floor, n_steps);
        g.fill_box(1, 9, 1 + i * w, (i + 1) * w, z);
    }
    g.at(5, nc - 1) = floor - 1.0f;
    return g;
}

// FNV-1a 64 over the bits of every valid cell (0 for invalid) and the
// validity byte: a fingerprint for freezing a whole raster.
std::uint64_t fnv_bits(const lsdtt::lsdtt_raster_cpu& r)
{
    std::uint64_t h = 1469598103934665603ull;
    const std::vector<float>&        Z = r.get_data();
    const std::vector<std::uint8_t>& V = r.get_mask();
    for (std::size_t k = 0; k < Z.size(); ++k)
    {
        std::uint32_t b = 0;
        if (V[k]) std::memcpy(&b, &Z[k], 4);
        for (int i = 0; i < 4; ++i) { h ^= (b >> (8 * i)) & 0xFFu; h *= 1099511628211ull; }
        h ^= V[k];
        h *= 1099511628211ull;
    }
    return h;
}

// float32 -> monotone int64 key (+0.0 and -0.0 both 0), as ordered_key in the
// Step 0 probe; key differences are distances in ULPs.
std::int64_t ordered_key(float x)
{
    const std::uint32_t b = bits_of(x);
    const std::int64_t  m = static_cast<std::int64_t>(b & 0x7FFFFFFFu);
    return (b & 0x80000000u) ? -m : m;
}

// Per-cell raise in ULPs (0 on invalid cells).
std::vector<std::int32_t> ulp_raise(const lsdtt::lsdtt_raster_cpu& before,
                                    const lsdtt::lsdtt_raster_cpu& after)
{
    const std::vector<float>&        z0 = before.get_data();
    const std::vector<float>&        z1 = after.get_data();
    const std::vector<std::uint8_t>& v  = before.get_mask();
    std::vector<std::int32_t> out(z0.size(), 0);
    for (std::size_t k = 0; k < z0.size(); ++k)
        if (v[k]) out[k] = static_cast<std::int32_t>(ordered_key(z1[k]) - ordered_key(z0[k]));
    return out;
}

lsdtt::flat_resolution_result resolve(const lsdtt::lsdtt_raster_cpu& dem, bool guard = true,
                                      int n_threads = 0)
{
    lsdtt::flat_resolution_options opt;
    opt.float_step_near_zero_guard = guard;
    opt.n_threads                  = n_threads;
    return lsdtt::resolve_flats_barnes2014b(dem, opt);
}

// Either option with an explicit round cap and final-pass switch (Step 11b).
// max_rounds = 1 with the final pass off is the single Barnes pass, i.e. the
// resolver as it was before the loop.
lsdtt::flat_resolution_result resolve_rounds(const lsdtt::lsdtt_raster_cpu& dem,
                                             lsdtt::flat_resolution_choice method,
                                             int max_rounds, bool final_pass,
                                             int n_threads = 0, float min_slope = 1.0e-4f)
{
    lsdtt::flat_resolution_options opt;
    opt.method                    = method;
    opt.min_slope                 = min_slope;
    opt.n_threads                 = n_threads;
    opt.max_rounds                = max_rounds;
    opt.final_priority_flood_pass = final_pass;
    return lsdtt::resolve_flats_barnes2014b(dem, opt);
}

lsdtt::flat_resolution_result single_pass(const lsdtt::lsdtt_raster_cpu& dem,
                                          lsdtt::flat_resolution_choice method =
                                              lsdtt::flat_resolution_choice::barnes2014b_float_step)
{
    return resolve_rounds(dem, method, 1, false);
}

bool same_raster_bits(const lsdtt::lsdtt_raster_cpu& a, const lsdtt::lsdtt_raster_cpu& b)
{
    const std::vector<float>& za = a.get_data();
    const std::vector<float>& zb = b.get_data();
    if (za.size() != zb.size() || a.get_mask() != b.get_mask()) return false;
    return za.empty() || std::memcmp(za.data(), zb.data(), za.size() * sizeof(float)) == 0;
}

bool same_diagnostics(const lsdtt::flat_resolution_result& a, const lsdtt::flat_resolution_result& b)
{
    return same_result(a.mask_diagnostics, b.mask_diagnostics) &&
           a.n_flats_near_zero_guarded == b.n_flats_near_zero_guarded &&
           a.max_raise_m == b.max_raise_m &&
           a.n_pairs_raised_above_surroundings == b.n_pairs_raised_above_surroundings &&
           a.n_cells_raised_above_surroundings == b.n_cells_raised_above_surroundings &&
           a.n_rim_cells_without_descent == b.n_rim_cells_without_descent &&
           a.n_flats_gradient_capped == b.n_flats_gradient_capped &&
           a.n_flats_float_fallback == b.n_flats_float_fallback &&
           a.n_flats_unit_quantised_up == b.n_flats_unit_quantised_up &&
           a.max_unit_inflation == b.max_unit_inflation &&
           a.min_effective_gradient == b.min_effective_gradient &&
           a.n_rounds == b.n_rounds &&
           a.cells_without_descent_per_round == b.cells_without_descent_per_round &&
           a.round1_n_pairs_raised_above_surroundings == b.round1_n_pairs_raised_above_surroundings &&
           a.round1_n_cells_raised_above_surroundings == b.round1_n_cells_raised_above_surroundings &&
           a.round1_rim_cells_without_descent == b.round1_rim_cells_without_descent &&
           a.n_cells_changed_after_round1 == b.n_cells_changed_after_round1 &&
           a.max_extra_raise_after_round1_m == b.max_extra_raise_after_round1_m &&
           a.n_flat_regions_after_round1 == b.n_flat_regions_after_round1 &&
           a.n_cells_final_pass == b.n_cells_final_pass &&
           a.max_raise_final_pass_m == b.max_raise_final_pass_m &&
           a.n_gradient_cells_below_min_slope == b.n_gradient_cells_below_min_slope;
}

std::string result_string(const lsdtt::flat_resolution_result& r)
{
    std::ostringstream os;
    os << "pairs above " << r.n_pairs_raised_above_surroundings << ", cells above "
       << r.n_cells_raised_above_surroundings << ", rim cells without descent "
       << r.n_rim_cells_without_descent << ", guarded regions " << r.n_flats_near_zero_guarded
       << ", max_raise_m " << std::setprecision(9) << r.max_raise_m;
    return os.str();
}

std::string gradient_string(const lsdtt::flat_resolution_result& r)
{
    std::ostringstream os;
    os << result_string(r) << ", capped " << r.n_flats_gradient_capped << ", fallback "
       << r.n_flats_float_fallback << ", quantised up " << r.n_flats_unit_quantised_up
       << ", max_unit_inflation " << std::setprecision(9) << r.max_unit_inflation
       << ", min_effective_gradient " << r.min_effective_gradient;
    return os.str();
}

lsdtt::flat_resolution_result resolve_gradient(const lsdtt::lsdtt_raster_cpu& dem,
                                               int n_threads = 0, float min_slope = 1.0e-4f)
{
    lsdtt::flat_resolution_options opt;
    opt.method    = lsdtt::flat_resolution_choice::barnes2014b_gradient;
    opt.min_slope = min_slope;
    opt.n_threads = n_threads;
    return lsdtt::resolve_flats_barnes2014b(dem, opt);
}

lsdtt::lsdtt_flowinfo build_d8(const lsdtt::lsdtt_raster_cpu& dem)
{
    lsdtt::lsdtt_flowinfo_options opts;
    opts.boundary_conditions = "oooo";
    return lsdtt::lsdtt_flowinfo(dem.get_data_array(), dem.get_mask_array(), dem.meta(), opts);
}

// F4: lsdtt3's D8 builds without throwing, validate() passes, and every valid
// non-exit cell (not on the border, no nodata neighbour) has a strictly lower
// valid neighbour (checked independently of the router).
void check_routable(const std::string& name, const lsdtt::lsdtt_raster_cpu& dem)
{
    std::string err;
    try
    {
        const lsdtt::lsdtt_flowinfo fi = build_d8(dem);
        fi.validate();
    }
    catch (const std::exception& e)
    {
        err = e.what();
    }
    check("F4 " + name + ": D8 builds and validate() passes", err.empty(), err);

    const int nr = dem.get_meta().n_rows;
    const int nc = dem.get_meta().n_cols;
    const std::vector<float>&        Z = dem.get_data();
    const std::vector<std::uint8_t>& V = dem.get_mask();
    std::int64_t n_checked = 0, n_bad = 0;
    std::string first;
    for (int r = 1; r < nr - 1; ++r)
        for (int c = 1; c < nc - 1; ++c)
        {
            const std::size_t k = static_cast<std::size_t>(r) * nc + c;
            if (!V[k]) continue;
            bool exit_cell = false, lower = false;
            for (int d = 0; d < 8; ++d)
            {
                const std::size_t q = static_cast<std::size_t>(r + lsdtt::grid::d8_clockwise_row[d]) * nc +
                                      (c + lsdtt::grid::d8_clockwise_col[d]);
                if (!V[q]) exit_cell = true;
                else if (Z[q] < Z[k]) lower = true;
            }
            if (exit_cell) continue;
            ++n_checked;
            if (!lower)
            {
                if (n_bad == 0) first = "(" + std::to_string(r) + "," + std::to_string(c) + ")";
                ++n_bad;
            }
        }
    check("F4 " + name + ": every valid non-exit cell (" + std::to_string(n_checked) +
              ") has a strictly lower neighbour",
          n_bad == 0, std::to_string(n_bad) + " without; first " + first);
}

// D8 accumulation in cells.
std::vector<double> d8_accumulation_cells(const lsdtt::lsdtt_raster_cpu& dem)
{
    const lsdtt::lsdtt_flowinfo fi = build_d8(dem);
    std::vector<double> acc = fi.accumulate();
    const double cell_area = dem.get_meta().cell_size * dem.get_meta().cell_size;
    for (double& a : acc) a /= cell_area;
    return acc;
}

std::string vector_string(const std::vector<double>& v)
{
    std::ostringstream os;
    for (std::size_t i = 0; i < v.size(); ++i) os << (i ? " " : "") << v[i];
    return os.str();
}

// Within each flat region, every raised (label > 0, mask > 0, not on the
// border) cell's z' is the same for equal masks and strictly increasing with
// the mask.
bool raise_strictly_increasing_with_mask(const lsdtt::lsdtt_raster_cpu& dem,
                                         const lsdtt::lsdtt_raster_cpu& resolved)
{
    const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(dem);
    const int nr = dem.get_meta().n_rows;
    const int nc = dem.get_meta().n_cols;
    struct raised_cell { std::int32_t label; std::int32_t mask; float z; };
    std::vector<raised_cell> raised;
    for (int r = 1; r < nr - 1; ++r)
        for (int c = 1; c < nc - 1; ++c)
        {
            const std::size_t k = static_cast<std::size_t>(r) * nc + c;
            if (m.flat_region_label[k] > 0 && m.mask[k] > 0)
                raised.push_back({m.flat_region_label[k], m.mask[k], resolved.get_data()[k]});
        }
    std::sort(raised.begin(), raised.end(), [](const raised_cell& a, const raised_cell& b)
              { return a.label != b.label ? a.label < b.label : a.mask < b.mask; });
    for (std::size_t i = 1; i < raised.size(); ++i)
    {
        if (raised[i].label != raised[i - 1].label) continue;
        const bool same_mask = raised[i].mask == raised[i - 1].mask;
        if (same_mask && bits_of(raised[i].z) != bits_of(raised[i - 1].z)) return false;
        if (!same_mask && !(raised[i].z > raised[i - 1].z)) return false;
    }
    return !raised.empty();
}

// Border cells bitwise unchanged.
bool border_unchanged(const lsdtt::lsdtt_raster_cpu& before, const lsdtt::lsdtt_raster_cpu& after)
{
    const int nr = before.get_meta().n_rows;
    const int nc = before.get_meta().n_cols;
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
        {
            if (r != 0 && r != nr - 1 && c != 0 && c != nc - 1) continue;
            const std::size_t k = static_cast<std::size_t>(r) * nc + c;
            if (bits_of(before.get_data()[k]) != bits_of(after.get_data()[k])) return false;
        }
    return true;
}


// -----------------------------------------------------------------------------
// RichDEM equality, F16 border rule, F4 on the Step 0 fixtures
// -----------------------------------------------------------------------------
void run_resolver_richdem_checks()
{
    std::cout << "\n=== Resolver: per-cell ULP raise == RichDEM ResolveFlats (Step 0) ===\n";

    struct fixture { std::string name; grid_f g; std::vector<std::int32_t> want; bool border_low_edges; };
    const std::vector<fixture> fixtures = {
        {"fixture 1 valley",              make_valley(),           flatten(k_valley_mask),                 false},
        {"fixture 2 open flat edge",      make_open_flat_edge(),   flatten(k_richdem_open_flat_edge_ulp), true},
        {"fixture 3 interior nodata",     make_valley_with_hole(), flatten(k_valley_hole_mask),            false},
        {"fixture 4 two terraces",        make_two_terraces(),     flatten(k_two_terraces_mask),           false},
        {"fixture 5 mesa",                make_mesa(),             flatten(k_richdem_mesa_ulp),            true},
        {"fixture 7 valley floor -50",    make_valley(-50.0f),     flatten(k_valley_mask),                 false},
        {"fixture 7 valley floor 4000",   make_valley(4000.0f),    flatten(k_valley_mask),                 false},
    };
    for (const fixture& fx : fixtures)
    {
        const lsdtt::lsdtt_raster_cpu dem = fx.g.raster();
        const lsdtt::flat_resolution_result res = resolve(dem);
        check_grid_equal("RichDEM " + fx.name + ": ULP raise == RichDEM grid, border included",
                         ulp_raise(dem, res.resolved), fx.want, fx.g.nc);
        check("RichDEM " + fx.name + ": no rim violations, no guarded regions",
              res.n_pairs_raised_above_surroundings == 0 &&
                  res.n_cells_raised_above_surroundings == 0 &&
                  res.n_rim_cells_without_descent == 0 && res.n_flats_near_zero_guarded == 0,
              result_string(res));
        if (fx.border_low_edges)
        {
            // F16: the pure mask is non-zero on border cells here, and they
            // must still come out bitwise unchanged.
            const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(dem);
            std::int64_t n_border_masked = 0;
            for (int r = 0; r < fx.g.nr; ++r)
                for (int c = 0; c < fx.g.nc; ++c)
                    if ((r == 0 || r == fx.g.nr - 1 || c == 0 || c == fx.g.nc - 1) &&
                        m.mask[static_cast<std::size_t>(r) * fx.g.nc + c] > 0)
                        ++n_border_masked;
            check("F16 " + fx.name + ": " + std::to_string(n_border_masked) +
                      " border cells with mask > 0, every border cell bitwise unchanged",
                  n_border_masked > 0 && border_unchanged(dem, res.resolved));
        }
        check_routable(fx.name, res.resolved);
    }
}


// -----------------------------------------------------------------------------
// F5: convergence on the valley
// -----------------------------------------------------------------------------
void run_f5_checks()
{
    std::cout << "\n=== F5: convergence on the valley ===\n";

    const lsdtt::lsdtt_raster_cpu valley = make_valley().raster();
    const std::vector<double> acc = d8_accumulation_cells(resolve(valley).resolved);
    std::vector<double> profile;
    for (int r = 1; r <= 9; ++r) profile.push_back(acc[static_cast<std::size_t>(r) * 24 + 12]);
    std::cout << "      float-step D8 accumulation (cells) at col 12, rows 1-9: "
              << vector_string(profile) << "\n";
    const auto argmax = std::max_element(profile.begin(), profile.end()) - profile.begin();
    check("F5 float step: argmax at row 5 and acc(5,12) >= 89",
          argmax == 4 && profile[4] >= 89.0, vector_string(profile));
    // Pinned on the first run, 2026-10-09. (The same numbers as the RichDEM
    // demo profile, although that came from a different router.)
    const std::vector<double> pinned = {2, 3, 4, 5, 104, 5, 4, 3, 2};
    check("F5 float step: profile == pinned {" + vector_string(pinned) + "}",
          profile == pinned, vector_string(profile));

    // Contrast: the default inline gradient drains the same flat in parallel lines.
    const std::vector<double> acc_pf = d8_accumulation_cells(lsdtt::fill_pits(valley, 1e-4f));
    std::vector<double> profile_pf;
    for (int r = 1; r <= 9; ++r) profile_pf.push_back(acc_pf[static_cast<std::size_t>(r) * 24 + 12]);
    const double mx = *std::max_element(profile_pf.begin(), profile_pf.end());
    const double mn = *std::min_element(profile_pf.begin(), profile_pf.end());
    std::cout << "      fill_pits(1e-4) profile: " << vector_string(profile_pf) << "\n";
    check("F5 contrast: fill_pits(valley, 1e-4) profile max/min <= 2 (parallel flow)",
          mn > 0.0 && mx / mn <= 2.0, vector_string(profile_pf));
}


// -----------------------------------------------------------------------------
// F8: rim one ULP above a big flat
// -----------------------------------------------------------------------------
void run_f8_checks()
{
    std::cout << "\n=== F8: float-step rim report (Step 0 fixture 6) ===\n";

    const lsdtt::lsdtt_raster_cpu dem = make_rim_1ulp().raster();
    const lsdtt::flat_resolution_result res = resolve(dem);
    std::cout << "      " << result_string(res) << "\n";
    check("F8 fixture 6: 701 pairs and 232 cells raised above surroundings (RichDEM: 701)",
          res.n_pairs_raised_above_surroundings == 701 &&
              res.n_cells_raised_above_surroundings == 232,
          result_string(res));
    // Pinned 0: every overtopped rim cell is on the raster border, i.e. an
    // exit, and every interior cell keeps a lower neighbour by the mask's
    // descent property. So the router has nothing to refuse.
    check("F8 fixture 6: n_rim_cells_without_descent == 0 (pinned)",
          res.n_rim_cells_without_descent == 0, result_string(res));
    check_routable("fixture 6 rim 1 ULP", res.resolved);

    {
        // A one-cell knob 1 ULP above the valley floor, inside the flat. It is
        // not an exit, the flat around it is raised by >= 4 ULP, so the single
        // Barnes pass (round 1, RichDEM) leaves it with no lower neighbour and
        // the router's existing error fires on it. (Step 11b: this moved to
        // max_rounds = 1 with the final pass off; the default now refills and
        // re-resolves it, F21.)
        const lsdtt::flat_resolution_result knob = single_pass(make_knob().raster());
        std::string err;
        try { (void)build_d8(knob.resolved); }
        catch (const std::exception& e) { err = e.what(); }
        check("F8 knob 1 ULP above a flat, single pass: 1 rim cell without descent, 8 pairs,"
              " and the router refuses it at (5,12)",
              knob.n_rim_cells_without_descent == 1 &&
                  knob.n_pairs_raised_above_surroundings == 8 &&
                  knob.n_cells_raised_above_surroundings == 8 &&
                  err.find("could not assign a receiver at row 5, col 12") != std::string::npos,
              result_string(knob) + "; router: '" + err + "'");
        const lsdtt::flat_resolution_result def = resolve(make_knob().raster());
        check("F8 knob, defaults: round-1 fields keep the single-pass values (8 pairs, 8 cells,"
              " 1 without descent); final rim count 0",
              def.round1_n_pairs_raised_above_surroundings == 8 &&
                  def.round1_n_cells_raised_above_surroundings == 8 &&
                  def.round1_rim_cells_without_descent == 1 &&
                  def.n_rim_cells_without_descent == 0,
              result_string(def));
        check_routable("knob 1 ULP, defaults", def.resolved);
    }
}


// -----------------------------------------------------------------------------
// F9: near zero
// -----------------------------------------------------------------------------

// Float32 one-step slopes (z - z_r) / dist along every in-grid D8 receiver.
// Returns {min slope, number of exact zeros, number of steps}.
struct float_slopes { float min = std::numeric_limits<float>::infinity(); std::int64_t n_zero = 0; std::int64_t n = 0; };

float_slopes d8_float_slopes(const lsdtt::lsdtt_raster_cpu& dem)
{
    const lsdtt::lsdtt_flowinfo fi = build_d8(dem);
    const int   nc = dem.get_meta().n_cols;
    const float L  = static_cast<float>(dem.get_meta().cell_size);
    const std::vector<float>& Z = dem.get_data();
    float_slopes out;
    for (std::int64_t k = 0; k < static_cast<std::int64_t>(Z.size()); ++k)
    {
        if (!fi.is_valid_cell(k) || fi.is_outlet(k)) continue;
        const std::int64_t rk = fi.receiver_of(k);
        const bool diagonal = (rk / nc != k / nc) && (rk % nc != k % nc);
        const float dist  = diagonal ? lsdtt::grid::k_sqrt2_f * L : L;
        const float slope = (Z[k] - Z[rk]) / dist;
        out.min = std::min(out.min, slope);
        if (slope == 0.0f) ++out.n_zero;
        ++out.n;
    }
    return out;
}

void run_f9_checks()
{
    std::cout << "\n=== F9: near-zero flats ===\n";

    const lsdtt::lsdtt_raster_cpu zero = make_valley(0.0f).raster();
    {
        const lsdtt::flat_resolution_result res = resolve(zero);
        const float_slopes s = d8_float_slopes(res.resolved);
        const double bound = (1.0 / 8388608.0) / (std::sqrt(2.0) * 10.0) * (1.0 - 1e-6);
        std::cout << "      floor 0.0, guard on: min float32 D8 slope " << std::setprecision(9)
                  << s.min << " over " << s.n << " steps (bound " << bound << ")\n";
        check("F9(i) floor 0.0, guard on: every float32 D8 slope > 0 and >= 2^-23/(sqrt2 L)",
              s.n > 0 && s.n_zero == 0 && s.min > 0.0f && static_cast<double>(s.min) >= bound,
              "min " + std::to_string(s.min) + ", zeros " + std::to_string(s.n_zero));
        check("F9(i) floor 0.0, guard on: n_flats_near_zero_guarded == 1",
              res.n_flats_near_zero_guarded == 1, result_string(res));
        check_routable("floor 0.0 guard on", res.resolved);
    }
    {
        const lsdtt::flat_resolution_result res = resolve(zero, /*guard=*/false);
        std::string err;
        float_slopes s;
        try { s = d8_float_slopes(res.resolved); }
        catch (const std::exception& e) { err = e.what(); }
        std::cout << "      floor 0.0, guard OFF: " << s.n_zero << " of " << s.n
                  << " float32 D8 slopes are exactly 0\n";
        check("F9(ii) floor 0.0, guard OFF: the double D8 still builds, but some float32"
              " slope is exactly 0 (why the guard exists)",
              err.empty() && s.n_zero > 0 && res.n_flats_near_zero_guarded == 0, err);
    }
    for (const float floor : {-50.0f, -0.0f})
    {
        const std::string name = floor == -50.0f ? "floor -50.0" : "floor -0.0";
        const lsdtt::lsdtt_raster_cpu dem = make_valley(floor).raster();
        const lsdtt::flat_resolution_result res = resolve(dem);
        check("F9(iii) " + name + ": raise strictly increasing with mask, equal for equal mask",
              raise_strictly_increasing_with_mask(dem, res.resolved));
        check("F9(iii) " + name + ": guarded regions " + (floor == -50.0f ? "0" : "1"),
              res.n_flats_near_zero_guarded == (floor == -50.0f ? 0 : 1), result_string(res));
        check_routable(name, res.resolved);
    }
}


// -----------------------------------------------------------------------------
// F4 / F10 / F12 on the fractal and fixture 6
// -----------------------------------------------------------------------------
void run_fractal_resolver_checks()
{
    std::cout << "\n=== F4 / F10 / F12: filled fractal, idempotence, determinism ===\n";

    const lsdtt::lsdtt_raster_cpu fractal = make_quantised_fractal(/*filled=*/true);
    const lsdtt::flat_resolution_result r1 = resolve(fractal, true, 1);
    const lsdtt::flat_resolution_result r4 = resolve(fractal, true, 4);
    std::cout << "      filled fractal: " << result_string(r1) << "\n";
    check_routable("filled fractal", r1.resolved);
    check("F12 filled fractal: n_threads 1 vs 4 bitwise-identical raster and diagnostics",
          same_raster_bits(r1.resolved, r4.resolved) && same_diagnostics(r1, r4));
    check("F4 filled fractal: no rim cell without descent", r1.n_rim_cells_without_descent == 0,
          result_string(r1));

    const lsdtt::lsdtt_raster_cpu rim = make_rim_1ulp().raster();
    const lsdtt::flat_resolution_result s1 = resolve(rim, true, 1);
    const lsdtt::flat_resolution_result s4 = resolve(rim, true, 4);
    check("F12 fixture 6: n_threads 1 vs 4 bitwise-identical raster and diagnostics",
          same_raster_bits(s1.resolved, s4.resolved) && same_diagnostics(s1, s4));

    // F10: nothing left to resolve.
    for (const auto& [name, once] : std::vector<std::pair<std::string, lsdtt::lsdtt_raster_cpu>>{
             {"valley", resolve(make_valley().raster()).resolved}, {"filled fractal", r1.resolved}})
    {
        const lsdtt::flat_resolution_result twice = resolve(once);
        check("F10 " + name + ": resolving again is bitwise unchanged with no NO_FLOW cells",
              same_raster_bits(once, twice.resolved) && twice.mask_diagnostics.n_no_flow == 0 &&
                  twice.max_raise_m == 0.0,
              counts_string(twice.mask_diagnostics));
    }
}


// -----------------------------------------------------------------------------
// F13: interior nodata hole
// -----------------------------------------------------------------------------
void run_f13_checks()
{
    std::cout << "\n=== F13: flat draining into an interior nodata hole ===\n";

    const lsdtt::lsdtt_raster_cpu dem = make_valley_with_hole().raster();
    const lsdtt::flat_resolution_result res = resolve(dem);
    const lsdtt::lsdtt_flowinfo fi = build_d8(res.resolved);

    bool ring_outlets = true;
    std::vector<std::int64_t> ring;
    for (int d = 0; d < 8; ++d)
    {
        const std::int64_t k = (5 + lsdtt::grid::d8_clockwise_row[d]) * 24 +
                               (12 + lsdtt::grid::d8_clockwise_col[d]);
        ring.push_back(k);
        if (!fi.is_outlet(k)) ring_outlets = false;
    }
    check("F13 the eight hole-adjacent cells are raised (2 ULP) and are D8 outlets",
          ring_outlets && ulp_raise(dem, res.resolved)[ring[0]] == 2);

    // Every flat cell east of the divide (cols 8-22) ends at a hole-ring outlet.
    std::int64_t n_cells = 0, n_to_hole = 0;
    for (int r = 1; r <= 9; ++r)
        for (int c = 8; c <= 22; ++c)
        {
            std::int64_t k = static_cast<std::int64_t>(r) * 24 + c;
            if (!fi.is_valid_cell(k)) continue;
            ++n_cells;
            while (!fi.is_outlet(k)) k = fi.receiver_of(k);
            if (std::find(ring.begin(), ring.end(), k) != ring.end()) ++n_to_hole;
        }
    check("F13 every flat cell in cols 8-22 (" + std::to_string(n_cells) + ") drains to the hole",
          n_cells > 0 && n_to_hole == n_cells,
          std::to_string(n_to_hole) + " of " + std::to_string(n_cells));
    check_routable("interior nodata hole", res.resolved);
}


// -----------------------------------------------------------------------------
// F17 (resolver part): the Step 2 edge cases go through the resolver
// -----------------------------------------------------------------------------
void run_f17_resolver_checks()
{
    std::cout << "\n=== F17: edge cases through the resolver ===\n";

    auto no_throw = [](const lsdtt::lsdtt_raster_cpu& dem, lsdtt::flat_resolution_result& out)
    {
        try { out = resolve(dem); }
        catch (const std::exception& e) { return std::string(e.what()); }
        return std::string();
    };

    // Rasters with no valid non-exit cell: unchanged, nothing to route-check.
    {
        grid_f all_nd(5, 6, 0.0f);
        for (int r = 0; r < 5; ++r)
            for (int c = 0; c < 6; ++c) all_nd.set_nodata(r, c, static_cast<float>(k_nodata));
        for (const auto& [name, g] : std::vector<std::pair<std::string, grid_f>>{
                 {"1x1", grid_f(1, 1, 50.0f)}, {"2x2", grid_f(2, 2, 50.0f)}, {"all nodata", all_nd}})
        {
            const lsdtt::lsdtt_raster_cpu dem = g.raster();
            lsdtt::flat_resolution_result res;
            const std::string err = no_throw(dem, res);
            check("F17 resolver " + name + ": no throw, output bitwise unchanged",
                  err.empty() && same_raster_bits(dem, res.resolved), err);
        }
    }

    // Rasters with valid non-exit cells.
    auto two_flats = []()
    {
        grid_f g(9, 15, 110.0f);
        g.fill_box(1, 7, 1, 3, 100.0f);  g.at(4, 0)  = 99.0f;
        g.fill_box(1, 7, 5, 13, 100.0f); g.at(4, 14) = 99.0f;
        return g;
    };
    auto diagonal = []()
    {
        grid_f g(9, 12, 0.0f);
        for (int r = 0; r < 9; ++r)
            for (int c = 0; c < 12; ++c) g.at(r, c) = 200.0f + r + c;
        g.fill_box(1, 3, 1, 4, 100.0f);
        g.fill_box(4, 7, 5, 10, 100.0f);
        g.at(2, 0) = 99.0f;
        return g;
    };
    grid_f two_outlets = make_valley();
    two_outlets.at(5, 23) = 99.0f;
    const float nan = std::numeric_limits<float>::quiet_NaN();

    const std::vector<std::pair<std::string, lsdtt::lsdtt_raster_cpu>> cases = {
        {"3x3 all equal",            grid_f(3, 3, 50.0f).raster()},
        {"one elevation everywhere", grid_f(6, 7, 7.0f).raster()},
        {"two same-elevation flats", two_flats().raster()},
        {"diagonal-only join",       diagonal().raster()},
        {"two outlets",              two_outlets.raster()},
        {"NaN nodata hole",
         make_valley_with_hole(nan).raster(10.0, std::numeric_limits<double>::quiet_NaN())},
    };
    for (const auto& [name, dem] : cases)
    {
        lsdtt::flat_resolution_result res;
        const std::string err = no_throw(dem, res);
        check("F17 resolver " + name + ": no throw, no rim cell without descent",
              err.empty() && res.n_rim_cells_without_descent == 0, err + " " + result_string(res));
        if (err.empty()) check_routable(name, res.resolved);
    }
    {
        // The 3x3 centre (mask 4) is the only raised cell.
        lsdtt::flat_resolution_result res;
        (void)no_throw(grid_f(3, 3, 50.0f).raster(), res);
        std::vector<std::int32_t> want(9, 0);
        want[4] = 4;
        check_grid_equal("F17 resolver 3x3: only the centre is raised, by 4 ULP",
                         ulp_raise(grid_f(3, 3, 50.0f).raster(), res.resolved), want, 3);
    }
    {
        // NaN nodata gives the same raised raster as the -9999 hole, apart
        // from the invalid cell's data value.
        const lsdtt::flat_resolution_result a = resolve(make_valley_with_hole().raster());
        const lsdtt::flat_resolution_result b = resolve(
            make_valley_with_hole(nan).raster(10.0, std::numeric_limits<double>::quiet_NaN()));
        bool same = true;
        for (std::size_t k = 0; k < a.resolved.get_data().size(); ++k)
            if (a.resolved.get_mask()[k] &&
                bits_of(a.resolved.get_data()[k]) != bits_of(b.resolved.get_data()[k]))
                same = false;
        check("F17 resolver NaN nodata: valid cells bitwise equal to the -9999 hole fixture",
              same && same_diagnostics(a, b));
    }
}


// -----------------------------------------------------------------------------
// F18 guard bound; method dispatch; no-outlet message
// -----------------------------------------------------------------------------
void run_f18_and_api_checks()
{
    std::cout << "\n=== F18: near-zero guard bound; method dispatch; no-outlet input ===\n";

    // At z = 0.5 the result reaches 2.0 at mask = 1.5 * 2^23 = 12582912. Real
    // flats cannot get there: a mask of ~1.26e7 needs a flat millions of cells
    // across.
    const std::int32_t at_bound = 12582912;
    bool threw = false;
    try { (void)lsdtt::near_zero_guard_step(0.5f, at_bound); }
    catch (const std::logic_error&) { threw = true; }
    check("F18 near_zero_guard_step(0.5, 12582912) (result 2.0) throws std::logic_error", threw);

    const float below      = lsdtt::near_zero_guard_step(0.5f, at_bound - 1);
    const float below_prev = lsdtt::near_zero_guard_step(0.5f, at_bound - 2);
    check("F18 mask 12582911 gives a value < 2 and > the value for mask 12582910",
          below < 2.0f && below > below_prev,
          hex_bits(below) + " vs " + hex_bits(below_prev));
    check("F18 guard step at mask 0 and 1 from 0.0: 0.0 and 2^-23",
          lsdtt::near_zero_guard_step(0.0f, 0) == 0.0f &&
              lsdtt::near_zero_guard_step(0.0f, 1) == std::ldexp(1.0f, -23));

    auto what_of = [](lsdtt::flat_resolution_choice method, const lsdtt::lsdtt_raster_cpu& dem)
    {
        lsdtt::flat_resolution_options opt;
        opt.method = method;
        try { (void)lsdtt::resolve_flats_barnes2014b(dem, opt); }
        catch (const std::invalid_argument& e) { return std::string("invalid_argument: ") + e.what(); }
        catch (const std::logic_error& e)      { return std::string("logic_error: ") + e.what(); }
        catch (...)                            { return std::string("<other>"); }
        return std::string();
    };
    const lsdtt::lsdtt_raster_cpu valley = make_valley().raster();
    const std::string grad = what_of(lsdtt::flat_resolution_choice::barnes2014b_gradient, valley);
    check("API barnes2014b_gradient with the default min_slope (1e-4) does not throw",
          grad.empty(), grad);
    const std::string inl = what_of(lsdtt::flat_resolution_choice::inline_gradient, valley);
    check("API inline_gradient throws std::invalid_argument",
          inl.rfind("invalid_argument: lsdtt::resolve_flats_barnes2014b: inline_gradient", 0) == 0,
          inl);

    grid_f closed = make_valley();
    closed.at(5, 0) = 110.0f;
    const std::string no_outlet =
        what_of(lsdtt::flat_resolution_choice::barnes2014b_float_step, closed.raster());
    check("API no-outlet input: the mask's message propagates unchanged",
          no_outlet == "invalid_argument: " + no_outlet_message(198, 1), no_outlet);
}


// =============================================================================
// Resolver (Step 4): barnes2014b_gradient
// =============================================================================

// Steepest-descent D8 slope of cell k in the router's arithmetic (lsdtt_flowinfo:
// dz in double, cardinal L, diagonal L * sqrt(2) in double), over valid in-grid
// neighbours. 0 if no neighbour is lower.
double steepest_d8_slope(const lsdtt::lsdtt_raster_cpu& dem, std::int64_t k)
{
    const int    nr   = dem.get_meta().n_rows;
    const int    nc   = dem.get_meta().n_cols;
    const double L    = dem.get_meta().cell_size;
    const double diag = L * lsdtt::grid::k_sqrt2_d;
    const std::vector<float>&        Z = dem.get_data();
    const std::vector<std::uint8_t>& V = dem.get_mask();
    const int r = static_cast<int>(k / nc), c = static_cast<int>(k % nc);
    double best = 0.0;
    for (int d = 0; d < 8; ++d)
    {
        const int rr = r + lsdtt::grid::d8_clockwise_row[d];
        const int cc = c + lsdtt::grid::d8_clockwise_col[d];
        if (rr < 0 || rr >= nr || cc < 0 || cc >= nc) continue;
        const std::size_t q = static_cast<std::size_t>(rr) * nc + cc;
        if (!V[q]) continue;
        const double dz = static_cast<double>(Z[k]) - static_cast<double>(Z[q]);
        if (dz <= 0.0) continue;
        best = std::max(best, dz / (lsdtt::grid::d8_clockwise_is_diagonal(d) ? diag : L));
    }
    return best;
}

// Independent measurement of min_effective_gradient when every region is
// gradient-resolved: min over the input's NO_FLOW cells of the steepest D8
// slope on the output.
double measured_min_gradient(const lsdtt::lsdtt_raster_cpu& before,
                             const lsdtt::lsdtt_raster_cpu& after)
{
    const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(before);
    const towards_reference ref = compute_towards_reference(before, m.flat_region_label);
    double out = std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k < ref.no_flow.size(); ++k)
        if (ref.no_flow[k]) out = std::min(out, steepest_d8_slope(after, static_cast<std::int64_t>(k)));
    return out;
}

// The gradient option's unit by hand: u = min_slope * sqrt(2) * L, and
// u_q = ceil(u / q) * q.
double hand_u(float min_slope, double L)
{
    return static_cast<double>(min_slope) * (L * lsdtt::grid::k_sqrt2_d);
}
double hand_u_q(double u, double q) { return std::ceil(u / q) * q; }

// Exact-gradient checks on a single-region fixture at z_f with no binade
// crossing (F6, F19(i)):
//   * every raised cell's raise is exactly mask * u_q (so u_q is derivable);
//   * every NO_FLOW cell's steepest D8 slope (double) is >= min_slope, no
//     tolerance;
//   * every drop to a NO_FLOW towards-parent is in [u_q, 3 u_q] (slope at most
//     3 u_q / L), and every drop to a low-edge parent is >= 2 u_q.
void check_exact_gradient(const std::string& name, const lsdtt::lsdtt_raster_cpu& dem,
                          const lsdtt::flat_resolution_result& res, float z_f, double u_q,
                          float min_slope)
{
    const int nr = dem.get_meta().n_rows;
    const int nc = dem.get_meta().n_cols;
    const double L = dem.get_meta().cell_size;
    const std::vector<float>& Zr = res.resolved.get_data();
    const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(dem);
    const towards_reference ref = compute_towards_reference(dem, m.flat_region_label);

    std::int64_t n_raised = 0, n_raise_bad = 0;
    for (int r = 1; r < nr - 1; ++r)
        for (int c = 1; c < nc - 1; ++c)
        {
            const std::size_t k = static_cast<std::size_t>(r) * nc + c;
            if (m.flat_region_label[k] <= 0 || m.mask[k] <= 0) continue;
            ++n_raised;
            if (static_cast<double>(Zr[k]) - static_cast<double>(z_f) != m.mask[k] * u_q) ++n_raise_bad;
        }
    check("F6/F19 " + name + ": every raised cell (" + std::to_string(n_raised) +
              ") is raised by exactly mask * u_q",
          n_raised > 0 && n_raise_bad == 0, std::to_string(n_raise_bad) + " differ");

    std::int64_t n_nf = 0, n_below = 0, n_bad_interior = 0, n_bad_low = 0;
    double min_slope_seen = std::numeric_limits<double>::infinity();
    double max_interior_drop = 0.0, max_low_drop = 0.0;
    for (int r = 1; r < nr - 1; ++r)
        for (int c = 1; c < nc - 1; ++c)
        {
            const std::size_t k = static_cast<std::size_t>(r) * nc + c;
            if (!ref.no_flow[k]) continue;
            ++n_nf;
            const double s = steepest_d8_slope(res.resolved, static_cast<std::int64_t>(k));
            min_slope_seen = std::min(min_slope_seen, s);
            if (!(s >= static_cast<double>(min_slope))) ++n_below;
            for (int d = 0; d < 8; ++d)
            {
                const std::size_t q =
                    static_cast<std::size_t>(r + lsdtt::grid::d8_clockwise_row[d]) * nc +
                    (c + lsdtt::grid::d8_clockwise_col[d]);
                if (m.flat_region_label[q] != m.flat_region_label[k] || ref.t[q] != ref.t[k] - 1)
                    continue;
                const double drop = static_cast<double>(Zr[k]) - static_cast<double>(Zr[q]);
                if (ref.low[q])
                {
                    max_low_drop = std::max(max_low_drop, drop);
                    if (drop < 2.0 * u_q) ++n_bad_low;
                }
                else
                {
                    max_interior_drop = std::max(max_interior_drop, drop);
                    if (drop < u_q || drop > 3.0 * u_q) ++n_bad_interior;
                }
            }
        }
    std::cout << "      " << name << ": min steepest D8 slope " << std::setprecision(9)
              << min_slope_seen << " (min_slope " << static_cast<double>(min_slope)
              << "), max interior towards drop " << max_interior_drop / u_q
              << " u_q (slope " << max_interior_drop / L << " <= 3 u_q / L = " << 3.0 * u_q / L
              << "), max low-edge drop " << max_low_drop / u_q << " u_q\n";
    check("F6/F19 " + name + ": every NO_FLOW cell (" + std::to_string(n_nf) +
              ") has a steepest D8 slope >= min_slope EXACTLY",
          n_nf > 0 && n_below == 0, std::to_string(n_below) + " below; min " +
                                        std::to_string(min_slope_seen));
    check("F6/F19 " + name + ": drops to NO_FLOW towards-parents in [u_q, 3 u_q]"
              " (slope <= 3 u_q / L), to low-edge parents >= 2 u_q",
          n_bad_interior == 0 && n_bad_low == 0,
          std::to_string(n_bad_interior) + " interior, " + std::to_string(n_bad_low) + " low-edge");
}

// Every raised cell's raise is strictly increasing in the mask, every border
// cell is unchanged, and the raised set equals the float-step one.
bool same_raised_cells(const lsdtt::lsdtt_raster_cpu& dem, const lsdtt::lsdtt_raster_cpu& a,
                       const lsdtt::lsdtt_raster_cpu& b)
{
    const std::vector<float>& z0 = dem.get_data();
    for (std::size_t k = 0; k < z0.size(); ++k)
    {
        if (!dem.get_mask()[k]) continue;
        const bool ra = bits_of(a.get_data()[k]) != bits_of(z0[k]);
        const bool rb = bits_of(b.get_data()[k]) != bits_of(z0[k]);
        if (ra != rb) return false;
    }
    return true;
}


// -----------------------------------------------------------------------------
// F6: exact gradient on the valley
// -----------------------------------------------------------------------------
void run_f6_checks()
{
    std::cout << "\n=== F6: barnes2014b_gradient on the valley (10 m cells, floor 100) ===\n";

    const lsdtt::lsdtt_raster_cpu dem = make_valley().raster();
    const lsdtt::flat_resolution_result res = resolve_gradient(dem);
    std::cout << "      " << gradient_string(res) << "\n";

    // By hand: ULP at 100 is 2^-17 (binade [64, 128)); the top 100 + 48 u_q
    // stays in it.
    const double u   = hand_u(1.0e-4f, 10.0);
    const double q   = std::ldexp(1.0, -17);
    const double u_q = hand_u_q(u, q);
    std::cout << "      u = " << std::setprecision(12) << u << " m, q = " << q << " m, u_q = "
              << u_q << " m (" << u_q / q << " q)\n";

    check("F6 valley: nothing capped, nothing fell back, unit not quantised up",
          res.n_flats_gradient_capped == 0 && res.n_flats_float_fallback == 0 &&
              res.n_flats_unit_quantised_up == 0,
          gradient_string(res));
    check_exact_gradient("valley 100 m", dem, res, 100.0f, u_q, 1.0e-4f);
    check("F6 valley: max_raise_m == max_mask (48) * u_q",
          res.mask_diagnostics.max_mask == 48 && res.max_raise_m == 48.0 * u_q,
          std::to_string(res.max_raise_m) + " vs " + std::to_string(48.0 * u_q));
    check("F6 valley: max_unit_inflation == u_q / u (hand)",
          res.max_unit_inflation == u_q / u, std::to_string(res.max_unit_inflation));
    const double measured = measured_min_gradient(dem, res.resolved);
    check("F6 valley: min_effective_gradient >= min_slope and == the measured minimum",
          res.min_effective_gradient >= static_cast<double>(1.0e-4f) &&
              res.min_effective_gradient == measured,
          std::to_string(res.min_effective_gradient) + " vs " + std::to_string(measured));
    check("F6 valley: no rim violations",
          res.n_pairs_raised_above_surroundings == 0 && res.n_rim_cells_without_descent == 0,
          gradient_string(res));
    check_routable("gradient valley", res.resolved);
}


// -----------------------------------------------------------------------------
// F7 / F7b: rim protection
// -----------------------------------------------------------------------------

// 64 x 64: a one-cell surround at 120 on the raster border, an INTERIOR rim
// ring at `rim` (rows/cols 1 and 62), the 60 x 60 flat at 100 inside it, and
// one outlet: (31, 0) = 99 with the rim cell (31, 1) cut down to 99.5. The rim
// cells drain only into the flat, so raising the flat to the rim would leave
// them without descent.
grid_f make_rimmed_flat(float rim)
{
    grid_f g(64, 64, 120.0f);
    g.fill_box(1, 62, 1, 62, rim);
    g.fill_box(2, 61, 2, 61, 100.0f);
    g.at(31, 0) = 99.0f;
    g.at(31, 1) = 99.5f;
    return g;
}

void run_f7_checks()
{
    std::cout << "\n=== F7: rim protection (60 x 60 flat at 100, interior rim at 100.01) ===\n";

    const float rim = 100.01f;
    const lsdtt::lsdtt_raster_cpu dem = make_rimmed_flat(rim).raster();
    const lsdtt::flat_resolution_result res = resolve_gradient(dem);
    std::cout << "      " << gradient_string(res) << "\n";
    std::cout << "      " << counts_string(res.mask_diagnostics) << "\n";

    float max_flat = -std::numeric_limits<float>::infinity();
    for (int r = 2; r <= 61; ++r)
        for (int c = 2; c <= 61; ++c)
            max_flat = std::max(max_flat, res.resolved.get_data()[static_cast<std::size_t>(r) * 64 + c]);
    std::cout << "      highest flat cell " << std::setprecision(9) << max_flat << " (rim " << rim
              << ")\n";

    check("F7 one region, capped, not fallen back",
          res.mask_diagnostics.n_flat_regions == 1 && res.n_flats_gradient_capped == 1 &&
              res.n_flats_float_fallback == 0,
          gradient_string(res));
    check("F7 0 < min_effective_gradient < 1e-4 (capped flats fall below min_slope)",
          res.min_effective_gradient > 0.0 && res.min_effective_gradient < 1.0e-4,
          std::to_string(res.min_effective_gradient));
    check("F7 min_effective_gradient == the measured minimum",
          res.min_effective_gradient == measured_min_gradient(dem, res.resolved));
    check("F7 no flat cell reaches the rim value", max_flat < rim);
    check("F7 no pair raised above surroundings, no rim cell without descent",
          res.n_pairs_raised_above_surroundings == 0 && res.n_rim_cells_without_descent == 0,
          gradient_string(res));
    check_routable("rimmed flat, gradient", res.resolved);

    const lsdtt::flat_resolution_result r1 = resolve_gradient(dem, 1);
    const lsdtt::flat_resolution_result r4 = resolve_gradient(dem, 4);
    check("F12 gradient rimmed flat: n_threads 1 vs 4 bitwise-identical raster and diagnostics",
          same_raster_bits(r1.resolved, r4.resolved) && same_diagnostics(r1, r4) &&
              same_raster_bits(r1.resolved, res.resolved));

    std::cout << "\n=== F7b: rim 3 ULPs above the flat: quantised cap 0 -> float-step fallback ===\n";
    const float rim3 = lsdtt::step_up_float32(100.0f, 3);
    const lsdtt::lsdtt_raster_cpu dem3 = make_rimmed_flat(rim3).raster();
    // Step 11b: the single-pass assertions run with max_rounds = 1 and the
    // final pass off; the defaults (two rounds) are checked after them.
    const lsdtt::flat_resolution_result g3 =
        single_pass(dem3, lsdtt::flat_resolution_choice::barnes2014b_gradient);
    const lsdtt::flat_resolution_result f3 = single_pass(dem3);
    std::cout << "      gradient:   " << gradient_string(g3) << "\n";
    std::cout << "      float step: " << result_string(f3) << "\n";
    check("F7b single pass: one region, capped and fallen back",
          g3.n_flats_gradient_capped == 1 && g3.n_flats_float_fallback == 1, gradient_string(g3));
    check("F7b single pass: output bitwise equal to the float-step option",
          same_raster_bits(g3.resolved, f3.resolved));
    check("F7b single pass: violations as under float step: pairs > 0, same pair, cell and"
          " rim counts",
          g3.n_pairs_raised_above_surroundings > 0 &&
              g3.n_pairs_raised_above_surroundings == f3.n_pairs_raised_above_surroundings &&
              g3.n_cells_raised_above_surroundings == f3.n_cells_raised_above_surroundings &&
              g3.n_rim_cells_without_descent == f3.n_rim_cells_without_descent &&
              g3.n_rim_cells_without_descent > 0,
          gradient_string(g3));
    check("F7b single pass: no gradient-resolved region left: min_effective_gradient is +inf,"
          " inflation 1",
          std::isinf(g3.min_effective_gradient) && g3.max_unit_inflation == 1.0,
          gradient_string(g3));

    // Defaults: round 2 refills the 239 stranded rim cells and re-resolves
    // them; that region is capped and falls back too, so the two options still
    // agree bitwise. Pinned on the first run (2026-10-09).
    const lsdtt::flat_resolution_result g3d = resolve_gradient(dem3);
    const lsdtt::flat_resolution_result f3d = resolve(dem3);
    std::cout << "      defaults, gradient:   " << gradient_string(g3d) << ", rounds "
              << g3d.n_rounds << "\n";
    check("F7b defaults: 2 rounds (239, 0), capped 2, fallback 2 (summed over rounds), round-1"
          " counts == the single pass, no final pass",
          g3d.n_rounds == 2 &&
              g3d.cells_without_descent_per_round == std::vector<std::int64_t>{239, 0} &&
              g3d.n_flats_gradient_capped == 2 && g3d.n_flats_float_fallback == 2 &&
              g3d.round1_n_pairs_raised_above_surroundings == g3.n_pairs_raised_above_surroundings &&
              g3d.round1_rim_cells_without_descent == g3.n_rim_cells_without_descent &&
              g3d.n_cells_final_pass == 0 && g3d.n_rim_cells_without_descent == 0,
          gradient_string(g3d));
    check("F7b defaults: gradient output bitwise equal to the float-step output",
          same_raster_bits(g3d.resolved, f3d.resolved));
    check_routable("F7b defaults, gradient", g3d.resolved);
    check_routable("F7b defaults, float step", f3d.resolved);
}


// -----------------------------------------------------------------------------
// F19: quantisation
// -----------------------------------------------------------------------------
void run_f19_checks()
{
    std::cout << "\n=== F19(i): 1 m cells at 4000 m (u < ULP) ===\n";
    {
        const lsdtt::lsdtt_raster_cpu dem = make_valley(4000.0f).raster(1.0);
        const lsdtt::flat_resolution_result res = resolve_gradient(dem);
        std::cout << "      " << gradient_string(res) << "\n";
        const double u = hand_u(1.0e-4f, 1.0);
        const double q = std::ldexp(1.0, -12);   // ULP in [2048, 4096)
        std::cout << "      u = " << std::setprecision(12) << u << " m < q = " << q << " m\n";
        check("F19(i) u < q, u_q == q: n_flats_unit_quantised_up == 1, max_unit_inflation == q/u",
              u < q && hand_u_q(u, q) == q && res.n_flats_unit_quantised_up == 1 &&
                  res.max_unit_inflation == q / u && res.n_flats_gradient_capped == 0 &&
                  res.n_flats_float_fallback == 0,
              gradient_string(res));
        check_exact_gradient("valley 4000 m, 1 m cells", dem, res, 4000.0f, q, 1.0e-4f);
        check("F19(i) min_effective_gradient >= min_slope and == the measured minimum",
              res.min_effective_gradient >= static_cast<double>(1.0e-4f) &&
                  res.min_effective_gradient == measured_min_gradient(dem, res.resolved),
              gradient_string(res));
        check_routable("gradient valley 4000 m, 1 m cells", res.resolved);
    }

    std::cout << "\n=== F19(ii): valley floor 1023.95, raise crosses 1024 ===\n";
    {
        const lsdtt::lsdtt_raster_cpu dem = make_valley(1023.95f).raster();
        const lsdtt::flat_resolution_result res = resolve_gradient(dem);
        float max_flat = -std::numeric_limits<float>::infinity();
        for (int r = 1; r <= 9; ++r)
            for (int c = 1; c <= 22; ++c)
                max_flat = std::max(max_flat, res.resolved.get_data()[static_cast<std::size_t>(r) * 24 + c]);
        const double measured = measured_min_gradient(dem, res.resolved);
        std::cout << "      " << gradient_string(res) << "\n      highest flat cell "
                  << std::setprecision(9) << max_flat << ", measured min steepest slope "
                  << measured << "\n";
        check("F19(ii) the raise crosses 1024.0 (fixture does what it claims)", max_flat > 1024.0f);
        if (res.n_flats_float_fallback == 0)
        {
            check("F19(ii) gradient-resolved: reported min_effective_gradient == measured minimum",
                  res.min_effective_gradient == measured, gradient_string(res));
        }
        else
        {
            check("F19(ii) fell back: one region, float steps", res.n_flats_float_fallback == 1,
                  gradient_string(res));
        }
        check_routable("gradient valley crossing 1024", res.resolved);
    }
}


// -----------------------------------------------------------------------------
// F20: a gradient ramp that fails the float32 verification and falls back.
//
// Mechanism. q is the float32 ULP at the largest magnitude the region spans.
// When the ramp crosses a power of two (here 1024.0, ULP 2^-14 below and
// q = 2^-13 above) and z_f is an ODD multiple of q/2 (i.e. of its own ULP
// 2^-14), every exact value z_f + m*q above 1024 lies exactly halfway between
// two float32 neighbours. Round-half-to-even sends m and m+1 to the same float
// for every other m, so half of the one-unit mask steps above 1024 become ZERO
// drops. Where every lower-mask neighbour of a NO_FLOW cell is exactly one
// unit down and rounds level with it, the cell has no strictly lower final
// neighbour: verification condition (a) fails and the region is re-raised with
// float steps. With z_f an EVEN multiple of q/2 every z_f + m*q is a float
// and nothing rounds (controls).
//
// Fixture: the Step 0 valley (11 x 24, max_mask 48) with 1 m cells, so the
// ramp (48 q = 5.9e-3 m) crosses 1024 from a floor just below it.
//   (i)   uncapped: walls at floor + 10, min_slope 5e-5. u = 7.07e-5 m < q, so
//         u_q = q; u_q / (sqrt(2) L) = 8.6e-5 >= 5e-5, so the "one extra q"
//         rule does not fire. Floor 1024 - 2^-14 (odd): verification fails.
//         Counters: capped 0, fallback 1 (this is the only path that gives
//         fallback without capped), quantised up 1 (counted before fallback),
//         max_unit_inflation 1 (fallback regions excluded),
//         min_effective_gradient +inf.
//   (ii)  control: floor 1024 - 2^-13 (even), same everything: capped 0,
//         fallback 0, raise == mask * q exactly although it crosses 1024.
//   (iii) POSITIVE cap: walls at 1024 + 73 q, min_slope 1e-4 (u = 1.41e-4 m,
//         u_q = 2q). The highest raised mask next to a wall is 48, so the cap
//         is (wall - z_f) / 49 = 73.5 q / 49 = 1.5 q: capped, u_eff = q > 0,
//         and the ramp is the same as (i), so (a) fails again. Counters:
//         capped 1, fallback 1 -- the SAME counters as a cap that quantises
//         to 0 (F7b); the two are told apart only by the cap computed by hand.
//   (iv)  control for (iii): floor 1024 - 2^-13 (cap 74 q / 49, u_eff = q):
//         capped 1, fallback 0.
//
// Why only (a) can fail on a capped region. For a raised cell c and an
// originally higher neighbour h, mask(c) * u_eff <= mask(c) * cap
// <= (z_h - z_f) - cap, so x = z_f + mask(c) u_eff <= z_h - u_eff <= z_h - q.
// q >= the ULP of every float up to float(z_f + M u_q) >= x. If the float
// below z_h is within q of it, it is >= x; otherwise z_h lies in a binade whose
// spacing exceeds q, which starts above x. Either way a float < z_h is >= x,
// so round-to-nearest gives float(x) < z_h <= z'_h: condition (b) cannot fail
// on a capped region even with half-ULP rounding. Condition (a) can, as (iii)
// shows.
// -----------------------------------------------------------------------------

// The valley with every border cell (except the outlet) at `wall`.
grid_f make_valley_walls(float floor, float wall)
{
    grid_f g = make_valley(floor);
    for (int c = 0; c < g.nc; ++c) { g.at(0, c) = wall; g.at(g.nr - 1, c) = wall; }
    for (int r = 0; r < g.nr; ++r) { g.at(r, 0) = wall; g.at(r, g.nc - 1) = wall; }
    g.at(g.nr / 2, 0) = floor - 1.0f;
    return g;
}

// The ramp the gradient option builds before verification, by hand: every
// raised cell (labelled, mask > 0, not on the border) at
// float(double(z_f) + mask * unit), everything else unchanged.
lsdtt::lsdtt_raster_cpu hand_ramp(const lsdtt::lsdtt_raster_cpu& dem, double unit)
{
    const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(dem);
    const int nr = dem.get_meta().n_rows;
    const int nc = dem.get_meta().n_cols;
    lsdtt::lsdtt_raster_cpu out = dem;
    std::vector<float>& Z = out.get_data();
    for (int r = 1; r < nr - 1; ++r)
        for (int c = 1; c < nc - 1; ++c)
        {
            const std::size_t k = static_cast<std::size_t>(r) * nc + c;
            if (m.flat_region_label[k] > 0 && m.mask[k] > 0)
                Z[k] = static_cast<float>(static_cast<double>(Z[k]) + m.mask[k] * unit);
        }
    return out;
}

// Input NO_FLOW cells that have no strictly lower neighbour on `after`
// (verification condition (a), measured independently).
std::int64_t n_no_flow_without_descent(const lsdtt::lsdtt_raster_cpu& before,
                                       const lsdtt::lsdtt_raster_cpu& after)
{
    const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(before);
    const towards_reference ref = compute_towards_reference(before, m.flat_region_label);
    std::int64_t n = 0;
    for (std::size_t k = 0; k < ref.no_flow.size(); ++k)
        if (ref.no_flow[k] && steepest_d8_slope(after, static_cast<std::int64_t>(k)) == 0.0) ++n;
    return n;
}

// Largest mask among raised cells next to the border walls (rows 1 and nr-2,
// cols 1 and nc-2): the denominator of the rim cap is this + 1.
std::int32_t max_mask_next_to_walls(const lsdtt::lsdtt_raster_cpu& dem)
{
    const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(dem);
    const int nr = dem.get_meta().n_rows;
    const int nc = dem.get_meta().n_cols;
    std::int32_t out = 0;
    for (int r = 1; r < nr - 1; ++r)
        for (int c = 1; c < nc - 1; ++c)
        {
            if (r != 1 && r != nr - 2 && c != 1 && c != nc - 2) continue;
            const std::size_t k = static_cast<std::size_t>(r) * nc + c;
            if (m.flat_region_label[k] > 0) out = std::max(out, m.mask[k]);
        }
    return out;
}

void run_f20_checks()
{
    const double q        = std::ldexp(1.0, -13);                  // ULP in [1024, 2048)
    const float  z_odd    = std::nextafter(1024.0f, 0.0f);         // 1024 - 2^-14 = 1024 - q/2
    const float  z_even   = static_cast<float>(1024.0 - q);        // 1024 - 2^-13 = 1024 - 2 (q/2)
    const float  slope_lo = 5.0e-5f;
    const double u_lo     = hand_u(slope_lo, 1.0);

    std::cout << "\n=== F20(i): uncapped ramp across 1024 from an odd half-q floor: fails"
                 " verification, float-step fallback ===\n";
    {
        const lsdtt::lsdtt_raster_cpu dem = make_valley(z_odd).raster(1.0);
        const lsdtt::flat_resolution_result g = resolve_gradient(dem, 0, slope_lo);
        const lsdtt::flat_resolution_result f = resolve(dem);
        const lsdtt::lsdtt_raster_cpu ramp = hand_ramp(dem, q);
        const std::int64_t n_flat_ramp = n_no_flow_without_descent(dem, ramp);
        float ramp_top = -std::numeric_limits<float>::infinity();
        for (int r = 1; r <= 9; ++r)
            for (int c = 1; c <= 22; ++c)
                ramp_top = std::max(ramp_top, ramp.get_data()[static_cast<std::size_t>(r) * 24 + c]);
        std::cout << "      gradient:   " << gradient_string(g) << "\n";
        std::cout << "      float step: " << result_string(f) << "\n";
        std::cout << "      u = " << std::setprecision(12) << u_lo << " m, q = " << q
                  << " m; hand ramp z_f + mask q: top " << std::setprecision(9) << ramp_top
                  << ", NO_FLOW cells without descent " << n_flat_ramp << "\n";

        check("F20(i) fixture: u < q, u_q == q, extra-q rule silent (q / (sqrt2 L) >= min_slope)",
              u_lo < q && hand_u_q(u_lo, q) == q &&
                  !(q / lsdtt::grid::k_sqrt2_d < static_cast<double>(slope_lo)));
        check("F20(i) fixture: one region, max_mask 48, the hand ramp crosses 1024",
              g.mask_diagnostics.n_flat_regions == 1 && g.mask_diagnostics.max_mask == 48 &&
                  ramp_top > 1024.0f && z_odd < 1024.0f);
        check("F20(i) fixture: the hand ramp leaves NO_FLOW cells without a strictly lower"
              " neighbour (verification (a) must fail)",
              n_flat_ramp > 0, std::to_string(n_flat_ramp));
        check("F20(i) uncapped and fallen back: capped 0, fallback 1, quantised up 1,"
              " max_unit_inflation 1, min_effective_gradient +inf",
              g.n_flats_gradient_capped == 0 && g.n_flats_float_fallback == 1 &&
                  g.n_flats_unit_quantised_up == 1 && g.max_unit_inflation == 1.0 &&
                  std::isinf(g.min_effective_gradient),
              gradient_string(g));
        check("F20(i) output bitwise equal to the float-step option",
              same_raster_bits(g.resolved, f.resolved));
        check("F20(i) same pair / cell / rim diagnostics as float step, all 0",
              g.n_pairs_raised_above_surroundings == f.n_pairs_raised_above_surroundings &&
                  g.n_cells_raised_above_surroundings == f.n_cells_raised_above_surroundings &&
                  g.n_rim_cells_without_descent == f.n_rim_cells_without_descent &&
                  g.n_pairs_raised_above_surroundings == 0 && g.n_rim_cells_without_descent == 0,
              gradient_string(g));
        check("F20(i) every input NO_FLOW cell has a strictly lower final neighbour",
              n_no_flow_without_descent(dem, g.resolved) == 0);
        check_routable("F20(i) uncapped fallback", g.resolved);

        const lsdtt::flat_resolution_result r1 = resolve_gradient(dem, 1, slope_lo);
        const lsdtt::flat_resolution_result r4 = resolve_gradient(dem, 4, slope_lo);
        check("F20(i) n_threads 1 vs 4 bitwise-identical raster and diagnostics",
              same_raster_bits(r1.resolved, r4.resolved) && same_diagnostics(r1, r4) &&
                  same_raster_bits(r1.resolved, g.resolved));
    }

    std::cout << "\n=== F20(ii): control, even half-q floor: the same ramp verifies ===\n";
    {
        const lsdtt::lsdtt_raster_cpu dem = make_valley(z_even).raster(1.0);
        const lsdtt::flat_resolution_result g = resolve_gradient(dem, 0, slope_lo);
        std::cout << "      gradient:   " << gradient_string(g) << "\n";
        check("F20(ii) the hand ramp has no NO_FLOW cell without descent",
              n_no_flow_without_descent(dem, hand_ramp(dem, q)) == 0);
        check("F20(ii) capped 0, fallback 0, quantised up 1, max_unit_inflation == q / u",
              g.n_flats_gradient_capped == 0 && g.n_flats_float_fallback == 0 &&
                  g.n_flats_unit_quantised_up == 1 && g.max_unit_inflation == q / u_lo,
              gradient_string(g));
        check("F20(ii) the raise crosses 1024 (max_raise 48 q from 1024 - q)",
              g.max_raise_m == 48.0 * q && z_even + 48.0 * q > 1024.0, gradient_string(g));
        check_exact_gradient("F20(ii) valley across 1024, even floor", dem, g, z_even, q, slope_lo);
        check("F20(ii) min_effective_gradient == the measured minimum",
              g.min_effective_gradient == measured_min_gradient(dem, g.resolved),
              gradient_string(g));
        check_routable("F20(ii) control", g.resolved);
    }

    const float wall = static_cast<float>(1024.0 + 73.0 * q);

    std::cout << "\n=== F20(iii): POSITIVE cap (u_eff = q) on the same ramp: fails (a),"
                 " fallback ===\n";
    {
        const lsdtt::lsdtt_raster_cpu dem = make_valley_walls(z_odd, wall).raster(1.0);
        const lsdtt::flat_resolution_result g = resolve_gradient(dem);
        const lsdtt::flat_resolution_result f = resolve(dem);
        const double u     = hand_u(1.0e-4f, 1.0);
        const double u_q   = hand_u_q(u, q);
        const std::int32_t m_wall = max_mask_next_to_walls(dem);
        const double cap   = (static_cast<double>(wall) - static_cast<double>(z_odd)) / (m_wall + 1.0);
        const double u_eff = std::floor(cap / q) * q;
        std::cout << "      gradient:   " << gradient_string(g) << "\n";
        std::cout << "      u_q = " << u_q / q << " q, mask next to walls " << m_wall << ", cap = "
                  << std::setprecision(9) << cap / q << " q, u_eff = " << u_eff / q << " q\n";
        check("F20(iii) fixture: u_q == 2q > cap, quantised cap u_eff == q > 0 (mask next to"
              " walls 48)",
              u_q == 2.0 * q && m_wall == 48 && cap < u_q && u_eff == q);
        check("F20(iii) fixture: the capped hand ramp leaves NO_FLOW cells without descent",
              n_no_flow_without_descent(dem, hand_ramp(dem, u_eff)) > 0);
        check("F20(iii) capped 1, fallback 1 (same counters as a zero cap), min_effective_gradient"
              " +inf",
              g.n_flats_gradient_capped == 1 && g.n_flats_float_fallback == 1 &&
                  std::isinf(g.min_effective_gradient),
              gradient_string(g));
        check("F20(iii) output bitwise equal to the float-step option",
              same_raster_bits(g.resolved, f.resolved));
        check("F20(iii) no pair above surroundings, no rim cell without descent",
              g.n_pairs_raised_above_surroundings == 0 && g.n_rim_cells_without_descent == 0,
              gradient_string(g));
        check("F20(iii) every input NO_FLOW cell has a strictly lower final neighbour",
              n_no_flow_without_descent(dem, g.resolved) == 0);
        check_routable("F20(iii) positive-cap fallback", g.resolved);
    }

    std::cout << "\n=== F20(iv): control for (iii), even half-q floor: capped ramp verifies ===\n";
    {
        const lsdtt::lsdtt_raster_cpu dem = make_valley_walls(z_even, wall).raster(1.0);
        const lsdtt::flat_resolution_result g = resolve_gradient(dem);
        std::cout << "      gradient:   " << gradient_string(g) << "\n";
        check("F20(iv) capped 1, fallback 0", g.n_flats_gradient_capped == 1 &&
                                                  g.n_flats_float_fallback == 0,
              gradient_string(g));
        check("F20(iv) output equals the hand ramp at u_eff = q bitwise",
              same_raster_bits(g.resolved, hand_ramp(dem, q)));
        check("F20(iv) min_effective_gradient == the measured minimum, > 0",
              g.min_effective_gradient > 0.0 &&
                  g.min_effective_gradient == measured_min_gradient(dem, g.resolved),
              gradient_string(g));
        check("F20(iv) no pair above surroundings, no rim cell without descent",
              g.n_pairs_raised_above_surroundings == 0 && g.n_rim_cells_without_descent == 0,
              gradient_string(g));
        check_routable("F20(iv) control", g.resolved);
    }
}


// -----------------------------------------------------------------------------
// The Step 3 checks re-run for the gradient option: F4, F5, F10, F12, F16, F17,
// the min_slope error; the fractal stats; and the float-step pair-rule pin.
// -----------------------------------------------------------------------------
void run_gradient_rerun_checks()
{
    std::cout << "\n=== Gradient option: F4 / F16 on the Step 0 fixtures ===\n";
    {
        struct fixture { std::string name; grid_f g; bool border_low_edges; };
        const std::vector<fixture> fixtures = {
            {"fixture 1 valley",            make_valley(),           false},
            {"fixture 2 open flat edge",    make_open_flat_edge(),   true},
            {"fixture 3 interior nodata",   make_valley_with_hole(), false},
            {"fixture 4 two terraces",      make_two_terraces(),     false},
            {"fixture 5 mesa",              make_mesa(),             true},
            {"fixture 6 rim 1 ULP",         make_rim_1ulp(),         false},
            {"fixture 7 valley floor -50",  make_valley(-50.0f),     false},
            {"fixture 7 valley floor 0",    make_valley(0.0f),       false},
            {"fixture 7 valley floor 4000", make_valley(4000.0f),    false},
        };
        for (const fixture& fx : fixtures)
        {
            const lsdtt::lsdtt_raster_cpu dem = fx.g.raster();
            const lsdtt::flat_resolution_result res = resolve_gradient(dem);
            const lsdtt::flat_resolution_result fs  = resolve(dem);
            std::cout << "      " << fx.name << ": " << gradient_string(res) << "\n";
            check("gradient " + fx.name + ": same raised cells as float step, raise strictly"
                      " increasing with mask, border unchanged",
                  same_raised_cells(dem, res.resolved, fs.resolved) &&
                      raise_strictly_increasing_with_mask(dem, res.resolved) &&
                      border_unchanged(dem, res.resolved));
            if (fx.border_low_edges)
            {
                check("F16 gradient " + fx.name + ": border cells with mask > 0 bitwise unchanged",
                      border_unchanged(dem, res.resolved));
            }
            check_routable("gradient " + fx.name, res.resolved);
        }
    }

    std::cout << "\n=== Gradient option: F5 convergence on the valley ===\n";
    {
        const lsdtt::lsdtt_raster_cpu valley = make_valley().raster();
        const std::vector<double> acc = d8_accumulation_cells(resolve_gradient(valley).resolved);
        std::vector<double> profile;
        for (int r = 1; r <= 9; ++r) profile.push_back(acc[static_cast<std::size_t>(r) * 24 + 12]);
        std::cout << "      gradient D8 accumulation (cells) at col 12, rows 1-9: "
                  << vector_string(profile) << "\n";
        const auto argmax = std::max_element(profile.begin(), profile.end()) - profile.begin();
        check("F5 gradient: argmax at row 5 and acc(5,12) >= 89",
              argmax == 4 && profile[4] >= 89.0, vector_string(profile));
        const std::vector<double> pinned = {2, 3, 4, 5, 104, 5, 4, 3, 2};
        check("F5 gradient: profile == pinned {" + vector_string(pinned) + "}",
              profile == pinned, vector_string(profile));
    }

    std::cout << "\n=== Gradient option: fractal, F10, F12, F17 ===\n";
    {
        const lsdtt::lsdtt_raster_cpu fractal = make_quantised_fractal(/*filled=*/true);
        const lsdtt::flat_resolution_result r1 = resolve_gradient(fractal, 1);
        const lsdtt::flat_resolution_result r4 = resolve_gradient(fractal, 4);
        std::cout << "      filled fractal: " << gradient_string(r1) << "\n";
        check_routable("gradient filled fractal", r1.resolved);
        check("F12 gradient filled fractal: n_threads 1 vs 4 bitwise-identical raster and"
              " diagnostics",
              same_raster_bits(r1.resolved, r4.resolved) && same_diagnostics(r1, r4));
        const double measured = measured_min_gradient(fractal, r1.resolved);
        check("gradient filled fractal: no rim violations; min_effective_gradient == measured",
              r1.n_pairs_raised_above_surroundings == 0 && r1.n_rim_cells_without_descent == 0 &&
                  (r1.n_flats_float_fallback > 0 || r1.min_effective_gradient == measured),
              gradient_string(r1) + "; measured " + std::to_string(measured));
        if (r1.n_flats_gradient_capped == 0 && r1.n_flats_float_fallback == 0)
        {
            check("gradient filled fractal (nothing capped): min_effective_gradient >= min_slope",
                  r1.min_effective_gradient >= static_cast<double>(1.0e-4f), gradient_string(r1));
        }

        for (const auto& [name, once] : std::vector<std::pair<std::string, lsdtt::lsdtt_raster_cpu>>{
                 {"valley", resolve_gradient(make_valley().raster()).resolved},
                 {"filled fractal", r1.resolved}})
        {
            const lsdtt::flat_resolution_result twice = resolve_gradient(once);
            check("F10 gradient " + name + ": resolving again is bitwise unchanged with no"
                  " NO_FLOW cells",
                  same_raster_bits(once, twice.resolved) && twice.mask_diagnostics.n_no_flow == 0 &&
                      twice.max_raise_m == 0.0 && twice.n_flats_float_fallback == 0,
                  counts_string(twice.mask_diagnostics));
        }
    }
    {
        auto no_throw = [](const lsdtt::lsdtt_raster_cpu& dem, lsdtt::flat_resolution_result& out)
        {
            try { out = resolve_gradient(dem); }
            catch (const std::exception& e) { return std::string(e.what()); }
            return std::string();
        };
        grid_f all_nd(5, 6, 0.0f);
        for (int r = 0; r < 5; ++r)
            for (int c = 0; c < 6; ++c) all_nd.set_nodata(r, c, static_cast<float>(k_nodata));
        for (const auto& [name, g] : std::vector<std::pair<std::string, grid_f>>{
                 {"1x1", grid_f(1, 1, 50.0f)}, {"2x2", grid_f(2, 2, 50.0f)}, {"all nodata", all_nd}})
        {
            const lsdtt::lsdtt_raster_cpu dem = g.raster();
            lsdtt::flat_resolution_result res;
            const std::string err = no_throw(dem, res);
            check("F17 gradient " + name + ": no throw, output bitwise unchanged",
                  err.empty() && same_raster_bits(dem, res.resolved), err);
        }

        grid_f two_flats(9, 15, 110.0f);
        two_flats.fill_box(1, 7, 1, 3, 100.0f);  two_flats.at(4, 0)  = 99.0f;
        two_flats.fill_box(1, 7, 5, 13, 100.0f); two_flats.at(4, 14) = 99.0f;
        grid_f diagonal(9, 12, 0.0f);
        for (int r = 0; r < 9; ++r)
            for (int c = 0; c < 12; ++c) diagonal.at(r, c) = 200.0f + r + c;
        diagonal.fill_box(1, 3, 1, 4, 100.0f);
        diagonal.fill_box(4, 7, 5, 10, 100.0f);
        diagonal.at(2, 0) = 99.0f;
        grid_f two_outlets = make_valley();
        two_outlets.at(5, 23) = 99.0f;
        const float nan = std::numeric_limits<float>::quiet_NaN();
        const std::vector<std::pair<std::string, lsdtt::lsdtt_raster_cpu>> cases = {
            {"3x3 all equal",            grid_f(3, 3, 50.0f).raster()},
            {"one elevation everywhere", grid_f(6, 7, 7.0f).raster()},
            {"two same-elevation flats", two_flats.raster()},
            {"diagonal-only join",       diagonal.raster()},
            {"two outlets",              two_outlets.raster()},
            {"NaN nodata hole",
             make_valley_with_hole(nan).raster(10.0, std::numeric_limits<double>::quiet_NaN())},
        };
        for (const auto& [name, dem] : cases)
        {
            lsdtt::flat_resolution_result res;
            const std::string err = no_throw(dem, res);
            check("F17 gradient " + name + ": no throw, no rim cell without descent, no fallback",
                  err.empty() && res.n_rim_cells_without_descent == 0 &&
                      res.n_flats_float_fallback == 0,
                  err + " " + gradient_string(res));
            if (err.empty()) check_routable("gradient " + name, res.resolved);
        }
    }

    std::cout << "\n=== Gradient option: min_slope must be finite and > 0 ===\n";
    {
        const lsdtt::lsdtt_raster_cpu valley = make_valley().raster();
        for (const auto& [value, shown] : std::vector<std::pair<float, std::string>>{
                 {0.0f, "0"}, {-1.0e-4f, "-0.0001"},
                 {std::numeric_limits<float>::quiet_NaN(), "nan"},
                 {std::numeric_limits<float>::infinity(), "inf"}})
        {
            std::string err;
            try { (void)resolve_gradient(valley, 0, value); }
            catch (const std::invalid_argument& e) { err = e.what(); }
            catch (...) { err = "<other>"; }
            const std::string want =
                "lsdtt::resolve_flats_barnes2014b: barnes2014b_gradient needs min_slope > 0 (it"
                " sets the gradient imposed across flats); got " + shown;
            check("API gradient min_slope " + shown + " throws std::invalid_argument, exact message",
                  err == want, err);
        }
    }

    std::cout << "\n=== Pair-rule pin (float step, Appendix A): >= counts a level pair ===\n";
    {
        // Valley fixture 1 with (3,2) two float steps above the floor. Its
        // mask is 7, so it ends level with one neighbour: RichDEM prints 8
        // (count with >=), not 7 (count with >).
        grid_f g = make_valley();
        g.at(3, 2) = lsdtt::step_up_float32(100.0f, 2);
        // Step 11b: the bump is left without descent by round 1 and changed
        // by round 2, so RichDEM's count is the single pass's (and the
        // defaults' round-1 field); the final count is 7. Pinned 2026-10-09.
        const lsdtt::flat_resolution_result res = single_pass(g.raster());
        const lsdtt::flat_resolution_result def = resolve(g.raster());
        std::cout << "      single pass: " << result_string(res) << "\n";
        check("pair rule: (3,2) two float steps up gives n_pairs_raised_above_surroundings == 8"
              " (RichDEM) in the single pass and in the defaults' round-1 field; final 7",
              res.n_pairs_raised_above_surroundings == 8 &&
                  def.round1_n_pairs_raised_above_surroundings == 8 &&
                  def.n_pairs_raised_above_surroundings == 7,
              result_string(res) + " | " + result_string(def));
    }
}


// =============================================================================
// Dispatch (Step 5): fill_pits(..., flat_resolution_choice), the
// diagnostics-returning variant, the periodic refusal, parse/name, and the
// shared parameter declaration
// =============================================================================

// The unfilled fractal with a 6 x 6 nodata hole and a nodata cell on the
// border: interior nodata seeds the fill and the flat mask alike.
lsdtt::lsdtt_raster_cpu make_fractal_with_holes()
{
    const lsdtt::lsdtt_raster_cpu base = make_quantised_fractal(false);
    std::vector<float>        z = base.get_data();
    std::vector<std::uint8_t> v = base.get_mask();
    const int nc = base.get_meta().n_cols;
    for (int r = 100; r < 106; ++r)
        for (int c = 140; c < 146; ++c)
        {
            z[static_cast<std::size_t>(r) * nc + c] = static_cast<float>(k_nodata);
            v[static_cast<std::size_t>(r) * nc + c] = 0;
        }
    z[static_cast<std::size_t>(0) * nc + 77] = static_cast<float>(k_nodata);
    v[static_cast<std::size_t>(0) * nc + 77] = 0;
    lsdtt::lsdtt_raster_cpu out;
    out.set_from_vectors(std::move(z), std::move(v), base.get_meta());
    return out;
}

// Runs f and returns "<type>: <what()>", or "" if nothing was thrown.
template <typename F>
std::string thrown_by(F&& f)
{
    try { f(); }
    catch (const std::invalid_argument& e) { return std::string("invalid_argument: ") + e.what(); }
    catch (const std::runtime_error& e)    { return std::string("runtime_error: ") + e.what(); }
    catch (const std::exception& e)        { return std::string("exception: ") + e.what(); }
    return std::string();
}

void run_f14_checks()
{
    std::cout << "\n=== F14: fill_pits(..., inline_gradient) is the existing fill, bitwise ===\n";

    using lsdtt::flat_resolution_choice;
    const flat_resolution_choice inl = flat_resolution_choice::inline_gradient;
    const auto radix = lsdtt::priority_flood_queue_backend::radix_hybrid;

    const std::vector<std::pair<std::string, lsdtt::lsdtt_raster_cpu>> fixtures = {
        {"valley", make_valley().raster()},
        {"unfilled fractal", make_quantised_fractal(false)},
        {"valley with interior nodata hole", make_valley_with_hole().raster()},
        {"unfilled fractal with nodata holes", make_fractal_with_holes()}};

    for (const auto& [name, r] : fixtures)
    {
        for (const float s : {1.0e-4f, 0.0f})
        {
            const std::string tag = name + ", min_slope " + (s > 0.0f ? "1e-4" : "0");
            check("F14 " + tag + ": plain overload",
                  same_raster_bits(lsdtt::fill_pits(r, s, inl), lsdtt::fill_pits(r, s)));
            check("F14 " + tag + ": n_threads 2",
                  same_raster_bits(lsdtt::fill_pits(r, s, inl, 2), lsdtt::fill_pits(r, s, 2)));
            check("F14 " + tag + ": radix_hybrid queue",
                  same_raster_bits(lsdtt::fill_pits(r, s, inl, 0, radix),
                                   lsdtt::fill_pits(r, s, 0, radix)));
            for (const std::string bc : {"oooo", "nnon", "onon"})
                check("F14 " + tag + ": boundary_conditions '" + bc + "'",
                      same_raster_bits(lsdtt::fill_pits(r, s, bc, inl),
                                       lsdtt::fill_pits(r, s, bc)));
            check("F14 " + tag + ": boundary_conditions 'nnon', radix_hybrid",
                  same_raster_bits(lsdtt::fill_pits(r, s, std::string("nnon"), inl, 0, radix),
                                   lsdtt::fill_pits(r, s, std::string("nnon"), 0, radix)));

            const lsdtt::flat_resolution_result d =
                lsdtt::fill_pits_with_flat_resolution(r, s, inl);
            const lsdtt::flat_resolution_result defaults{};
            check("F14 " + tag + ": fill_pits_with_flat_resolution(inline_gradient) is the "
                  "fill, diagnostics at their defaults",
                  same_raster_bits(d.resolved, lsdtt::fill_pits(r, s)) &&
                      same_diagnostics(d, defaults),
                  result_string(d));
        }
    }

    // Periodic + inline_gradient: still the periodic fill (it differs from the
    // open-edge fill on the fractal, so this is not trivially equal).
    const lsdtt::lsdtt_raster_cpu fr = make_quantised_fractal(false);
    const lsdtt::lsdtt_raster_cpu periodic = lsdtt::fill_pits(fr, 1.0e-4f, std::string("popo"));
    check("F14 periodic 'popo' + inline_gradient equals the periodic fill",
          same_raster_bits(lsdtt::fill_pits(fr, 1.0e-4f, std::string("popo"), inl), periodic) &&
              same_raster_bits(
                  lsdtt::fill_pits_with_flat_resolution(fr, 1.0e-4f, std::string("popo"), inl)
                      .resolved,
                  periodic));
    check("F14 (control) the periodic fill differs from the open-edge fill on the fractal",
          !same_raster_bits(periodic, lsdtt::fill_pits(fr, 1.0e-4f)));
    const std::string both = thrown_by(
        [&] { (void)lsdtt::fill_pits(fr, 1.0e-4f, std::string("pppp"), inl); });
    check("F14 'pppp' + inline_gradient keeps the existing periodic error",
          both.rfind("runtime_error: lsdtt::fill_pits: boundary_conditions 'pppp' is periodic "
                     "in BOTH directions", 0) == 0,
          both);
}

void run_barnes_dispatch_checks()
{
    std::cout << "\n=== Dispatch: fill_pits(..., barnes2014b_*) ===\n";

    using lsdtt::flat_resolution_choice;
    const std::vector<std::pair<std::string, lsdtt::lsdtt_raster_cpu>> fixtures = {
        {"valley", make_valley().raster()},
        {"unfilled fractal", make_quantised_fractal(false)},
        {"unfilled fractal with nodata holes", make_fractal_with_holes()}};

    for (const flat_resolution_choice method : {flat_resolution_choice::barnes2014b_gradient,
                                                flat_resolution_choice::barnes2014b_float_step})
    {
        const std::string mname = lsdtt::flat_resolution_choice_name(method);
        for (const auto& [name, r] : fixtures)
        {
            const std::string tag = mname + ", " + name;
            lsdtt::flat_resolution_options opt;
            opt.method    = method;
            opt.min_slope = 1.0e-4f;
            const lsdtt::flat_resolution_result ref =
                lsdtt::resolve_flats_barnes2014b(lsdtt::fill_pits_reconstruction(r), opt);

            const lsdtt::lsdtt_raster_cpu got = lsdtt::fill_pits(r, 1.0e-4f, method);
            check("dispatch " + tag + ": fill_pits == resolve(fill_pits_reconstruction)",
                  same_raster_bits(got, ref.resolved));
            check("dispatch " + tag + ": the result differs from the default fill",
                  !same_raster_bits(got, lsdtt::fill_pits(r, 1.0e-4f)));

            const lsdtt::flat_resolution_result d =
                lsdtt::fill_pits_with_flat_resolution(r, 1.0e-4f, method);
            check("dispatch " + tag + ": fill_pits_with_flat_resolution raster and diagnostics "
                  "== the resolver's",
                  same_raster_bits(d.resolved, ref.resolved) && same_diagnostics(d, ref),
                  gradient_string(d) + " vs " + gradient_string(ref));

            // A boundary-conditions string of exit edges only ('o', 'b') is the
            // same path; the queue backend and n_threads do not change the
            // result. A no-flux edge is refused (the resolver treats the whole
            // border as an exit); see unit_fill_closed_edges for the fill.
            check("dispatch " + tag + ": 'nnnn' / 'onon' throw (no-flux edge)",
                  expect_invalid_argument_containing(
                      [&] { (void)lsdtt::fill_pits(r, 1.0e-4f, std::string("nnnn"), method); },
                      "does not support no-flux boundary_conditions") &&
                      expect_invalid_argument_containing(
                          [&] { (void)lsdtt::fill_pits_with_flat_resolution(
                                    r, 1.0e-4f, std::string("onon"), method); },
                          "does not support no-flux boundary_conditions"));
            check("dispatch " + tag + ": 'bbbb' / 'oooo' overloads, radix queue, n_threads 3",
                  same_raster_bits(lsdtt::fill_pits(r, 1.0e-4f, std::string("bbbb"), method),
                                   ref.resolved) &&
                      same_raster_bits(
                          lsdtt::fill_pits(r, 1.0e-4f, std::string("oooo"), method, 3,
                                           lsdtt::priority_flood_queue_backend::radix_hybrid),
                          ref.resolved) &&
                      same_diagnostics(lsdtt::fill_pits_with_flat_resolution(
                                           r, 1.0e-4f, std::string("obob"), method), ref));
            check_routable("dispatch " + tag, got);
        }
    }

    // min_slope: ignored by the float step, required > 0 by the gradient.
    const lsdtt::lsdtt_raster_cpu fr = make_quantised_fractal(false);
    check("dispatch barnes2014b_float_step ignores min_slope (0 and 1e-2 give the 1e-4 result)",
          same_raster_bits(lsdtt::fill_pits(fr, 0.0f, flat_resolution_choice::barnes2014b_float_step),
                           lsdtt::fill_pits(fr, 1.0e-4f, flat_resolution_choice::barnes2014b_float_step)) &&
              same_raster_bits(
                  lsdtt::fill_pits(fr, 1.0e-2f, flat_resolution_choice::barnes2014b_float_step),
                  lsdtt::fill_pits(fr, 1.0e-4f, flat_resolution_choice::barnes2014b_float_step)));
    const std::string zero = thrown_by(
        [&] { (void)lsdtt::fill_pits(fr, 0.0f, flat_resolution_choice::barnes2014b_gradient); });
    check("dispatch barnes2014b_gradient with min_slope 0: the resolver's message propagates",
          zero == "invalid_argument: lsdtt::resolve_flats_barnes2014b: barnes2014b_gradient needs "
                  "min_slope > 0 (it sets the gradient imposed across flats); got 0",
          zero);
}

void run_f11b_checks()
{
    std::cout << "\n=== F11b: periodic boundary_conditions with a barnes2014b option ===\n";

    using lsdtt::flat_resolution_choice;
    const lsdtt::lsdtt_raster_cpu r = make_valley().raster();
    for (const flat_resolution_choice method : {flat_resolution_choice::barnes2014b_gradient,
                                                flat_resolution_choice::barnes2014b_float_step})
    {
        const std::string mname = lsdtt::flat_resolution_choice_name(method);
        // 'pPpP' (mixed case, the fill folds case) and 'popo' are accepted by
        // the periodic fill; 'pooo' (mismatched) and 'pppp' it would reject
        // with its own message. All are refused here before any fill.
        for (const std::string bc : {"popo", "opop", "pPpP", "pooo", "pppp"})
        {
            const std::string want =
                "invalid_argument: lsdtt::fill_pits: fill_flat_resolution_choice '" + mname +
                "' does not support periodic boundary_conditions ('" + bc +
                "'); use inline_gradient";
            const std::string got1 = thrown_by([&] { (void)lsdtt::fill_pits(r, 1.0e-4f, bc, method); });
            const std::string got2 = thrown_by(
                [&] { (void)lsdtt::fill_pits_with_flat_resolution(r, 1.0e-4f, bc, method); });
            check("F11b " + mname + " with '" + bc + "' throws the exact message (both entry points)",
                  got1 == want && got2 == want, got1 + " | " + got2);
        }
    }
}

void run_parse_and_parameter_checks()
{
    std::cout << "\n=== parse_flat_resolution_choice / declare_fill_flat_resolution_parameter ===\n";

    using lsdtt::flat_resolution_choice;
    for (const flat_resolution_choice c : {flat_resolution_choice::inline_gradient,
                                           flat_resolution_choice::barnes2014b_gradient,
                                           flat_resolution_choice::barnes2014b_float_step})
    {
        const std::string name = lsdtt::flat_resolution_choice_name(c);
        check("parse round trip: " + name, lsdtt::parse_flat_resolution_choice(name) == c);
    }
    for (const std::string bad : {"barnes2014b", "Inline_gradient", "", "barnes2014b_float_step "})
    {
        const std::string got =
            thrown_by([&] { (void)lsdtt::parse_flat_resolution_choice(bad); });
        check("parse rejects '" + bad + "' with the exact message",
              got == "invalid_argument: fill_flat_resolution_choice must be one of "
                     "inline_gradient, barnes2014b_gradient, barnes2014b_float_step; got '" +
                         bad + "'",
              got);
    }

    std::map<std::string, std::string> strings;
    lsdtt::lsdtt_help_registry          help;
    lsdtt::declare_fill_flat_resolution_parameter(strings, help);
    const auto& entries = help.entries();
    check("declare_fill_flat_resolution_parameter registers fill_flat_resolution_choice = "
          "inline_gradient (default map and help)",
          strings.size() == 1 && strings.count("fill_flat_resolution_choice") == 1 &&
              strings.at("fill_flat_resolution_choice") == "inline_gradient" &&
              entries.size() == 1 && entries.count("fill_flat_resolution_choice") == 1 &&
              lsdtt::lsdtt_help_registry::field(entries.at("fill_flat_resolution_choice"), 0) ==
                  "string" &&
              lsdtt::lsdtt_help_registry::field(entries.at("fill_flat_resolution_choice"), 1) ==
                  "inline_gradient");
    check("the declared default parses",
          lsdtt::parse_flat_resolution_choice(strings.at("fill_flat_resolution_choice")) ==
              flat_resolution_choice::inline_gradient);

    std::map<std::string, std::string> pstrings;
    lsdtt::lsdtt_help_registry          phelp;
    lsdtt::declare_fill_flat_resolution_parameter(pstrings, phelp, "coarse_");
    check("prefix 'coarse_' gives coarse_fill_flat_resolution_choice",
          pstrings.count("coarse_fill_flat_resolution_choice") == 1 &&
              phelp.entries().count("coarse_fill_flat_resolution_choice") == 1);
}

// =============================================================================
// F15 (Step 9): MFD weights with a large exponent on float-step slopes
// =============================================================================

// The MFD routing on a raster: oooo edges, interior nodata as outlets (the
// flowgraph defaults the CLIs use).
lsdtt::lsdtt_flowgraph_cpu build_mfd(const lsdtt::lsdtt_raster_cpu& dem, float exponent)
{
    lsdtt::lsdtt_flowgraph_options opts;
    opts.boundary_conditions = "oooo";
    opts.method              = lsdtt::lsdtt_flowgraph_method::mfd;
    opts.mfd_exponent        = exponent;
    opts.n_threads           = 1;
    return lsdtt::lsdtt_flowgraph_cpu(dem.get_data_array(), dem.get_mask_array(), dem.meta(),
                                      opts);
}

// The pre-Step-9 weight sum for one cell, in float exactly as build_mfd
// computed it: sum over lower neighbours of pow(S, p), S = dz / L.
float old_mfd_total_w(const lsdtt::lsdtt_raster_cpu& dem, int r, int c, float exponent)
{
    const int nr = dem.get_meta().n_rows;
    const int nc = dem.get_meta().n_cols;
    const float cell = static_cast<float>(dem.get_meta().cell_size);
    const float diag = cell * 1.41421356237309504880f;
    const std::vector<float>&        Z = dem.get_data();
    const std::vector<std::uint8_t>& V = dem.get_mask();
    const float e0 = Z[static_cast<std::size_t>(r) * nc + c];
    // lsdtt_flowgraph's neighbour order (cardinals first), so the float sum
    // is accumulated in the same order.
    float total_w = 0.0f;
    for (int k = 0; k < 8; ++k)
    {
        const int rr = r + lsdtt::grid::d8_cardinal_first_row[k];
        const int cc = c + lsdtt::grid::d8_cardinal_first_col[k];
        if (rr < 0 || rr >= nr || cc < 0 || cc >= nc) continue;
        const std::size_t q = static_cast<std::size_t>(rr) * nc + cc;
        if (!V[q]) continue;
        const float slope = (e0 - Z[q]) / (k < 4 ? cell : diag);
        if (slope > 0.0f) total_w += std::pow(slope, exponent);
    }
    return total_w;
}

// All weights finite and >= 0; each cell's weights sum to 1 within 1e-6; and
// no spurious sinks: every valid non-exit cell (not on the border, no nodata
// neighbour) with a strictly lower neighbour has a receiver of positive weight.
void check_mfd_weights(const std::string& name, const lsdtt::lsdtt_raster_cpu& dem,
                       const lsdtt::lsdtt_flowgraph_cpu& fg)
{
    const int nr = dem.get_meta().n_rows;
    const int nc = dem.get_meta().n_cols;
    const std::vector<float>&        Z = dem.get_data();
    const std::vector<std::uint8_t>& V = dem.get_mask();

    std::int64_t n_bad_w = 0, n_bad_sum = 0, n_sinks = 0, n_checked = 0;
    double worst_sum_err = 0.0;
    std::string first_sink;
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
        {
            const std::int64_t flat = static_cast<std::int64_t>(r) * nc + c;
            if (!V[static_cast<std::size_t>(flat)]) continue;
            const std::int64_t n = fg.n_receivers(flat);
            const float* w = fg.receiver_weight_begin(flat);
            double sum = 0.0;
            bool positive = false;
            for (std::int64_t k = 0; k < n; ++k)
            {
                if (!std::isfinite(w[k]) || w[k] < 0.0f) ++n_bad_w;
                sum += w[k];
                if (w[k] > 0.0f) positive = true;
            }
            if (n > 0)
            {
                worst_sum_err = std::max(worst_sum_err, std::abs(sum - 1.0));
                if (!(std::abs(sum - 1.0) <= 1.0e-6)) ++n_bad_sum;
            }

            if (r == 0 || r == nr - 1 || c == 0 || c == nc - 1) continue;
            bool exit_cell = false, lower = false;
            for (int d = 0; d < 8; ++d)
            {
                const std::size_t q =
                    static_cast<std::size_t>(r + lsdtt::grid::d8_clockwise_row[d]) * nc +
                    (c + lsdtt::grid::d8_clockwise_col[d]);
                if (!V[q]) exit_cell = true;
                else if (Z[q] < Z[static_cast<std::size_t>(flat)]) lower = true;
            }
            if (exit_cell || !lower) continue;
            ++n_checked;
            if (!positive)
            {
                if (n_sinks == 0)
                    first_sink = "(" + std::to_string(r) + "," + std::to_string(c) + ")";
                ++n_sinks;
            }
        }

    check("F15 " + name + ": every weight finite and >= 0", n_bad_w == 0,
          std::to_string(n_bad_w) + " bad");
    std::ostringstream es;
    es << std::setprecision(3) << worst_sum_err;
    check("F15 " + name + ": every cell's weights sum to 1 within 1e-6 (worst " + es.str() + ")",
          n_bad_sum == 0, std::to_string(n_bad_sum) + " cells off");
    check("F15 " + name + ": no spurious sinks (" + std::to_string(n_checked) +
              " non-exit cells with a lower neighbour all have a positive-weight receiver)",
          n_sinks == 0, std::to_string(n_sinks) + " sinks; first " + first_sink);
}

// A 3 x 3 raster: the centre at z0 and the eight neighbours set from dz (drop
// below z0; negative = higher). Neighbour order N, E, S, W, NE, SE, SW, NW.
lsdtt::lsdtt_raster_cpu make_mfd_star(float z0, const std::array<float, 8>& z_nb,
                                      double cell_size)
{
    grid_f g(3, 3, z0);
    const int dr[8] = {-1, 0, 1, 0, -1, 1, 1, -1};
    const int dc[8] = {0, 1, 0, -1, 1, 1, -1, -1};
    for (int k = 0; k < 8; ++k) g.at(1 + dr[k], 1 + dc[k]) = z_nb[static_cast<std::size_t>(k)];
    return g.raster(cell_size);
}

// The centre cell's weights against slope^p normalised in double.
void check_star_weights(const std::string& name, const lsdtt::lsdtt_raster_cpu& dem,
                        float exponent)
{
    std::string err;
    lsdtt::lsdtt_flowgraph_cpu fg;
    try { fg = build_mfd(dem, exponent); }
    catch (const std::exception& e) { err = e.what(); }
    check("F15 " + name + ": the MFD flowgraph builds", err.empty(), err);
    if (!err.empty()) return;

    const int nc = 3;
    const std::int64_t centre = 1 * nc + 1;
    const double cell = dem.get_meta().cell_size;
    const std::vector<float>& Z = dem.get_data();

    std::map<std::int64_t, double> want;
    double total = 0.0, s_max = 0.0;
    for (std::int64_t q = 0; q < 9; ++q)
    {
        if (q == centre) continue;
        const int r = static_cast<int>(q / nc), c = static_cast<int>(q % nc);
        const double L = (r == 1 || c == 1) ? cell : cell * std::sqrt(2.0);
        const double s = (static_cast<double>(Z[centre]) - Z[static_cast<std::size_t>(q)]) / L;
        if (s > 0.0) { want[q] = s; s_max = std::max(s_max, s); }
    }
    for (auto& kv : want) { kv.second = std::pow(kv.second / s_max, exponent); total += kv.second; }
    for (auto& kv : want) kv.second /= total;

    const std::int64_t n = fg.n_receivers(centre);
    double worst = 0.0;
    bool all_present = n == static_cast<std::int64_t>(want.size());
    for (std::int64_t k = 0; k < n; ++k)
    {
        const auto it = want.find(fg.receiver_index_at(centre, k));
        if (it == want.end()) { all_present = false; continue; }
        const float w = fg.receiver_weight_at(centre, k);
        if (!std::isfinite(w)) { worst = std::numeric_limits<double>::infinity(); continue; }
        worst = std::max(worst, std::abs(static_cast<double>(w) - it->second));
    }
    std::ostringstream es;
    es << std::setprecision(3) << worst;
    check("F15 " + name + ": centre has " + std::to_string(want.size()) +
              " receivers, weights == (S_k/S_max)^p normalised (double) within 1e-6 (worst " +
              es.str() + ")",
          all_present && worst <= 1.0e-6,
          "n " + std::to_string(n) + " want " + std::to_string(want.size()));
    check_mfd_weights(name, dem, fg);
}

void run_f15_checks()
{
    std::cout << "\n=== F15: MFD exponent 8 on float-step slopes (Step 9) ===\n";

    // (a) The valley (floor 100 m, 10 m cells) resolved by float steps:
    // S ~ ULP(100)/10 ~ 7.6e-7, and S^8 underflows float32.
    const lsdtt::lsdtt_raster_cpu valley = resolve(make_valley().raster()).resolved;
    {
        // Demonstrate the old formula fails here: on how many interior cells
        // is the float sum of S^8 not a normal float (zero or subnormal)?
        std::int64_t n_underflow = 0;
        for (int r = 1; r < 10; ++r)
            for (int c = 1; c < 23; ++c)
            {
                const float tw = old_mfd_total_w(valley, r, c, 8.0f);
                if (!(tw >= std::numeric_limits<float>::min())) ++n_underflow;
            }
        check("F15 float-step valley: the old float sum of S^8 underflows (zero or "
              "subnormal) on " + std::to_string(n_underflow) + " floor cells",
              n_underflow > 0);
    }
    {
        std::string err;
        lsdtt::lsdtt_flowgraph_cpu fg;
        try { fg = build_mfd(valley, 8.0f); }
        catch (const std::exception& e) { err = e.what(); }
        check("F15 float-step valley, p = 8: the MFD flowgraph builds", err.empty(), err);
        if (err.empty())
        {
            check_mfd_weights("float-step valley, p = 8", valley, fg);

            // Mass: everything reaches an outlet. The weights are float32, so
            // each cell's sum is 1 to ~1e-7 and the total drifts by about that.
            const std::vector<double> acc = fg.accumulate();
            double at_outlets = 0.0;
            for (std::int64_t f = 0; f < 11 * 24; ++f)
                if (fg.is_outlet_flat(f)) at_outlets += acc[static_cast<std::size_t>(f)];
            const double want = 11.0 * 24.0 * 100.0;
            check("F15 float-step valley, p = 8: area at the outlets == total area (1e-6 relative)",
                  std::abs(at_outlets - want) <= 1.0e-6 * want,
                  std::to_string(at_outlets) + " vs " + std::to_string(want));
        }
    }

    // (b) Direct cases on one cell. z0 = 100 (ULP 7.63e-6) and 50 m cells:
    // one-ULP drops give S ~ 1.5e-7 and S^8 ~ 2.6e-55, far below denorm_min.
    {
        const float z0  = 100.0f;
        const float up  = 101.0f;
        const float d1  = std::nextafter(z0, 0.0f);
        const float d2  = std::nextafter(d1, 0.0f);
        const float d3  = std::nextafter(d2, 0.0f);
        //                  N   E   S   W   NE  SE  SW  NW
        const lsdtt::lsdtt_raster_cpu star =
            make_mfd_star(z0, {d1, d2, up, up, up, d3, up, up}, 50.0);
        const float tw = old_mfd_total_w(star, 1, 1, 8.0f);
        check("F15 S ~ 1e-7, p = 8: the old float sum of S^8 underflows to exactly 0 "
              "(the cell was a silent sink)",
              tw == 0.0f, "old total_w " + std::to_string(tw));
        check_star_weights("S ~ 1e-7, p = 8", star, 8.0f);
    }
    {
        // 1 m cells, one-ULP drops: S ~ 7.6e-6 and 5.4e-6, S^8 ~ 1e-41 is
        // subnormal, and 1/total_w is +inf (the old weights were inf and the
        // graph build threw).
        const float z0 = 100.0f;
        const float d1 = std::nextafter(z0, 0.0f);
        //                  N   E       S   W       NE      SE  SW      NW
        const lsdtt::lsdtt_raster_cpu star =
            make_mfd_star(z0, {d1, 101.0f, d1, 101.0f, 101.0f, d1, 101.0f, 101.0f}, 1.0);
        const float tw = old_mfd_total_w(star, 1, 1, 8.0f);
        check("F15 S ~ 8e-6, p = 8: the old float sum is subnormal and 1/total_w overflows",
              tw > 0.0f && tw < std::numeric_limits<float>::min() && std::isinf(1.0f / tw),
              "old total_w " + std::to_string(tw));
        check_star_weights("S ~ 8e-6, p = 8", star, 8.0f);
    }
    {
        // The other end: S = 1e5 with p = 8 overflows (S^8 = 1e40 > FLT_MAX).
        const lsdtt::lsdtt_raster_cpu star =
            make_mfd_star(1.0e5f, {0.0f, 5.0e4f, 2.0e5f, 2.0e5f, 2.0e5f, 2.0e5f, 2.0e5f, 2.0e5f},
                          1.0);
        const float tw = old_mfd_total_w(star, 1, 1, 8.0f);
        check("F15 S = 1e5, p = 8: the old float sum overflows to +inf", std::isinf(tw),
              "old total_w " + std::to_string(tw));
        check_star_weights("S = 1e5, p = 8", star, 8.0f);
    }
    {
        // Control: an ordinary cell (S = 0.1, 0.05) takes the common path and
        // its weights equal the old formula's bitwise.
        const lsdtt::lsdtt_raster_cpu star =
            make_mfd_star(10.0f, {9.0f, 9.5f, 11.0f, 11.0f, 11.0f, 11.0f, 11.0f, 11.0f}, 10.0);
        const lsdtt::lsdtt_flowgraph_cpu fg = build_mfd(star, 8.0f);
        const float s_n = (10.0f - 9.0f) / 10.0f;
        const float s_e = (10.0f - 9.5f) / 10.0f;
        const float w_n = std::pow(s_n, 8.0f), w_e = std::pow(s_e, 8.0f);
        const float total = w_n + w_e;
        const float inv = 1.0f / total;
        const bool same = fg.n_receivers(4) == 2 &&
                          bits_of(fg.receiver_weight_at(4, 0)) == bits_of(w_n * inv) &&
                          bits_of(fg.receiver_weight_at(4, 1)) == bits_of(w_e * inv);
        check("F15 control S = 0.1 / 0.05, p = 8: weights bitwise equal the unrescaled formula",
              same);
    }
}

// =============================================================================
// Step 11b: rounds of refill and re-resolve, and the final priority-flood pass
// =============================================================================

using lsdtt::flat_resolution_choice;
constexpr flat_resolution_choice k_float = flat_resolution_choice::barnes2014b_float_step;
constexpr flat_resolution_choice k_grad  = flat_resolution_choice::barnes2014b_gradient;

std::string method_tag(flat_resolution_choice m)
{
    return m == k_float ? "float step" : "gradient";
}

std::string rounds_string(const lsdtt::flat_resolution_result& r)
{
    std::ostringstream os;
    os << "rounds " << r.n_rounds << " (";
    for (std::size_t i = 0; i < r.cells_without_descent_per_round.size(); ++i)
        os << (i ? ", " : "") << r.cells_without_descent_per_round[i];
    os << "), round 1 " << r.round1_n_pairs_raised_above_surroundings << "/"
       << r.round1_n_cells_raised_above_surroundings << "/" << r.round1_rim_cells_without_descent
       << ", changed after round 1 " << r.n_cells_changed_after_round1 << " (max "
       << std::setprecision(9) << r.max_extra_raise_after_round1_m << "), final pass "
       << r.n_cells_final_pass << " (max " << r.max_raise_final_pass_m << "), final rim "
       << r.n_rim_cells_without_descent << ", capped " << r.n_flats_gradient_capped
       << ", fallback " << r.n_flats_float_fallback << ", guarded " << r.n_flats_near_zero_guarded
       << ", below min slope " << r.n_gradient_cells_below_min_slope;
    return os.str();
}

// Valid non-exit cells with no strictly lower valid neighbour (independent of
// the resolver's own count).
std::vector<std::uint8_t> without_descent_cells(const lsdtt::lsdtt_raster_cpu& dem)
{
    const int nr = dem.get_meta().n_rows;
    const int nc = dem.get_meta().n_cols;
    const std::vector<float>&        Z = dem.get_data();
    const std::vector<std::uint8_t>& V = dem.get_mask();
    std::vector<std::uint8_t> out(Z.size(), 0);
    for (int r = 1; r < nr - 1; ++r)
        for (int c = 1; c < nc - 1; ++c)
        {
            const std::size_t k = static_cast<std::size_t>(r) * nc + c;
            if (!V[k]) continue;
            bool drains = false;
            for (int d = 0; d < 8; ++d)
            {
                const std::size_t q = static_cast<std::size_t>(r + lsdtt::grid::d8_clockwise_row[d]) * nc +
                                      (c + lsdtt::grid::d8_clockwise_col[d]);
                if (!V[q] || Z[q] < Z[k]) drains = true;
            }
            out[k] = drains ? 0 : 1;
        }
    return out;
}

std::int64_t count_set(const std::vector<std::uint8_t>& v)
{
    std::int64_t n = 0;
    for (const std::uint8_t x : v) n += x;
    return n;
}

// Cells with a strictly descending path to an exit (raster border or a nodata
// neighbour): valid cells in ascending (z, index) order, a cell joins if it is
// an exit or has a strictly lower neighbour that already joined. These are
// the cells the final pass must leave bitwise unchanged.
std::vector<std::uint8_t> strict_descent_set(const lsdtt::lsdtt_raster_cpu& dem)
{
    const int nr = dem.get_meta().n_rows;
    const int nc = dem.get_meta().n_cols;
    const std::vector<float>&        Z = dem.get_data();
    const std::vector<std::uint8_t>& V = dem.get_mask();
    std::vector<std::size_t> order;
    for (std::size_t k = 0; k < Z.size(); ++k)
        if (V[k]) order.push_back(k);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b)
              { return Z[a] != Z[b] ? Z[a] < Z[b] : a < b; });
    std::vector<std::uint8_t> in(Z.size(), 0);
    for (const std::size_t k : order)
    {
        const int r = static_cast<int>(k / nc), c = static_cast<int>(k % nc);
        bool joins = (r == 0 || r == nr - 1 || c == 0 || c == nc - 1);
        for (int d = 0; d < 8 && !joins; ++d)
        {
            const std::size_t q = static_cast<std::size_t>(r + lsdtt::grid::d8_clockwise_row[d]) * nc +
                                  (c + lsdtt::grid::d8_clockwise_col[d]);
            if (!V[q] || (Z[q] < Z[k] && in[q])) joins = true;
        }
        in[k] = joins ? 1 : 0;
    }
    return in;
}

// a vs b: number of valid cells that differ bitwise, number of those that are
// NOT strictly higher in b, number lowered, and the largest b - a.
struct raster_change { std::int64_t n_changed = 0, n_not_higher = 0; double max_raise = 0.0; };

raster_change change_between(const lsdtt::lsdtt_raster_cpu& a, const lsdtt::lsdtt_raster_cpu& b)
{
    raster_change out;
    for (std::size_t k = 0; k < a.get_data().size(); ++k)
    {
        if (!a.get_mask()[k]) continue;
        const float za = a.get_data()[k], zb = b.get_data()[k];
        if (bits_of(za) == bits_of(zb)) continue;
        ++out.n_changed;
        if (!(zb > za)) ++out.n_not_higher;
        out.max_raise = std::max(out.max_raise, static_cast<double>(zb) - static_cast<double>(za));
    }
    return out;
}

// The checks every default result must pass: no cell without descent (the
// resolver's count and an independent one), the router accepts it, no cell
// lowered against the input, and the changes after round 1 are exactly what
// the result says (every changed cell strictly higher than in the single pass).
void check_loop_result(const std::string& name, const lsdtt::lsdtt_raster_cpu& dem,
                       const lsdtt::flat_resolution_result& res,
                       const lsdtt::flat_resolution_result& one,
                       lsdtt::flat_resolution_choice method)
{
    check(name + ": final cells without descent 0 (resolver and independent recount)",
          res.n_rim_cells_without_descent == 0 &&
              count_set(without_descent_cells(res.resolved)) == 0,
          rounds_string(res));
    check_routable(name, res.resolved);
    check(name + ": no cell lower than the input",
          change_between(dem, res.resolved).n_not_higher == 0);
    const raster_change ch = change_between(one.resolved, res.resolved);
    check(name + ": cells changed after round 1 (" + std::to_string(ch.n_changed) +
              ") == n_cells_changed_after_round1, all strictly higher than the single pass,"
              " max == max_extra_raise_after_round1_m",
          ch.n_changed == res.n_cells_changed_after_round1 && ch.n_not_higher == 0 &&
              ch.max_raise == res.max_extra_raise_after_round1_m,
          std::to_string(ch.n_changed) + " / " + std::to_string(ch.n_not_higher) + " / " +
              std::to_string(ch.max_raise) + "; " + rounds_string(res));
    check(name + ": round-1 fields equal the single pass's final fields",
          res.round1_n_pairs_raised_above_surroundings == one.n_pairs_raised_above_surroundings &&
              res.round1_n_cells_raised_above_surroundings ==
                  one.n_cells_raised_above_surroundings &&
              res.round1_rim_cells_without_descent == one.n_rim_cells_without_descent &&
              !res.cells_without_descent_per_round.empty() &&
              res.cells_without_descent_per_round.front() == one.n_rim_cells_without_descent &&
              same_result(res.mask_diagnostics, one.mask_diagnostics),
          rounds_string(res));
    // F10: nothing left to resolve.
    lsdtt::flat_resolution_options again_opt;
    again_opt.method = method;
    const lsdtt::flat_resolution_result again = lsdtt::resolve_flats_barnes2014b(res.resolved, again_opt);
    check("F10 " + name + ": resolving the output again is bitwise unchanged, 1 round, no NO_FLOW",
          same_raster_bits(again.resolved, res.resolved) && again.n_rounds == 1 &&
              again.mask_diagnostics.n_no_flow == 0,
          rounds_string(again));
}


// -----------------------------------------------------------------------------
// F29: max_rounds = 1 with the final pass off is the pre-loop resolver
// -----------------------------------------------------------------------------
void run_f29_checks()
{
    std::cout << "\n=== F29: max_rounds 1, final pass off == the single pass (frozen before 11b) ===\n";

    // FNV-1a fingerprints of the resolver output at HEAD a831b93, taken before
    // Step 11b changed the code (scratch probe, 2026-10-09), with the HEAD
    // diagnostics {pairs, cells, cells without descent}.
    struct frozen { std::string name; grid_f g; flat_resolution_choice m; std::uint64_t hash;
                    std::int64_t pairs, cells, rim; };
    const std::vector<frozen> table = {
        {"knob",          make_knob(),          k_float, 0xd9d04e17e656363full, 8, 8, 1},
        {"knob",          make_knob(),          k_grad,  0xd9d04e17e656363full, 8, 8, 1},
        {"F7b rim 3 ULP", make_rimmed_flat(lsdtt::step_up_float32(100.0f, 3)), k_float,
         0x1939a61bfdc2e48full, 707, 233, 239},
        {"F7b rim 3 ULP", make_rimmed_flat(lsdtt::step_up_float32(100.0f, 3)), k_grad,
         0x1939a61bfdc2e48full, 707, 233, 239},
        {"terraces 2 ULP", make_ulp_terraces(2), k_float, 0x9f4527a308909d2cull, 25, 9, 9},
        {"terraces 2 ULP", make_ulp_terraces(2), k_grad,  0xc4eb92293e53a4edull, 0, 0, 0},
        {"terraces 3 ULP", make_ulp_terraces(3), k_float, 0x01eb79a3fe207379ull, 25, 9, 9},
        {"terraces 3 ULP", make_ulp_terraces(3), k_grad,  0xfe9142b8948eb7e8ull, 0, 0, 0},
        {"cascade 3",     make_cascade(3, 2),   k_float, 0x26e7cd06c586cce4ull, 50, 18, 18},
        {"cascade 3",     make_cascade(3, 2),   k_grad,  0xc76f5299b1df0823ull, 25, 9, 9},
        {"cascade 5",     make_cascade(5, 2),   k_float, 0x429f54e99c28692cull, 100, 36, 36},
        {"cascade 5",     make_cascade(5, 2),   k_grad,  0x8bf8d55239b496efull, 75, 27, 27},
        {"cascade 8",     make_cascade(8, 2),   k_float, 0x2d4f01ab8bb17078ull, 175, 63, 63},
        {"cascade 8",     make_cascade(8, 2),   k_grad,  0xdd0fe1d3329d540bull, 150, 54, 54},
        {"cascade 8 at 0 m", make_cascade(8, 2, 0.0f), k_float, 0xd954ebb20c0220daull, 175, 63, 63},
        {"cascade 8 at 0 m", make_cascade(8, 2, 0.0f), k_grad,  0x476b92b6dd8b686cull, 0, 0, 0},
    };
    for (const frozen& f : table)
    {
        const lsdtt::flat_resolution_result one = single_pass(f.g.raster(), f.m);
        std::ostringstream h;
        h << "0x" << std::hex << fnv_bits(one.resolved);
        check("F29 " + f.name + " (" + method_tag(f.m) + "): single pass bitwise == pre-11b output"
                  " and diagnostics; 1 round, nothing after round 1",
              fnv_bits(one.resolved) == f.hash &&
                  one.n_pairs_raised_above_surroundings == f.pairs &&
                  one.n_cells_raised_above_surroundings == f.cells &&
                  one.n_rim_cells_without_descent == f.rim && one.n_rounds == 1 &&
                  one.cells_without_descent_per_round == std::vector<std::int64_t>{f.rim} &&
                  one.round1_rim_cells_without_descent == f.rim &&
                  one.round1_n_pairs_raised_above_surroundings == f.pairs &&
                  one.n_cells_changed_after_round1 == 0 && one.n_cells_final_pass == 0,
              h.str() + "; " + rounds_string(one));
    }

    // Fixtures that strand nothing in round 1: the defaults ARE the single
    // pass, raster and every diagnostic (so the Step 3/4 pins keep meaning).
    grid_f bump = make_valley();
    bump.at(3, 2) = lsdtt::step_up_float32(100.0f, 2);
    const std::vector<std::pair<std::string, lsdtt::lsdtt_raster_cpu>> clean = {
        {"valley", make_valley().raster()},
        {"open flat edge", make_open_flat_edge().raster()},
        {"interior nodata", make_valley_with_hole().raster()},
        {"two terraces", make_two_terraces().raster()},
        {"mesa", make_mesa().raster()},
        {"rim 1 ULP (fixture 6)", make_rim_1ulp().raster()},
        {"valley floor -50", make_valley(-50.0f).raster()},
        {"valley floor 0", make_valley(0.0f).raster()},
        {"valley floor 4000", make_valley(4000.0f).raster()},
        {"valley 4000 m, 1 m cells", make_valley(4000.0f).raster(1.0)},
        {"F7 rimmed flat 100.01", make_rimmed_flat(100.01f).raster()},
        {"filled fractal", make_quantised_fractal(true)},
    };
    for (const auto& [name, dem] : clean)
        for (const flat_resolution_choice m : {k_float, k_grad})
        {
            const lsdtt::flat_resolution_result one = single_pass(dem, m);
            const lsdtt::flat_resolution_result def = resolve_rounds(dem, m, 4, true);
            check("F29 " + name + " (" + method_tag(m) + "): strands nothing; defaults bitwise =="
                      " single pass, every diagnostic equal",
                  one.n_rim_cells_without_descent == 0 && def.n_rounds == 1 &&
                      def.n_cells_final_pass == 0 && same_raster_bits(one.resolved, def.resolved) &&
                      same_diagnostics(one, def),
                  rounds_string(def));
        }
    {
        // The pair-rule fixture (bump_2ulp in O1): measured, not assumed.
        const lsdtt::flat_resolution_result one = single_pass(bump.raster());
        const lsdtt::flat_resolution_result def = resolve(bump.raster());
        std::cout << "      bump 2 ULP (pair rule, O1 bump_2ulp): single pass "
                  << result_string(one) << "; defaults " << rounds_string(def) << "\n";
        // It strands the bump itself (mask 7 around a 2-ULP cell), so O1's
        // bump_2ulp row changes under the loop (Step 11e).
        check("F29 bump 2 ULP: single pass strands 1 cell; defaults take 2 rounds (1, 0) and"
              " change only that cell (pinned)",
              one.n_rim_cells_without_descent == 1 && def.n_rounds == 2 &&
                  def.cells_without_descent_per_round == std::vector<std::int64_t>{1, 0} &&
                  def.n_cells_changed_after_round1 == 1 && def.n_cells_final_pass == 0,
              rounds_string(def));
        check_loop_result("F29 bump 2 ULP", bump.raster(), def, one, k_float);
    }
}


// -----------------------------------------------------------------------------
// F21 (category a, an interior cell a few ULPs above a flat) and
// F22 (category b, a flat a few ULPs above the next)
// -----------------------------------------------------------------------------
void run_f21_f22_checks()
{
    std::cout << "\n=== F21: category (a), knob and rim a few ULPs above a flat ===\n";

    struct case_a { std::string name; grid_f g; flat_resolution_choice m;
                    std::vector<std::int64_t> per_round; };
    const std::vector<case_a> cases_a = {
        {"knob 1 ULP", make_knob(), k_float, {1, 0}},
        {"knob 1 ULP", make_knob(), k_grad,  {1, 0}},
        {"rim 3 ULP (F7b)", make_rimmed_flat(lsdtt::step_up_float32(100.0f, 3)), k_float, {239, 0}},
        {"rim 3 ULP (F7b)", make_rimmed_flat(lsdtt::step_up_float32(100.0f, 3)), k_grad,  {239, 0}},
    };
    for (const case_a& c : cases_a)
    {
        const std::string name = "F21 " + c.name + " (" + method_tag(c.m) + ")";
        const lsdtt::lsdtt_raster_cpu dem = c.g.raster();
        const lsdtt::flat_resolution_result one = single_pass(dem, c.m);
        std::string err;
        try { (void)build_d8(one.resolved); }
        catch (const std::exception& e) { err = e.what(); }
        check(name + ": single pass strands cells and the router refuses them",
              one.n_rim_cells_without_descent > 0 &&
                  err.find("could not assign a receiver") != std::string::npos,
              err);
        const lsdtt::flat_resolution_result res = resolve_rounds(dem, c.m, 4, true);
        std::cout << "      " << name << ": " << rounds_string(res) << "\n";
        check(name + ": defaults take " + std::to_string(c.per_round.size()) +
                  " rounds (pinned), no final pass",
              res.n_rounds == static_cast<std::int32_t>(c.per_round.size()) &&
                  res.cells_without_descent_per_round == c.per_round && res.n_cells_final_pass == 0,
              rounds_string(res));
        check_loop_result(name, dem, res, one, c.m);
        const lsdtt::flat_resolution_result r1 = resolve_rounds(dem, c.m, 4, true, 1);
        const lsdtt::flat_resolution_result r4 = resolve_rounds(dem, c.m, 4, true, 4);
        check("F12 " + name + ": n_threads 1 vs 4 bitwise raster and every diagnostic",
              same_raster_bits(r1.resolved, r4.resolved) && same_diagnostics(r1, r4) &&
                  same_raster_bits(r1.resolved, res.resolved));
    }
    {
        // The knob: only the knob itself changes after round 1.
        const lsdtt::flat_resolution_result res = resolve(make_knob().raster());
        check("F21 knob: exactly one cell, the knob (5,12), changed after round 1",
              res.n_cells_changed_after_round1 == 1 &&
                  bits_of(res.resolved.get_data()[5 * 24 + 12]) !=
                      bits_of(single_pass(make_knob().raster()).resolved.get_data()[5 * 24 + 12]),
              rounds_string(res));
    }

    std::cout << "\n=== F22: category (b), a terrace a few ULPs above the next ===\n";
    for (const int gap : {2, 3})
    {
        const lsdtt::lsdtt_raster_cpu dem = make_ulp_terraces(gap).raster();
        const std::string tag = "F22 terraces " + std::to_string(gap) + " ULP";

        // Float step: round 1 strands the upper terrace's low edges.
        const lsdtt::flat_resolution_result one = single_pass(dem);
        const std::vector<std::uint8_t> stranded = without_descent_cells(one.resolved);
        std::int64_t n_low_edge_col = 0;
        for (int r = 1; r <= 9; ++r) n_low_edge_col += stranded[static_cast<std::size_t>(r) * 24 + 11];
        check(tag + " (float step): single pass strands 9 cells, all the upper terrace's low"
                    " edges (col 11)",
              one.n_rim_cells_without_descent == 9 && count_set(stranded) == 9 && n_low_edge_col == 9,
              result_string(one));
        const lsdtt::flat_resolution_result res = resolve(dem);
        std::cout << "      " << tag << " (float step): " << rounds_string(res) << "\n";
        const std::vector<std::int64_t> want =
            gap == 2 ? std::vector<std::int64_t>{9, 9, 0} : std::vector<std::int64_t>{9, 7, 0};
        check(tag + " (float step): 3 rounds (pinned), no final pass",
              res.n_rounds == 3 && res.cells_without_descent_per_round == want &&
                  res.n_cells_final_pass == 0,
              rounds_string(res));
        check_loop_result(tag + " (float step)", dem, res, one, k_float);
        bool lower_untouched = true;
        for (int r = 0; r < 11; ++r)
            for (int c = 12; c < 24; ++c)
            {
                const std::size_t k = static_cast<std::size_t>(r) * 24 + c;
                if (bits_of(res.resolved.get_data()[k]) != bits_of(one.resolved.get_data()[k]))
                    lower_untouched = false;
            }
        check(tag + " (float step): the drained lower terrace (cols 12-23) is bitwise its"
                    " round-1 value",
              lower_untouched);

        // Gradient: the upper terrace keeps its gradient (its low edges are
        // raised 2 u_q, far above the lower terrace's ULP raise); the lower
        // terrace is capped by them and falls back. Nothing strands.
        const lsdtt::flat_resolution_result g = resolve_gradient(dem);
        check(tag + " (gradient): 1 round, capped 1, fallback 1 (the lower terrace), routable",
              g.n_rounds == 1 && g.n_flats_gradient_capped == 1 && g.n_flats_float_fallback == 1 &&
                  g.n_rim_cells_without_descent == 0,
              rounds_string(g));
        check_routable(tag + " (gradient)", g.resolved);
    }
}


// -----------------------------------------------------------------------------
// F23: cascades of k flats 2 ULPs apart; the final pass
// -----------------------------------------------------------------------------

// Lowest ordered key among cells without descent (m_k of plan 8.2).
std::int64_t lowest_stranded_key(const lsdtt::lsdtt_raster_cpu& dem)
{
    const std::vector<std::uint8_t> s = without_descent_cells(dem);
    std::int64_t m = std::numeric_limits<std::int64_t>::max();
    for (std::size_t k = 0; k < s.size(); ++k)
        if (s[k]) m = std::min(m, ordered_key(dem.get_data()[k]));
    return m;
}

void run_f23_checks()
{
    std::cout << "\n=== F23: cascades of k terraces 2 ULPs apart; the final pass ===\n";

    struct cascade_case { int k; flat_resolution_choice m; std::vector<std::int64_t> per_round;
                          bool final_pass; };
    // Pinned on the first run (2026-10-09).
    const std::vector<cascade_case> cases = {
        {3, k_float, {18, 16, 7, 0},   false},
        {3, k_grad,  {9, 7, 0},        false},
        {5, k_float, {36, 34, 25, 11}, true},
        {5, k_grad,  {27, 25, 16, 2},  true},
        {8, k_float, {63, 61, 52, 38}, true},
        {8, k_grad,  {54, 52, 43, 29}, true},
    };
    for (const cascade_case& cc : cases)
    {
        const std::string name = "F23 cascade " + std::to_string(cc.k) + " (" + method_tag(cc.m) + ")";
        const lsdtt::lsdtt_raster_cpu dem = make_cascade(cc.k, 2).raster();
        const lsdtt::flat_resolution_result res = resolve_rounds(dem, cc.m, 4, true);
        std::cout << "      " << name << ": " << rounds_string(res) << "\n";
        std::cout << "      " << name << ": hypothesis rounds <= k + 1 (report only): "
                  << (res.n_rounds <= cc.k + 1 ? "holds" : "fails") << "\n";
        check(name + ": per-round counts pinned, final pass " + (cc.final_pass ? "ran" : "not needed"),
              res.cells_without_descent_per_round == cc.per_round &&
                  res.n_rounds == static_cast<std::int32_t>(cc.per_round.size()) &&
                  (cc.final_pass ? (res.n_rounds == 4 && res.n_cells_final_pass > 0)
                                 : res.n_cells_final_pass == 0),
              rounds_string(res));
        const lsdtt::flat_resolution_result one = single_pass(dem, cc.m);
        check_loop_result(name, dem, res, one, cc.m);

        // Every round's output, from max_rounds = 1..n with the final pass off.
        std::vector<lsdtt::flat_resolution_result> rounds;
        for (int r = 1; r <= res.n_rounds; ++r) rounds.push_back(resolve_rounds(dem, cc.m, r, false));
        bool counts_prefix = true, none_lowered = true, stranded_raised = true, m_increasing = true;
        for (std::size_t r = 0; r < rounds.size(); ++r)
        {
            const std::vector<std::int64_t> prefix(cc.per_round.begin(),
                                                   cc.per_round.begin() + static_cast<long>(r) + 1);
            if (rounds[r].cells_without_descent_per_round != prefix) counts_prefix = false;
            if (r == 0) continue;
            const lsdtt::lsdtt_raster_cpu& prev = rounds[r - 1].resolved;
            const lsdtt::lsdtt_raster_cpu& cur  = rounds[r].resolved;
            if (change_between(prev, cur).n_not_higher != 0) none_lowered = false;
            const std::vector<std::uint8_t> s = without_descent_cells(prev);
            for (std::size_t k = 0; k < s.size(); ++k)
                if (s[k] && !(cur.get_data()[k] > prev.get_data()[k])) stranded_raised = false;
            if (rounds[r].n_rim_cells_without_descent > 0 &&
                !(lowest_stranded_key(cur) > lowest_stranded_key(prev)))
                m_increasing = false;
        }
        check(name + ": max_rounds = r gives the first r per-round counts", counts_prefix);
        check(name + ": no cell lowered between rounds; every cell without descent after round k"
                     " is strictly raised in round k+1; m_k strictly increasing",
              none_lowered && stranded_raised && m_increasing);
        check(name + ": with the final pass off, max_rounds 4 == the defaults before the pass"
                     " (same rounds, same per-round counts)",
              rounds.back().n_rounds == res.n_rounds &&
                  rounds.back().cells_without_descent_per_round == res.cells_without_descent_per_round);

        if (cc.final_pass)
        {
            // Draining cells untouched: every cell with a strictly descending
            // path to an exit in the pre-pass surface is bitwise unchanged;
            // only cells off such paths (the remaining pits, flats and the
            // cells draining into them) change, each strictly up.
            const lsdtt::lsdtt_raster_cpu& before = rounds.back().resolved;
            const std::vector<std::uint8_t> D = strict_descent_set(before);
            std::int64_t n_d = 0, n_d_changed = 0, n_changed = 0, n_changed_not_higher = 0,
                         n_lower_not_d = 0;
            double max_raise = 0.0;
            const int nc = before.get_meta().n_cols, nr = before.get_meta().n_rows;
            for (std::size_t k = 0; k < D.size(); ++k)
            {
                if (!before.get_mask()[k]) continue;
                const float zb = before.get_data()[k], za = res.resolved.get_data()[k];
                const bool changed = bits_of(zb) != bits_of(za);
                n_d += D[k];
                if (D[k] && changed) ++n_d_changed;
                if (changed)
                {
                    ++n_changed;
                    if (!(za > zb)) ++n_changed_not_higher;
                    max_raise = std::max(max_raise, static_cast<double>(za) - static_cast<double>(zb));
                }
                // Context: cells with a lower neighbour that are nonetheless
                // not on a strict descent path (they drain into a pit).
                const int r = static_cast<int>(k / nc), c = static_cast<int>(k % nc);
                if (!D[k] && r > 0 && r < nr - 1 && c > 0 && c < nc - 1)
                    for (int d = 0; d < 8; ++d)
                    {
                        const std::size_t q = static_cast<std::size_t>(r + lsdtt::grid::d8_clockwise_row[d]) * nc +
                                              (c + lsdtt::grid::d8_clockwise_col[d]);
                        if (before.get_data()[q] < zb) { ++n_lower_not_d; break; }
                    }
            }
            std::cout << "      " << name << ": pre-pass surface: " << n_d
                      << " cells on strict descent paths, " << n_lower_not_d
                      << " with a lower neighbour but draining into a pit; final pass changed "
                      << n_changed << "\n";
            check(name + ": final pass leaves every strict-descent cell (" + std::to_string(n_d) +
                      ") bitwise unchanged",
                  n_d > 0 && n_d_changed == 0, std::to_string(n_d_changed) + " changed");
            check(name + ": final pass changes exactly n_cells_final_pass cells, each strictly up,"
                         " max == max_raise_final_pass_m",
                  n_changed == res.n_cells_final_pass && n_changed_not_higher == 0 &&
                      max_raise == res.max_raise_final_pass_m,
                  std::to_string(n_changed) + " vs " + rounds_string(res));
            // At 100 m the pass steps one ULP (2^-17 m) per cell: its largest
            // raise is a whole number of ULPs.
            check(name + ": final-pass raise is a whole number of ULP(100) = 2^-17 m",
                  res.max_raise_final_pass_m > 0.0 &&
                      std::fmod(res.max_raise_final_pass_m, std::ldexp(1.0, -17)) == 0.0,
                  std::to_string(res.max_raise_final_pass_m));

            const lsdtt::flat_resolution_result t1 = resolve_rounds(dem, cc.m, 4, true, 1);
            const lsdtt::flat_resolution_result t4 = resolve_rounds(dem, cc.m, 4, true, 4);
            check("F12 " + name + ": n_threads 1 vs 4 bitwise raster and every diagnostic",
                  same_raster_bits(t1.resolved, t4.resolved) && same_diagnostics(t1, t4) &&
                      same_raster_bits(t1.resolved, res.resolved));
        }
    }
}


// -----------------------------------------------------------------------------
// F25: near zero -- the final pass honours the D3 guard
// -----------------------------------------------------------------------------
void run_f25_checks()
{
    std::cout << "\n=== F25: cascade of 8 at 0 m (guarded), final pass ===\n";

    const lsdtt::lsdtt_raster_cpu dem = make_cascade(8, 2, 0.0f).raster();
    const lsdtt::flat_resolution_result res = resolve(dem);
    std::cout << "      " << rounds_string(res) << "\n";
    check("F25 cascade 8 at 0 m (float step): 4 rounds, final pass ran, guarded regions summed"
          " over rounds == 28 (pinned)",
          res.n_rounds == 4 && res.n_cells_final_pass > 0 && res.n_flats_near_zero_guarded == 28,
          rounds_string(res));
    check_loop_result("F25 cascade 8 at 0 m (float step)", dem, res, single_pass(dem), k_float);
    const float_slopes s = d8_float_slopes(res.resolved);
    const double bound = (1.0 / 8388608.0) / (std::sqrt(2.0) * 10.0) * (1.0 - 1e-6);
    std::cout << "      min float32 D8 slope " << std::setprecision(9) << s.min << " over " << s.n
              << " steps (bound " << bound << "), final-pass max raise "
              << res.max_raise_final_pass_m << " m\n";
    check("F25 every float32 D8 slope > 0 and >= 2^-23/(sqrt2 L): the final pass keeps the guard",
          s.n > 0 && s.n_zero == 0 && s.min > 0.0f && static_cast<double>(s.min) >= bound,
          "min " + std::to_string(s.min) + ", zeros " + std::to_string(s.n_zero));
    check("F25 the final pass raises by whole multiples of 2^-23 m here",
          std::fmod(res.max_raise_final_pass_m, 1.0 / 8388608.0) == 0.0,
          std::to_string(res.max_raise_final_pass_m));

    // Control: the same cascade without the guard leaves zero float32 slopes
    // (native ULPs at 0 m), so the pass really is guard-dependent.
    lsdtt::flat_resolution_options off;
    off.float_step_near_zero_guard = false;
    const lsdtt::flat_resolution_result nog = lsdtt::resolve_flats_barnes2014b(dem, off);
    check("F25 control, guard off: still routable (double router) with 0 cells without descent",
          nog.n_rim_cells_without_descent == 0, rounds_string(nog));
}


// -----------------------------------------------------------------------------
// F26: gradient diagnostics across rounds, recounted independently
// -----------------------------------------------------------------------------
//
// The gradient cells are rebuilt from the per-round outputs: in round r the
// test refills round r-1's output (round 1: the input), computes its mask, and
// takes every NO_FLOW cell (label > 0, mask > 2, off the border). A cell whose
// round-r value equals the float-step raise of its input value is float
// stepped (flag 0), otherwise gradient-raised (flag 1). Every cell changed by
// the final pass is flagged. (A gradient unit of exactly one ULP with no
// binade crossing would be indistinguishable from float steps; no fixture
// here has one: their units are 186 q or quantise to 0.)
// The recount for one input and its default gradient result. Also checks
// that the capped / fallback counts grow with max_rounds and end at the
// default's.
//
// AMBIGUOUS cells: a float-stepped cell whose float-step raise equals
// z + mask x ULP(z) (no binade crossing) is also what a region whose unit was
// capped to exactly one quantum would produce, so the raster cannot say which
// method the resolver used there. They are left out of min_g / n_below (as
// above) and counted in the *_with_ambiguous bounds. The synthetic fixtures
// have none; the real-terrain crop has capped regions that do.
struct gradient_recount
{
    double       min_g   = std::numeric_limits<double>::infinity();
    std::int64_t n_flag  = 0;
    std::int64_t n_below = 0;
    std::int64_t n_ambiguous = 0;
    double       min_g_with_ambiguous   = std::numeric_limits<double>::infinity();
    std::int64_t n_below_with_ambiguous = 0;
    bool         counts_consistent = true;
};

gradient_recount recount_gradient_cells(const lsdtt::lsdtt_raster_cpu& dem,
                                        const lsdtt::flat_resolution_result& res)
{
    const int nr = dem.get_meta().n_rows, nc = dem.get_meta().n_cols;
    std::vector<std::uint8_t> flag(dem.get_data().size(), 0);
    lsdtt::lsdtt_raster_cpu prev_out = dem;
    gradient_recount out;
    std::int64_t prev_capped = 0, prev_fallback = 0;
    for (int r = 1; r <= res.n_rounds; ++r)
    {
        const lsdtt::flat_resolution_result rr = resolve_rounds(dem, k_grad, r, false);
        const lsdtt::lsdtt_raster_cpu input = r == 1 ? dem : lsdtt::fill_pits_reconstruction(prev_out);
        const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(input);
        for (int y = 1; y < nr - 1; ++y)
            for (int x = 1; x < nc - 1; ++x)
            {
                const std::size_t k = static_cast<std::size_t>(y) * nc + x;
                if (m.flat_region_label[k] <= 0 || m.mask[k] <= 2) continue;
                const float zi = input.get_data()[k];
                const float fs = std::fabs(zi) < 1.0f
                    ? static_cast<float>(static_cast<double>(zi) + m.mask[k] / 8388608.0)
                    : lsdtt::step_up_float32(zi, m.mask[k]);
                const float zo = rr.resolved.get_data()[k];
                const double one_quantum =
                    static_cast<double>(std::nextafter(zi, std::numeric_limits<float>::infinity())) -
                    static_cast<double>(zi);
                const bool ambiguous =
                    bits_of(zo) == bits_of(fs) &&
                    bits_of(fs) == bits_of(static_cast<float>(static_cast<double>(zi) +
                                                              m.mask[k] * one_quantum));
                flag[k] = bits_of(zo) != bits_of(fs) ? 1 : (ambiguous ? 2 : 0);
            }
        if (rr.n_flats_gradient_capped < prev_capped || rr.n_flats_float_fallback < prev_fallback)
            out.counts_consistent = false;
        prev_capped = rr.n_flats_gradient_capped;
        prev_fallback = rr.n_flats_float_fallback;
        prev_out = rr.resolved;
    }
    if (prev_capped != res.n_flats_gradient_capped || prev_fallback != res.n_flats_float_fallback)
        out.counts_consistent = false;
    // Final pass cells.
    for (std::size_t k = 0; k < flag.size(); ++k)
        if (dem.get_mask()[k] && bits_of(prev_out.get_data()[k]) != bits_of(res.resolved.get_data()[k]))
            flag[k] = 1;

    for (std::size_t k = 0; k < flag.size(); ++k)
    {
        if (!flag[k]) continue;
        const double sl    = steepest_d8_slope(res.resolved, static_cast<std::int64_t>(k));
        const bool   below = sl < static_cast<double>(1.0e-4f);
        out.min_g_with_ambiguous = std::min(out.min_g_with_ambiguous, sl);
        if (below) ++out.n_below_with_ambiguous;
        if (flag[k] == 2) { ++out.n_ambiguous; continue; }
        ++out.n_flag;
        out.min_g = std::min(out.min_g, sl);
        if (below) ++out.n_below;
    }
    return out;
}

// F26 assertions on one input (shared with the real-terrain mode). With no
// ambiguous cell the recount is exact; otherwise the resolver's values must
// lie between the recount without and with the ambiguous cells.
void check_gradient_recount(const std::string& name, const lsdtt::lsdtt_raster_cpu& dem,
                            const lsdtt::flat_resolution_result& res)
{
    const gradient_recount g = recount_gradient_cells(dem, res);
    std::cout << "      " << name << ": " << g.n_flag << " gradient cells (+" << g.n_ambiguous
              << " ambiguous), recount min " << std::setprecision(9) << g.min_g << " ("
              << g.min_g_with_ambiguous << " with ambiguous), below " << g.n_below << " ("
              << g.n_below_with_ambiguous << " with ambiguous); " << rounds_string(res) << "\n";
    const std::string detail =
        std::to_string(res.min_effective_gradient) + " vs " + std::to_string(g.min_g) + " / " +
        std::to_string(g.min_g_with_ambiguous) + ", " +
        std::to_string(res.n_gradient_cells_below_min_slope) + " vs " + std::to_string(g.n_below) +
        " / " + std::to_string(g.n_below_with_ambiguous);
    if (g.n_ambiguous == 0)
    {
        check("F26 " + name + ": min_effective_gradient and n_gradient_cells_below_min_slope =="
                  " the independent recount on the final raster",
              res.min_effective_gradient == g.min_g && res.n_gradient_cells_below_min_slope == g.n_below,
              detail);
    }
    else
    {
        check("F26 " + name + ": min_effective_gradient and n_gradient_cells_below_min_slope lie"
                  " within the recount without / with the " + std::to_string(g.n_ambiguous) +
                  " ambiguous cells",
              res.min_effective_gradient <= g.min_g &&
                  res.min_effective_gradient >= g.min_g_with_ambiguous &&
                  res.n_gradient_cells_below_min_slope >= g.n_below &&
                  res.n_gradient_cells_below_min_slope <= g.n_below_with_ambiguous,
              detail);
    }
    check("F26 " + name + ": capped / fallback counts grow with max_rounds and equal the"
              " default's at max_rounds = n_rounds",
          g.counts_consistent, rounds_string(res));
    if (res.n_cells_final_pass > 0)
    {
        check("F26 " + name + ": every final-pass cell is below min_slope, so the count is at"
                  " least n_cells_final_pass",
              res.n_gradient_cells_below_min_slope >= res.n_cells_final_pass, rounds_string(res));
    }
}

void run_f26_checks()
{
    std::cout << "\n=== F26: min_effective_gradient and cells below min_slope across rounds ===\n";

    const std::vector<std::pair<std::string, lsdtt::lsdtt_raster_cpu>> fixtures = {
        {"knob", make_knob().raster()},
        {"cascade 3", make_cascade(3, 2).raster()},
        {"cascade 5", make_cascade(5, 2).raster()},
        {"cascade 8", make_cascade(8, 2).raster()},
        {"valley", make_valley().raster()},
        {"F7 rimmed flat", make_rimmed_flat(100.01f).raster()},
    };
    for (const auto& [name, dem] : fixtures)
        check_gradient_recount(name, dem, resolve_gradient(dem));
    {
        const lsdtt::flat_resolution_result fs = resolve(make_cascade(8, 2).raster());
        check("F26 float step: n_gradient_cells_below_min_slope 0 and min_effective_gradient +inf"
              " even with a final pass",
              fs.n_cells_final_pass > 0 && fs.n_gradient_cells_below_min_slope == 0 &&
                  std::isinf(fs.min_effective_gradient),
              rounds_string(fs));
    }
}


// -----------------------------------------------------------------------------
// F27: rounds >= 2 raise only NO_FLOW cells; options
// -----------------------------------------------------------------------------
void run_f27_and_options_checks()
{
    std::cout << "\n=== F27: rounds >= 2 raise NO_FLOW cells only, never low edges ===\n";

    for (const auto& [name, g] : std::vector<std::pair<std::string, grid_f>>{
             {"knob", make_knob()}, {"terraces 2 ULP", make_ulp_terraces(2)},
             {"cascade 5", make_cascade(5, 2)}})
    {
        const lsdtt::lsdtt_raster_cpu dem = g.raster();
        const lsdtt::lsdtt_raster_cpu refilled =
            lsdtt::fill_pits_reconstruction(single_pass(dem).resolved);
        const lsdtt::barnes2014b_flat_mask m = lsdtt::compute_barnes2014b_flat_mask(refilled);
        const lsdtt::flat_resolution_result two = resolve_rounds(dem, k_float, 2, false);
        const towards_reference ref = compute_towards_reference(refilled, m.flat_region_label);
        std::int64_t n_diff = 0, n_diff_bad = 0, n_low = 0, n_low_changed = 0, n_nf_bad = 0;
        for (std::size_t k = 0; k < m.mask.size(); ++k)
        {
            const bool differs = bits_of(refilled.get_data()[k]) != bits_of(two.resolved.get_data()[k]);
            if (differs) { ++n_diff; if (m.flat_region_label[k] <= 0 || m.mask[k] <= 2) ++n_diff_bad; }
            if (m.flat_region_label[k] > 0 && m.mask[k] == 2) { ++n_low; if (differs) ++n_low_changed; }
            if (ref.no_flow[k] && m.mask[k] <= 2) ++n_nf_bad;
        }
        check("F27 " + name + ": round 2 changes " + std::to_string(n_diff) +
                  " cells of the refill, all with mask > 2; all " + std::to_string(n_low) +
                  " low edges (mask 2) bitwise unchanged; no NO_FLOW cell has mask <= 2",
              n_diff > 0 && n_diff_bad == 0 && n_low > 0 && n_low_changed == 0 && n_nf_bad == 0,
              std::to_string(n_diff_bad) + " / " + std::to_string(n_low_changed) + " / " +
                  std::to_string(n_nf_bad));
    }

    std::cout << "\n=== Options: max_rounds must be >= 1 ===\n";
    for (const int bad : {0, -1})
    {
        std::string err;
        try { (void)resolve_rounds(make_valley().raster(), k_float, bad, true); }
        catch (const std::invalid_argument& e) { err = e.what(); }
        catch (...) { err = "<other>"; }
        check("API max_rounds " + std::to_string(bad) + " throws std::invalid_argument, exact message",
              err == "lsdtt::resolve_flats_barnes2014b: max_rounds must be >= 1; got " +
                         std::to_string(bad),
              err);
    }
    {
        // The final pass alone (max_rounds = 1) also makes the surface
        // routable; the round-1 output stays the single pass.
        const lsdtt::lsdtt_raster_cpu dem = make_cascade(5, 2).raster();
        const lsdtt::flat_resolution_result res = resolve_rounds(dem, k_float, 1, true);
        check("API max_rounds 1 with the final pass: 1 round, final pass ran, routable",
              res.n_rounds == 1 && res.n_cells_final_pass > 0 &&
                  res.n_rim_cells_without_descent == 0,
              rounds_string(res));
        check_routable("max_rounds 1 + final pass", res.resolved);
        check("API defaults: max_rounds 4 and the final pass on",
              lsdtt::flat_resolution_options{}.max_rounds == 4 &&
                  lsdtt::k_flat_resolution_default_max_rounds == 4 &&
                  lsdtt::flat_resolution_options{}.final_priority_flood_pass);
    }
}


// -----------------------------------------------------------------------------
// Real terrain (Step 11d): the committed Copernicus GLO-30 lakeland crop
// -----------------------------------------------------------------------------
//
// tests/data/flat_resolution_lakeland_crop_dem.tif, 128 x 128 at 30 m, no
// nodata (provenance in tests/README.md). Lake surfaces a few ULPs apart: a
// single Barnes pass strands both rim cells (category a: not on a flat of the
// filled input) and low edges (category b), so the D8 router refuses it -- the
// failure the synthetic fixtures missed. Pins taken on the first run
// (2026-10-10) and equal to the scratch measurement that chose the crop.
void run_real_terrain_checks(const std::string& path)
{
    std::cout << "=== Real terrain: " << path << " ===\n";

    lsdtt::lsdtt_raster_cpu dem;
    try
    {
        lsdtt::lsdtt_data_loader loader;
        loader.open_raster(path);
        lsdtt::lsdtt_raster_tile tile = loader.read_full();
        dem.set_from_vectors(std::move(tile.data), std::move(tile.mask), tile.meta);
    }
    catch (const std::exception& e)
    {
        check("RT the crop loads", false, e.what());
        return;
    }
    const lsdtt::lsdtt_raster_meta& meta = dem.get_meta();
    std::int64_t n_valid = 0;
    for (const std::uint8_t v : dem.get_mask()) n_valid += v;
    check("RT the crop is 128 x 128 at 30 m with every cell valid",
          meta.n_rows == 128 && meta.n_cols == 128 && meta.cell_size == 30.0 && n_valid == 128 * 128,
          std::to_string(meta.n_rows) + " x " + std::to_string(meta.n_cols) + ", " +
              std::to_string(n_valid) + " valid");

    // What the CLIs resolve: the true-flat fill (fill_pits dispatch).
    const lsdtt::lsdtt_raster_cpu filled = lsdtt::fill_pits_reconstruction(dem);
    const lsdtt::barnes2014b_flat_mask fmask = lsdtt::compute_barnes2014b_flat_mask(filled);

    struct rt_case
    {
        flat_resolution_choice    m;
        std::int64_t              n_rim, n_low_edge;   // round 1, categories (a) and (b)
        std::vector<std::int64_t> per_round;
        std::int64_t              n_final_pass, n_changed_after_round1;
    };
    const std::vector<rt_case> cases = {
        {k_float, 34, 83, {117, 44, 26, 28}, 107, 419},
        {k_grad,  34, 81, {115, 56, 43, 30}, 108, 412},
    };
    for (const rt_case& c : cases)
    {
        const std::string name = "RT lakeland crop (" + method_tag(c.m) + ")";

        // The single pass (max_rounds 1, final pass off): RichDEM's result.
        const lsdtt::flat_resolution_result one = single_pass(filled, c.m);
        const std::vector<std::uint8_t> stranded = without_descent_cells(one.resolved);
        std::int64_t n_a = 0, n_b = 0, n_other = 0;
        // Mask 0 (unlabelled, or a draining cell of a flat region) is a rim
        // cell, mask 2 a low edge, mask > 2 a NO_FLOW cell of the filled input.
        for (std::size_t k = 0; k < stranded.size(); ++k)
        {
            if (!stranded[k]) continue;
            if (fmask.flat_region_label[k] <= 0 || fmask.mask[k] == 0) ++n_a;
            else if (fmask.mask[k] == 2) ++n_b;
            else ++n_other;
        }
        const std::int64_t n_r1 = c.per_round.front();
        check(name + ": single pass leaves " + std::to_string(n_r1) + " cells without descent: " +
                  std::to_string(c.n_rim) + " rim (a), " + std::to_string(c.n_low_edge) +
                  " low edge (b), 0 other (pinned)",
              one.n_rim_cells_without_descent == n_r1 && count_set(stranded) == n_r1 &&
                  n_a == c.n_rim && n_b == c.n_low_edge && n_other == 0,
              std::to_string(count_set(stranded)) + ": " + std::to_string(n_a) + " / " +
                  std::to_string(n_b) + " / " + std::to_string(n_other));
        std::string err;
        try { (void)build_d8(one.resolved); }
        catch (const std::exception& e) { err = e.what(); }
        check(name + ": the single pass is refused by the D8 router (\"could not assign a receiver\")",
              err.find("could not assign a receiver") != std::string::npos, err);

        // The defaults: 4 rounds, then the final pass.
        const lsdtt::flat_resolution_result res = resolve_rounds(filled, c.m, 4, true);
        std::cout << "      " << name << ": " << rounds_string(res) << "\n";
        check(name + ": 4 rounds, per-round counts, final-pass cells and cells changed after"
                     " round 1 pinned",
              res.n_rounds == 4 && res.cells_without_descent_per_round == c.per_round &&
                  res.n_cells_final_pass == c.n_final_pass &&
                  res.n_cells_changed_after_round1 == c.n_changed_after_round1,
              rounds_string(res));
        // F4, F10, nothing lowered, unchanged-after-round-1 cells bitwise the
        // single pass and changed ones strictly higher, round-1 fields.
        check_loop_result(name, filled, res, one, c.m);

        // The CLI path: fill_pits on the raw crop dispatches to the same result.
        check(name + ": fill_pits(raw crop, 1e-4, option) is bitwise the resolver's output",
              same_raster_bits(lsdtt::fill_pits(dem, 1.0e-4f, c.m), res.resolved));

        const lsdtt::flat_resolution_result t1 = resolve_rounds(filled, c.m, 4, true, 1);
        const lsdtt::flat_resolution_result t4 = resolve_rounds(filled, c.m, 4, true, 4);
        check("F12 " + name + ": n_threads 1 vs 4 bitwise raster and every diagnostic",
              same_raster_bits(t1.resolved, t4.resolved) && same_diagnostics(t1, t4) &&
                  same_raster_bits(t1.resolved, res.resolved));

        if (c.m == k_grad)
        {
            // Summed over rounds; pinned on the first run (2026-10-10).
            check(name + ": capped 111, fallback 39, cells below min slope 1071 (pinned)",
                  res.n_flats_gradient_capped == 111 && res.n_flats_float_fallback == 39 &&
                      res.n_gradient_cells_below_min_slope == 1071,
                  rounds_string(res));
            check_gradient_recount(name, filled, res);
        }
    }

    // Control: the default fill (inline_gradient) routes the crop.
    check_routable("RT lakeland crop (inline_gradient control)", lsdtt::fill_pits(dem, 1.0e-4f));
}

}  // namespace

int main(int argc, char** argv)
{
    // Real-terrain mode (unit_flat_resolution_real_terrain): the committed
    // crop only, so the hermetic default run stays free of file input.
    if (argc == 3 && std::string(argv[1]) == "--real-terrain")
    {
        run_real_terrain_checks(argv[2]);
        std::cout << "\n" << g_n_checks << " checks, " << g_n_failed << " failed\n";
        std::cout << "RESULT: " << (g_n_failed == 0 && g_n_checks > 0 ? "PASS" : "FAIL") << "\n";
        return g_n_failed == 0 && g_n_checks > 0 ? 0 : 1;
    }
    if (argc != 1)
    {
        std::cerr << "usage: lsdtt-test-flat-resolution [--real-terrain <crop.tif>]\n";
        return 2;
    }

    std::cout << "=== F1: step_up_float32 vs looped std::nextafter ===\n";

    const float inf        = std::numeric_limits<float>::infinity();
    const float denorm_min = std::numeric_limits<float>::denorm_min();
    auto ulp_below = [](float x) { return std::nextafter(x, 0.0f); };

    // Named values: magnitudes around powers of two (where the ULP changes),
    // zeros of both signs, denormals, and the normal/denormal boundary.
    const std::vector<float> named = {
        1.0f, ulp_below(2.0f), ulp_below(4096.0f), 1024.0f,
        0.0f, -0.0f, denorm_min, -denorm_min, -3.0f * denorm_min,
        -1.0f, 8848.0f, FLT_MIN, -FLT_MIN, ulp_below(FLT_MIN),
        ulp_below(-1024.0f),            // -1024 + ulp (magnitude just below 1024)
        ulp_below(-1.0f), ulp_below(-2.0f), ulp_below(-4096.0f),
        -1024.0f, -2.0f, 100.0f, -50.0f, 4000.0f};

    // Fixed-seed random values in [-9000, 9000].
    std::mt19937 rng(20141009u);
    std::uniform_real_distribution<float> dist(-9000.0f, 9000.0f);
    std::vector<float> randoms(200);
    for (float& v : randoms) v = dist(rng);

    const std::vector<std::int32_t> small_ks = {0, 1, 2, 3, 1000};
    check_against_loop("named", named, small_ks);
    check_against_loop("random", randoms, small_ks);

    // k = 1<<20 costs ~1M nextafter calls per value, ~220M in all here.
    // MEASURED 2026-10-09: the whole driver ran in 0.76 s (8-core laptop),
    // so every value gets the large step.
    const std::vector<std::int32_t> big_k = {1 << 20};
    check_against_loop("named", named, big_k);
    check_against_loop("random", randoms, big_k);

    // The far end of the range: FLT_MAX, the infinities, and -FLT_MAX. The loop
    // saturates at +inf, as step_up_float32 is documented to.
    const std::vector<float> extremes = {FLT_MAX, ulp_below(FLT_MAX), -FLT_MAX,
                                         inf, -inf};
    check_against_loop("extremes", extremes, {0, 1, 2, 3, 1000});

    std::cout << "\n=== F1: named zero / denormal paths ===\n";

    check("F1 -denorm_min k=1 is -0.0 (bits 0x80000000)",
          bits_of(lsdtt::step_up_float32(-denorm_min, 1)) == 0x80000000u,
          hex_bits(lsdtt::step_up_float32(-denorm_min, 1)));
    check("F1 -denorm_min k=2 is +denorm_min",
          bits_of(lsdtt::step_up_float32(-denorm_min, 2)) == bits_of(denorm_min),
          hex_bits(lsdtt::step_up_float32(-denorm_min, 2)));
    check("F1 -0.0 k=1 is +denorm_min",
          bits_of(lsdtt::step_up_float32(-0.0f, 1)) == bits_of(denorm_min),
          hex_bits(lsdtt::step_up_float32(-0.0f, 1)));
    check("F1 +0.0 k=1 is +denorm_min",
          bits_of(lsdtt::step_up_float32(0.0f, 1)) == bits_of(denorm_min),
          hex_bits(lsdtt::step_up_float32(0.0f, 1)));
    check("F1 -0.0 k=0 keeps bits 0x80000000",
          bits_of(lsdtt::step_up_float32(-0.0f, 0)) == 0x80000000u,
          hex_bits(lsdtt::step_up_float32(-0.0f, 0)));
    {
        // Crossing zero: -3*denorm_min -> -2 -> -1 -> -0.0 -> +1 -> +2 denorm.
        const float z   = -3.0f * denorm_min;
        const float got = lsdtt::step_up_float32(z, 5);
        const float ref = looped_nextafter(z, 5);
        check("F1 -3*denorm_min k=5 crosses zero, matches loop (+2*denorm_min)",
              bits_of(got) == bits_of(ref) && bits_of(got) == 2u,
              "got " + hex_bits(got) + " want " + hex_bits(ref));
    }
    {
        // A wider crossing, from -1 to past +1: k = 2 * bits(1.0f) + 1.
        const std::int32_t k = 2 * static_cast<std::int32_t>(bits_of(1.0f)) + 1;
        const float got = lsdtt::step_up_float32(-1.0f, k);
        check("F1 -1.0 stepped by 2*bits(1.0)+1 is nextafter(1.0, +inf)",
              bits_of(got) == bits_of(std::nextafter(1.0f, inf)),
              "got " + hex_bits(got));
    }

    std::cout << "\n=== F1: documented overflow / NaN behaviour ===\n";

    check("F1 FLT_MAX k=1 is +inf",
          bits_of(lsdtt::step_up_float32(FLT_MAX, 1)) == bits_of(inf));
    check("F1 FLT_MAX k=1<<20 is +inf (saturates, no wrap)",
          bits_of(lsdtt::step_up_float32(FLT_MAX, 1 << 20)) == bits_of(inf));
    check("F1 +inf k=INT32_MAX is +inf",
          bits_of(lsdtt::step_up_float32(inf, std::numeric_limits<std::int32_t>::max()))
              == bits_of(inf));
    check("F1 -inf k=1 is -FLT_MAX",
          bits_of(lsdtt::step_up_float32(-inf, 1)) == bits_of(-FLT_MAX));
    {
        // -FLT_MAX key is -0x7F7FFFFF; + INT32_MAX (0x7FFFFFFF) = 0x00800000,
        // i.e. FLT_MIN.
        const float got = lsdtt::step_up_float32(
            -FLT_MAX, std::numeric_limits<std::int32_t>::max());
        check("F1 -FLT_MAX k=INT32_MAX is FLT_MIN (no int32 overflow)",
              bits_of(got) == bits_of(FLT_MIN), "got " + hex_bits(got));
    }
    {
        const float qnan = std::numeric_limits<float>::quiet_NaN();
        const float snan_payload = float_of(0x7FC01234u);
        const float neg_nan      = float_of(0xFFC00001u);
        check("F1 quiet NaN k=1 unchanged bits",
              bits_of(lsdtt::step_up_float32(qnan, 1)) == bits_of(qnan));
        check("F1 NaN with payload k=1000 unchanged bits",
              bits_of(lsdtt::step_up_float32(snan_payload, 1000))
                  == bits_of(snan_payload));
        check("F1 negative NaN k=1 unchanged bits",
              bits_of(lsdtt::step_up_float32(neg_nan, 1)) == bits_of(neg_nan));
    }

    run_f2_checks();
    run_f3_checks();
    run_f11a_checks();
    run_f17_checks();

    run_resolver_richdem_checks();
    run_f5_checks();
    run_f8_checks();
    run_f9_checks();
    run_fractal_resolver_checks();
    run_f13_checks();
    run_f17_resolver_checks();
    run_f18_and_api_checks();

    run_f6_checks();
    run_f7_checks();
    run_f19_checks();
    run_f20_checks();
    run_gradient_rerun_checks();

    run_f14_checks();
    run_barnes_dispatch_checks();
    run_f11b_checks();
    run_parse_and_parameter_checks();

    run_f15_checks();

    run_f29_checks();
    run_f21_f22_checks();
    run_f23_checks();
    run_f25_checks();
    run_f26_checks();
    run_f27_and_options_checks();

    std::cout << "\n" << g_n_checks << " checks, " << g_n_failed << " failed\n";
    std::cout << "RESULT: " << (g_n_failed == 0 ? "PASS" : "FAIL") << "\n";
    return g_n_failed == 0 ? 0 : 1;
}
