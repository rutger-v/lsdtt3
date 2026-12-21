// =============================================================================
// lsdtt_holder_exponent_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Pointwise Hölder exponent (oscillation and second-difference estimators).
// See the header.
// =============================================================================

#include "lsdtt_holder_exponent_cpu.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#include "../utils/lsdtt_nested_extrema.hpp"
#include "../utils/lsdtt_regression.hpp"
#include "../utils/lsdtt_thread_utils.hpp"

namespace lsdtt
{

namespace
{

using holder_clock = std::chrono::steady_clock;

double seconds_since(holder_clock::time_point t0)
{
    return std::chrono::duration<double>(holder_clock::now() - t0).count();
}

// Releases a vector's storage (clear() keeps the capacity).
template <typename T>
void release(std::vector<T>& v)
{
    std::vector<T>().swap(v);
}

// -----------------------------------------------------------------------------
// force_distinct_window_radii
//
// The forcing rule shared by holder_window_radii and
// holder_window_radii_from_metres: rounded radii are forced strictly
// increasing (delta_k = max(delta_k, delta_{k-1} + 1)), the last is pinned to
// max_radius, and earlier ones are lowered if forcing pushed them up to or
// past it. The caller guarantees radii.size() <= max_radius - radii[0] + 1,
// so the result stays >= radii[0].
// -----------------------------------------------------------------------------
void force_distinct_window_radii(std::vector<int>& radii, int max_radius)
{
    const int n = static_cast<int>(radii.size());
    for (int k = 1; k < n; ++k)
        radii[k] = std::max(radii[k], radii[k - 1] + 1);
    radii.back() = max_radius;
    for (int k = n - 2; k >= 0; --k)
        radii[k] = std::min(radii[k], radii[k + 1] - 1);
}

// The n_window_scales range check, with the message the failure tests pin.
void check_holder_n_window_scales(int n_scales)
{
    if (n_scales < 2 || n_scales > 16)
        throw std::invalid_argument(
            "holder_n_window_scales must be between 2 and 16 (got " +
            std::to_string(n_scales) + ")");
}

// A number for an error message: shortest round-trip text (30, 0.5, 1e-05).
std::string message_number(double v)
{
    std::ostringstream os;
    os << std::setprecision(10) << v;
    return os.str();
}

int count_bits(std::uint16_t m)
{
    int n = 0;
    for (; m != 0; m = static_cast<std::uint16_t>(m & (m - 1))) ++n;
    return n;
}

// -----------------------------------------------------------------------------
// compute_second_difference_sums
//
// The second-difference estimator's accumulation (see the header): for each
// requested radius, D = max(|D2_row|, |D2_col|, |D2_diag1| / 2, |D2_diag2| / 2),
// and where the scale is available and D > floor, log D enters S1, S2 (S3) and
// the usable mask exactly as log O does in the oscillation estimator. Fills nd
// with the input nodata byte (1 = nodata) and diag.n_input_valid_cells,
// chain_radii_pixels, scale_seconds and setup_seconds.
// -----------------------------------------------------------------------------
void compute_second_difference_sums(const std::vector<float>&        z,
                                    const std::vector<std::uint8_t>& mask,
                                    const lsdtt_raster_meta&         meta,
                                    int n_rows, int n_cols,
                                    const std::vector<int>&          radii,
                                    const std::vector<double>&       xc,
                                    const nested_extrema_wrap&       wrap,
                                    double o_floor, bool want_r2, int threads,
                                    holder_clock::time_point         t_start,
                                    std::vector<std::uint8_t>&       nd,
                                    std::vector<float>&              s1,
                                    std::vector<float>&              s2,
                                    std::vector<float>&              s3,
                                    std::vector<std::uint16_t>&      usable,
                                    std::vector<std::uint8_t>&       n_avail,
                                    lsdtt_holder_exponent_diagnostics& diag)
{
    const std::size_t n_cells =
        static_cast<std::size_t>(n_rows) * static_cast<std::size_t>(n_cols);
    const int K = static_cast<int>(radii.size());

    nd.resize(n_cells);
    std::int64_t n_valid = 0;
    #pragma omp parallel for schedule(static) num_threads(threads) reduction(+:n_valid)
    for (int r = 0; r < n_rows; ++r)
    {
        const std::size_t row0 = static_cast<std::size_t>(r) * n_cols;
        for (int c = 0; c < n_cols; ++c)
        {
            const std::size_t i = row0 + c;
            const float v = z[i];
            const bool ok = (mask.empty() || mask[i] != 0) &&
                            std::isfinite(v) && !meta.is_nodata(v);
            nd[i] = ok ? 0 : 1;
            if (ok) ++n_valid;
        }
    }
    diag.n_input_valid_cells = n_valid;
    const bool any_nodata = n_valid != static_cast<std::int64_t>(n_cells);

    s1.assign(n_cells, 0.0f);
    s2.assign(n_cells, 0.0f);
    if (want_r2) s3.assign(n_cells, 0.0f);
    usable.assign(n_cells, 0);

    diag.setup_seconds = seconds_since(t_start);

    holder_clock::time_point t_scale = holder_clock::now();
    for (int k = 0; k < K; ++k)
    {
        const int d = radii[k];
        diag.chain_radii_pixels.push_back(d);
        const double xk = xc[k];
        const std::uint16_t bit = static_cast<std::uint16_t>(1u << k);

        // Cells whose 8 points stay inside the non-periodic edges (the
        // oscillation window's rule); periodic axes wrap modulo n (d may
        // exceed n).
        const int c0 = wrap.periodic_cols ? 0 : d;
        const int c1 = wrap.periodic_cols ? n_cols : n_cols - d;
        const int dr = d % n_rows;
        const int dc = d % n_cols;

        #pragma omp parallel for schedule(static) num_threads(threads)
        for (int r = 0; r < n_rows; ++r)
        {
            if (!wrap.periodic_rows && (r < d || r > n_rows - 1 - d)) continue;
            int rp = r + dr;
            int rm = r - dr;
            if (rp >= n_rows) rp -= n_rows;
            if (rm < 0)       rm += n_rows;
            const std::size_t row0 = static_cast<std::size_t>(r)  * n_cols;
            const std::size_t rowp = static_cast<std::size_t>(rp) * n_cols;
            const std::size_t rowm = static_cast<std::size_t>(rm) * n_cols;
            for (int c = c0; c < c1; ++c)
            {
                int cp = c + dc;
                int cm = c - dc;
                if (cp >= n_cols) cp -= n_cols;
                if (cm < 0)       cm += n_cols;
                const std::size_t i = row0 + c;
                // Points: row direction (0, +-d), column direction (+-d, 0),
                // diagonal (1,1) and (1,-1).
                const std::size_t i_ep = row0 + cp, i_em = row0 + cm;
                const std::size_t i_sp = rowp + c,  i_sm = rowm + c;
                const std::size_t i_d1p = rowp + cp, i_d1m = rowm + cm;
                const std::size_t i_d2p = rowp + cm, i_d2m = rowm + cp;
                if (any_nodata &&
                    (nd[i] | nd[i_ep] | nd[i_em] | nd[i_sp] | nd[i_sm] |
                     nd[i_d1p] | nd[i_d1m] | nd[i_d2p] | nd[i_d2m]) != 0)
                    continue;
                ++n_avail[i];

                // (z+ - z0) + (z- - z0): exact in double for float inputs.
                const double z0 = z[i];
                const double d_row = (static_cast<double>(z[i_ep]) - z0) +
                                     (static_cast<double>(z[i_em]) - z0);
                const double d_col = (static_cast<double>(z[i_sp]) - z0) +
                                     (static_cast<double>(z[i_sm]) - z0);
                const double d_d1  = (static_cast<double>(z[i_d1p]) - z0) +
                                     (static_cast<double>(z[i_d1m]) - z0);
                const double d_d2  = (static_cast<double>(z[i_d2p]) - z0) +
                                     (static_cast<double>(z[i_d2m]) - z0);
                const double dd = std::max(std::max(std::fabs(d_row), std::fabs(d_col)),
                                           std::max(0.5 * std::fabs(d_d1),
                                                    0.5 * std::fabs(d_d2)));
                if (!(dd > o_floor)) continue;
                const double lg = std::log(dd);
                s1[i] = static_cast<float>(s1[i] + lg);
                s2[i] = static_cast<float>(s2[i] + xk * lg);
                if (want_r2) s3[i] = static_cast<float>(s3[i] + lg * lg);
                usable[i] = static_cast<std::uint16_t>(usable[i] | bit);
            }
        }

        diag.scale_seconds[k] = seconds_since(t_scale);
        t_scale = holder_clock::now();
    }
}

} // namespace

// -----------------------------------------------------------------------------
// holder_window_radii
// -----------------------------------------------------------------------------
std::vector<int> holder_window_radii(int min_radius_pixels,
                                     int max_radius_pixels,
                                     int n_scales)
{
    if (min_radius_pixels < 1)
        throw std::invalid_argument(
            "holder_min_window_radius_pixels must be >= 1 (got " +
            std::to_string(min_radius_pixels) + ")");
    check_holder_n_window_scales(n_scales);
    if (max_radius_pixels < min_radius_pixels ||
        static_cast<long long>(max_radius_pixels) - min_radius_pixels + 1 < n_scales)
        throw std::invalid_argument(
            "holder_max_window_radius_pixels (" + std::to_string(max_radius_pixels) +
            ") must exceed holder_min_window_radius_pixels (" +
            std::to_string(min_radius_pixels) + ") by at least "
            "holder_n_window_scales - 1 (" + std::to_string(n_scales - 1) +
            "), so that every scale is a distinct integer radius");

    const double ratio = std::pow(static_cast<double>(max_radius_pixels) /
                                  static_cast<double>(min_radius_pixels),
                                  1.0 / static_cast<double>(n_scales - 1));
    std::vector<int> radii(static_cast<std::size_t>(n_scales));
    for (int k = 0; k < n_scales; ++k)
        radii[k] = static_cast<int>(std::lround(
            static_cast<double>(min_radius_pixels) * std::pow(ratio, k)));
    // Possible because n_scales <= max - min + 1.
    force_distinct_window_radii(radii, max_radius_pixels);
    return radii;
}

// -----------------------------------------------------------------------------
// validate_holder_window_radius_metres_options
// -----------------------------------------------------------------------------
bool validate_holder_window_radius_metres_options(int    min_radius_pixels,
                                                  int    max_radius_pixels,
                                                  int    n_scales,
                                                  double min_radius_metres,
                                                  double max_radius_metres)
{
    // 0 = unset; anything else (negative, NaN) counts as set and is then
    // refused below, as for the spectral-slope band.
    const bool min_set = (min_radius_metres != 0.0);
    const bool max_set = (max_radius_metres != 0.0);
    if (!min_set && !max_set) return false;
    if (min_set != max_set)
        throw std::invalid_argument(
            "holder_min_window_radius_metres and holder_max_window_radius_metres "
            "must be set together: both > 0 for radii in metres, or both 0 (unset) "
            "to use the pixel radii (got " + message_number(min_radius_metres) +
            " and " + message_number(max_radius_metres) + ")");
    if (!std::isfinite(min_radius_metres) || !std::isfinite(max_radius_metres) ||
        min_radius_metres <= 0.0 || max_radius_metres <= 0.0)
        throw std::invalid_argument(
            "holder_min_window_radius_metres and holder_max_window_radius_metres "
            "must be finite and > 0 (got " + message_number(min_radius_metres) +
            " and " + message_number(max_radius_metres) + ")");
    if (min_radius_metres >= max_radius_metres)
        throw std::invalid_argument(
            "holder_min_window_radius_metres (" + message_number(min_radius_metres) +
            ") must be less than holder_max_window_radius_metres (" +
            message_number(max_radius_metres) + ")");
    const lsdtt_holder_exponent_options defaults;
    if (min_radius_pixels != defaults.min_window_radius_pixels ||
        max_radius_pixels != defaults.max_window_radius_pixels)
        throw std::invalid_argument(
            "holder_min_window_radius_pixels and holder_max_window_radius_pixels "
            "must stay at their defaults (" +
            std::to_string(defaults.min_window_radius_pixels) + " and " +
            std::to_string(defaults.max_window_radius_pixels) +
            ") when holder_min_window_radius_metres and "
            "holder_max_window_radius_metres are set (got " +
            std::to_string(min_radius_pixels) + " and " +
            std::to_string(max_radius_pixels) + ")");
    check_holder_n_window_scales(n_scales);
    return true;
}

// -----------------------------------------------------------------------------
// holder_window_radii_from_metres
// -----------------------------------------------------------------------------
std::vector<int> holder_window_radii_from_metres(double min_radius_metres,
                                                 double max_radius_metres,
                                                 int    n_scales,
                                                 double cell_size)
{
    // The pixel options are not involved here: pass their defaults.
    const lsdtt_holder_exponent_options defaults;
    if (!validate_holder_window_radius_metres_options(
            defaults.min_window_radius_pixels, defaults.max_window_radius_pixels,
            n_scales, min_radius_metres, max_radius_metres))
        throw std::invalid_argument(
            "holder_min_window_radius_metres and holder_max_window_radius_metres "
            "are not set (both 0)");
    if (!std::isfinite(cell_size) || cell_size <= 0.0)
        throw std::invalid_argument(
            "holder window radii in metres need a cell size that is finite and > 0 "
            "(got " + message_number(cell_size) + ")");

    // Radii far beyond any raster would overflow int; refuse them.
    const double max_pixels = max_radius_metres / cell_size;
    if (!(max_pixels < 1.0e9))
        throw std::invalid_argument(
            "holder_max_window_radius_metres (" + message_number(max_radius_metres) +
            ") is more than 1e9 pixels at cell size " + message_number(cell_size) + " m");

    const long long min_px = std::llround(min_radius_metres / cell_size);
    const long long max_px = std::llround(max_pixels);
    if (min_px < 1 || static_cast<long long>(n_scales) > max_px - min_px + 1)
        throw std::invalid_argument(
            "holder_min_window_radius_metres and holder_max_window_radius_metres (" +
            message_number(min_radius_metres) + " to " +
            message_number(max_radius_metres) + " m): at cell size " +
            message_number(cell_size) + " m the radii round to " +
            std::to_string(min_px) + " to " + std::to_string(max_px) + " pixels, " +
            (min_px < 1
                 ? std::string("but the smallest radius must be at least 1 pixel")
                 : "too few for holder_n_window_scales (" + std::to_string(n_scales) +
                       ") distinct radii"));

    const double ratio = std::pow(max_radius_metres / min_radius_metres,
                                  1.0 / static_cast<double>(n_scales - 1));
    std::vector<int> radii(static_cast<std::size_t>(n_scales));
    for (int k = 0; k < n_scales; ++k)
        radii[k] = static_cast<int>(std::lround(
            min_radius_metres * std::pow(ratio, k) / cell_size));
    force_distinct_window_radii(radii, static_cast<int>(max_px));
    return radii;
}

// -----------------------------------------------------------------------------
// holder_cell_size_metres
// -----------------------------------------------------------------------------
double holder_cell_size_metres(const lsdtt_raster_meta& meta)
{
    const double dx = std::fabs(meta.cell_size);
    const double dy = std::fabs(meta.pixel_height());
    if (!std::isfinite(dx) || dx <= 0.0)
        throw std::invalid_argument(
            "holder window radii in metres need a cell size that is finite and > 0 "
            "(got " + message_number(dx) + ")");
    if (!std::isfinite(dy) || std::fabs(dx - dy) > 1.0e-4 * dx)
        throw std::invalid_argument(
            "holder window radii in metres need square pixels: the DEM's cell size "
            "is " + message_number(dx) + " m in x and " + message_number(dy) +
            " m in y, which differ by more than 1e-4 relative");
    return dx;
}

// -----------------------------------------------------------------------------
// holder_estimator_from_name / holder_estimator_name
// -----------------------------------------------------------------------------
lsdtt_holder_exponent_options::estimator holder_estimator_from_name(
    const std::string& name)
{
    if (name == "oscillation")
        return lsdtt_holder_exponent_options::estimator::oscillation;
    if (name == "second_difference")
        return lsdtt_holder_exponent_options::estimator::second_difference;
    throw std::invalid_argument(
        "holder_estimator_algorithm_choice must be one of: oscillation, "
        "second_difference (got \"" + name + "\")");
}

std::string holder_estimator_name(lsdtt_holder_exponent_options::estimator e)
{
    switch (e)
    {
        case lsdtt_holder_exponent_options::estimator::oscillation:
            return "oscillation";
        case lsdtt_holder_exponent_options::estimator::second_difference:
            return "second_difference";
    }
    throw std::invalid_argument("holder_estimator_algorithm_choice: unknown estimator");
}

// -----------------------------------------------------------------------------
// validate_holder_exponent_options
// -----------------------------------------------------------------------------
std::vector<int> validate_holder_exponent_options(
    const lsdtt_holder_exponent_options& opts)
{
    (void)holder_estimator_name(opts.estimator_choice);
    std::vector<int> radii;
    if (opts.window_radii_pixels.empty())
    {
        radii = holder_window_radii(opts.min_window_radius_pixels,
                                    opts.max_window_radius_pixels,
                                    opts.n_window_scales);
    }
    else
    {
        // Explicit radii (e.g. converted from metres): used as given.
        check_holder_n_window_scales(opts.n_window_scales);
        radii = opts.window_radii_pixels;
        if (static_cast<int>(radii.size()) != opts.n_window_scales)
            throw std::invalid_argument(
                "holder window radii: " + std::to_string(radii.size()) +
                " radii given for holder_n_window_scales (" +
                std::to_string(opts.n_window_scales) + ")");
        for (std::size_t k = 0; k < radii.size(); ++k)
        {
            if (radii[k] < 1)
                throw std::invalid_argument(
                    "holder window radii must be >= 1 pixel (got " +
                    std::to_string(radii[k]) + ")");
            if (k > 0 && radii[k] <= radii[k - 1])
                throw std::invalid_argument(
                    "holder window radii must be strictly increasing (got " +
                    std::to_string(radii[k - 1]) + " then " +
                    std::to_string(radii[k]) + ")");
        }
    }
    if (opts.min_valid_scales < 3 || opts.min_valid_scales > opts.n_window_scales)
        throw std::invalid_argument(
            "holder_min_valid_scales must be between 3 and holder_n_window_scales (" +
            std::to_string(opts.n_window_scales) + "), got " +
            std::to_string(opts.min_valid_scales));
    if (!std::isfinite(opts.min_oscillation_metres) || opts.min_oscillation_metres < 0.0)
        throw std::invalid_argument(
            "holder_min_oscillation_metres must be finite and >= 0");
    (void)nested_extrema_wrap_from_boundary_conditions(opts.boundary_conditions);
    return radii;
}

// -----------------------------------------------------------------------------
// compute_holder_exponent
// -----------------------------------------------------------------------------
lsdtt_holder_exponent_result compute_holder_exponent(
    const lsdtt_raster_cpu&              dem,
    const lsdtt_holder_exponent_options& opts)
{
    const holder_clock::time_point t_start = holder_clock::now();

    const std::vector<int> radii = validate_holder_exponent_options(opts);
    const nested_extrema_wrap wrap =
        nested_extrema_wrap_from_boundary_conditions(opts.boundary_conditions);

    const lsdtt_raster_meta& meta = dem.get_meta();
    const int n_rows = dem.n_rows();
    const int n_cols = dem.n_cols();
    if (n_rows < 1 || n_cols < 1)
        throw std::invalid_argument("compute_holder_exponent: empty raster");
    const std::size_t n_cells =
        static_cast<std::size_t>(n_rows) * static_cast<std::size_t>(n_cols);
    const std::vector<float>&        z    = dem.get_data();
    const std::vector<std::uint8_t>& mask = dem.get_mask();
    if (z.size() != n_cells || (!mask.empty() && mask.size() != n_cells))
        throw std::invalid_argument(
            "compute_holder_exponent: raster data or mask size does not match its shape");

    const int threads = resolve_thread_count(opts.n_threads);
    (void)threads;
    const int K = static_cast<int>(radii.size());
    const bool want_r2 = opts.compute_fit_r2;
    const double o_floor = opts.min_oscillation_metres;

    lsdtt_holder_exponent_result result;
    lsdtt_holder_exponent_diagnostics& diag = result.diagnostics;
    diag.radii_pixels = radii;
    diag.scale_seconds.assign(static_cast<std::size_t>(K), 0.0);

    // --- Abscissae x_k = log delta_k, centred on their mean over all K scales.
    std::vector<double> x(static_cast<std::size_t>(K));
    for (int k = 0; k < K; ++k) x[k] = std::log(static_cast<double>(radii[k]));
    const lsdtt_linear_regression_result xr = compute_linear_regression(x, x);
    std::vector<double> xc(static_cast<std::size_t>(K));
    for (int k = 0; k < K; ++k) xc[k] = x[k] - xr.x_mean;
    const double sxx_full = xr.sxx;              // sum (x_k - xbar)^2
    const double inv_sxx_full = 1.0 / sxx_full;  // alpha = S2 / Sxx on full masks

    const bool second_difference =
        opts.estimator_choice == lsdtt_holder_exponent_options::estimator::second_difference;

    // Number of geometrically available scales per cell (no edge, no nodata;
    // the floor not applied), for the below-floor bookkeeping only.
    std::vector<std::uint8_t> n_avail(n_cells, 0);

    // Fit sums and the usable-scale mask, filled by either estimator.
    std::vector<float>         s1;                  // sum log O (or log D)
    std::vector<float>         s2;                  // sum (x - xbar) log O
    std::vector<float>         s3;                  // sum (log O)^2, r^2 only
    std::vector<std::uint16_t> usable;
    // Oscillation: the dilated "window contains nodata" byte. Second
    // difference: the input nodata byte. Either way the output mask in the fit.
    std::vector<std::uint8_t>  nd;

    if (!second_difference)
    {
        // --- Working fields. Nodata enters the max as -inf and the min as +inf, and
        // as 1 in the byte field dilated to "window contains nodata".
        std::vector<float>        hi(n_cells);
        std::vector<float>        lo(n_cells);
        std::vector<float>        scratch;
        nd.resize(n_cells);
        std::vector<std::uint8_t> nd_scratch;
        std::int64_t n_valid = 0;

        #pragma omp parallel for schedule(static) num_threads(threads) reduction(+:n_valid)
        for (int r = 0; r < n_rows; ++r)
        {
            const std::size_t row0 = static_cast<std::size_t>(r) * n_cols;
            for (int c = 0; c < n_cols; ++c)
            {
                const std::size_t i = row0 + c;
                const float v = z[i];
                const bool ok = (mask.empty() || mask[i] != 0) &&
                                std::isfinite(v) && !meta.is_nodata(v);
                hi[i] = ok ? v : -std::numeric_limits<float>::infinity();
                lo[i] = ok ? v :  std::numeric_limits<float>::infinity();
                nd[i] = ok ? 0 : 1;
                if (ok) ++n_valid;
            }
        }
        diag.n_input_valid_cells = n_valid;
        const bool any_nodata = n_valid != static_cast<std::int64_t>(n_cells);

        s1.assign(n_cells, 0.0f);
        s2.assign(n_cells, 0.0f);
        if (want_r2) s3.assign(n_cells, 0.0f);
        usable.assign(n_cells, 0);

        diag.setup_seconds = seconds_since(t_start);

        // --- Scales: dilate, then accumulate each requested scale.
        holder_clock::time_point t_scale = holder_clock::now();
        for (const nested_extrema_step& s : plan_nested_extrema_steps(radii))
        {
            nested_max_step(hi, scratch, n_rows, n_cols, s.from_radius, s.to_radius,
                            wrap, threads);
            nested_min_step(lo, scratch, n_rows, n_cols, s.from_radius, s.to_radius,
                            wrap, threads);
            if (any_nodata)
                nested_or_step(nd, nd_scratch, n_rows, n_cols, s.from_radius,
                               s.to_radius, wrap, threads);
            diag.chain_radii_pixels.push_back(s.to_radius);
            if (s.requested_index < 0) continue;

            const int k = s.requested_index;
            const int d = s.to_radius;
            const double xk = xc[k];
            const std::uint16_t bit = static_cast<std::uint16_t>(1u << k);

            // Columns whose window stays inside a non-periodic E/W edge.
            const int c0 = wrap.periodic_cols ? 0 : d;
            const int c1 = wrap.periodic_cols ? n_cols : n_cols - d;

            #pragma omp parallel for schedule(static) num_threads(threads)
            for (int r = 0; r < n_rows; ++r)
            {
                if (!wrap.periodic_rows && (r < d || r > n_rows - 1 - d)) continue;
                const std::size_t row0 = static_cast<std::size_t>(r) * n_cols;
                for (int c = c0; c < c1; ++c)
                {
                    const std::size_t i = row0 + c;
                    if (any_nodata && nd[i] != 0) continue;
                    ++n_avail[i];
                    const double o = static_cast<double>(hi[i]) - static_cast<double>(lo[i]);
                    if (!(o > o_floor)) continue;
                    const double lg = std::log(o);
                    s1[i] = static_cast<float>(s1[i] + lg);
                    s2[i] = static_cast<float>(s2[i] + xk * lg);
                    if (want_r2) s3[i] = static_cast<float>(s3[i] + lg * lg);
                    usable[i] = static_cast<std::uint16_t>(usable[i] | bit);
                }
            }

            diag.scale_seconds[k] = seconds_since(t_scale);
            t_scale = holder_clock::now();
        }

        release(hi);
        release(lo);
        release(scratch);
        release(nd_scratch);
    }
    else
    {
        compute_second_difference_sums(z, mask, meta, n_rows, n_cols, radii, xc,
                                       wrap, o_floor, want_r2, threads, t_start,
                                       nd, s1, s2, s3, usable, n_avail, diag);
    }

    // --- Fit. alpha is written over s1, r^2 over s3, the output mask over nd.
    const holder_clock::time_point t_fit = holder_clock::now();
    const std::uint16_t full_mask = static_cast<std::uint16_t>((1u << K) - 1u);
    const int min_valid = opts.min_valid_scales;
    const bool force_general = opts.force_general_fit_path;
    const float nodata_out = static_cast<float>(meta.no_data_value);
    std::int64_t n_alpha = 0;
    std::int64_t n_full  = 0;
    std::int64_t n_below = 0;

    // The below-floor raster: 1 below the floor, 0 at other data cells, nodata
    // where the DEM is.
    const bool want_below = opts.compute_below_floor_mask;
    std::vector<float>        below;
    std::vector<std::uint8_t> below_mask;
    if (want_below)
    {
        below.assign(n_cells, 0.0f);
        below_mask.assign(n_cells, 1);
    }

    #pragma omp parallel for schedule(static) num_threads(threads) reduction(+:n_alpha, n_full, n_below)
    for (int r = 0; r < n_rows; ++r)
    {
        const std::size_t row0 = static_cast<std::size_t>(r) * n_cols;
        for (int c = 0; c < n_cols; ++c)
        {
            const std::size_t i = row0 + c;
            const std::uint16_t m = usable[i];
            const int n = count_bits(m);
            // Only data cells ever have an available scale.
            const bool below_floor = n < min_valid && n_avail[i] >= min_valid;
            if (below_floor) ++n_below;
            if (want_below)
            {
                const float v = z[i];
                if ((mask.empty() || mask[i] != 0) && std::isfinite(v) && !meta.is_nodata(v))
                {
                    below[i] = below_floor ? 1.0f : 0.0f;
                }
                else
                {
                    below[i] = nodata_out;
                    below_mask[i] = 0;
                }
            }
            if (n < min_valid)
            {
                s1[i] = nodata_out;
                if (want_r2) s3[i] = nodata_out;
                nd[i] = 0;
                continue;
            }

            const double S1 = s1[i];
            const double S2 = s2[i];
            double sx  = 0.0;        // sum x' over usable scales (x' = x - xbar)
            double sxx = sxx_full;   // sum x'^2 over usable scales
            double alpha;
            if (m == full_mask) ++n_full;
            if (m == full_mask && !force_general)
            {
                alpha = S2 * inv_sxx_full;
            }
            else
            {
                sxx = 0.0;
                for (int k = 0; k < K; ++k)
                {
                    if (m & (1u << k))
                    {
                        sx  += xc[k];
                        sxx += xc[k] * xc[k];
                    }
                }
                const double dn = static_cast<double>(n);
                alpha = (dn * S2 - sx * S1) / (dn * sxx - sx * sx);
            }
            s1[i] = static_cast<float>(alpha);
            nd[i] = 1;
            ++n_alpha;

            if (want_r2)
            {
                const double dn   = static_cast<double>(n);
                const double sxy  = S2 - sx * S1 / dn;
                const double sxxc = sxx - sx * sx / dn;
                const double S3   = static_cast<double>(s3[i]);
                const double syy  = S3 - S1 * S1 / dn;

                // syy below the rounding bound of the float sums is zero: every
                // log O is equal (a step, alpha = 0), an exact fit, r^2 = 1.
                // Bound, with u = 2^-24 (float unit roundoff) and L_k = log O_k:
                // each of the n float additions rounds the partial sum, so
                //   |dS3| <= n u S3                    (S3 = sum L^2 >= 0)
                //   |dS1| <= n u sum|L|
                // and the error of S1^2/n is about 2 |S1| |dS1| / n
                //   <= 2 u |S1| sum|L| <= 2 u (sum|L|)^2 <= 2 n u S3
                // (Cauchy-Schwarz: (sum|L|)^2 <= n S3). In total
                // |d syy| <= 3 n u S3; c = 4 leaves a margin for second-order
                // terms. Below it syy is indistinguishable from zero.
                const double syy_noise = 4.0 * dn * 0x1.0p-24 * S3;
                double r2 = 1.0;
                if (syy > syy_noise && sxxc > 0.0)
                    r2 = (sxy * sxy) / (sxxc * syy);
                if (!(r2 >= 0.0)) r2 = 0.0;   // also catches NaN
                if (r2 > 1.0)     r2 = 1.0;
                s3[i] = static_cast<float>(r2);
            }
        }
    }
    diag.n_alpha_cells       = n_alpha;
    diag.n_full_mask_cells   = n_full;
    diag.n_below_floor_cells = n_below;
    release(s2);
    release(n_avail);
    if (want_below)
        result.below_floor_mask =
            lsdtt_raster_cpu(std::move(below), std::move(below_mask), meta);

    if (want_r2)
    {
        std::vector<std::uint8_t> r2_mask(nd);
        result.fit_r2 = lsdtt_raster_cpu(std::move(s3), std::move(r2_mask), meta);
    }
    result.holder_exponent = lsdtt_raster_cpu(std::move(s1), std::move(nd), meta);
    if (opts.return_usable_scale_mask)
        result.usable_scale_mask = std::move(usable);

    diag.fit_seconds   = seconds_since(t_fit);
    diag.total_seconds = seconds_since(t_start);
    return result;
}

} // namespace lsdtt
