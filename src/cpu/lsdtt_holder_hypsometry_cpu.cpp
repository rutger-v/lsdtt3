// =============================================================================
// lsdtt_holder_hypsometry_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Hölder-conditioned hypsometry. See the header.
// =============================================================================

#include "lsdtt_holder_hypsometry_cpu.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#include "../utils/lsdtt_histogram.hpp"
#include "../utils/lsdtt_regression.hpp"
#include "../utils/lsdtt_statistics.hpp"
#include "../utils/lsdtt_thread_utils.hpp"

namespace lsdtt
{

namespace
{

using hyps_clock = std::chrono::steady_clock;

double seconds_since(hyps_clock::time_point t0)
{
    return std::chrono::duration<double>(hyps_clock::now() - t0).count();
}

// Releases a vector's storage (clear() keeps the capacity).
template <typename T>
void release(std::vector<T>& v)
{
    std::vector<T>().swap(v);
}

// Normalisation bounds of v (lower, upper) under the chosen normalisation.
std::pair<double, double> normalisation_bounds(
    const std::vector<double>& v, const lsdtt_holder_hypsometry_options& opts)
{
    if (opts.normalisation_choice ==
        lsdtt_holder_hypsometry_options::normalisation::min_max)
    {
        const auto mm = std::minmax_element(v.begin(), v.end());
        return {*mm.first, *mm.second};
    }
    const std::vector<double> p =
        compute_percentiles(v, {opts.min_percentile, opts.max_percentile});
    return {p[0], p[1]};
}

// v <- clamp((v - lo) / (hi - lo), 0, 1), in place.
void normalise_in_place(std::vector<double>& v, double lo, double hi, int threads)
{
    const double inv = 1.0 / (hi - lo);
    const std::ptrdiff_t n = static_cast<std::ptrdiff_t>(v.size());
    #pragma omp parallel for schedule(static) num_threads(threads)
    for (std::ptrdiff_t i = 0; i < n; ++i)
    {
        double s = (v[i] - lo) * inv;
        if (s < 0.0) s = 0.0;
        if (s > 1.0) s = 1.0;
        v[i] = s;
    }
}

// Serial mean in index order.
double ordered_mean(const std::vector<double>& v)
{
    double s = 0.0;
    for (const double x : v) s += x;
    return s / static_cast<double>(v.size());
}

// One profile: bands of `banding`, mean of `other` per band, and its summary.
void build_profile(const std::vector<double>& banding,
                   const std::vector<double>& other,
                   std::size_t n_bands, double integral, bool keep_bands,
                   int threads, lsdtt_holder_hypsometry_profile& prof)
{
    lsdtt_equal_count_bands bands = compute_equal_count_bands(banding, n_bands);

    std::vector<double> means(n_bands);
    const std::ptrdiff_t nb = static_cast<std::ptrdiff_t>(n_bands);
    // Each band summed serially in sorted order into its own slot: identical
    // for any thread count.
    #pragma omp parallel for schedule(dynamic, 4) num_threads(threads)
    for (std::ptrdiff_t b = 0; b < nb; ++b)
    {
        const std::size_t s = bands.band_start[static_cast<std::size_t>(b)];
        const std::size_t e = bands.band_start[static_cast<std::size_t>(b) + 1];
        double sum = 0.0;
        for (std::size_t k = s; k < e; ++k) sum += other[bands.order[k]];
        means[static_cast<std::size_t>(b)] = sum / static_cast<double>(e - s);
    }
    release(bands.order);

    std::vector<double> residuals(n_bands);
    int n_single = 0;
    for (std::size_t b = 0; b < n_bands; ++b)
    {
        residuals[b] = means[b] - integral;
        n_single += bands.band_single_value[b] ? 1 : 0;
    }
    const lsdtt_moment_stats ms = compute_moment_stats(residuals);
    prof.residual_sd              = ms.stddev_population;
    prof.residual_skewness        = ms.skewness;
    prof.residual_excess_kurtosis = ms.excess_kurtosis;
    prof.n_single_value_bands     = n_single;

    const lsdtt_linear_regression_result fit =
        compute_linear_regression(bands.band_median, means);
    if (fit.has_finite_slope)
    {
        prof.theta           = fit.slope;
        prof.theta_intercept = fit.intercept;
    }

    if (keep_bands)
    {
        prof.band_median = std::move(bands.band_median);
        prof.band_mean   = std::move(means);
        prof.band_n_cells.resize(n_bands);
        for (std::size_t b = 0; b < n_bands; ++b)
            prof.band_n_cells[b] = static_cast<std::int64_t>(bands.band_count[b]);
        prof.band_single_value = std::move(bands.band_single_value);
    }
}

std::string number_text(double v)
{
    std::ostringstream os;
    os.precision(10);
    os << v;
    return os.str();
}

void check_include_size(const std::vector<std::uint8_t>& include, std::size_t n_total)
{
    if (!include.empty() && include.size() != n_total)
        throw std::invalid_argument(
            "compute_holder_hypsometry: include has " + std::to_string(include.size()) +
            " entries for " + std::to_string(n_total) + " cells");
}

// Visits the cells of an include mask (all cells when it is empty) in
// row-major order.
struct include_mask_cells
{
    std::size_t                      n_total;
    const std::vector<std::uint8_t>& include;

    template <typename F>
    void operator()(F&& f) const
    {
        for (std::size_t i = 0; i < n_total; ++i)
        {
            if (!include.empty() && include[i] == 0) continue;
            f(i);
        }
    }
};

// Visits a sorted, duplicate-free list of cells in its (ascending) order.
struct listed_cells
{
    const std::vector<std::size_t>& cells;

    template <typename F>
    void operator()(F&& f) const
    {
        for (const std::size_t i : cells) f(i);
    }
};

// The shared computation. for_each_cell(f) calls f(i) for every considered
// cell, in ascending cell order; z_ok(i), a_ok(i): validity; z_at(i), a_at(i):
// value. Every caller visits cells in ascending order, so the same cells give
// a bitwise identical result whichever caller lists them.
template <typename Cells, typename ZOk, typename AOk, typename ZAt, typename AAt>
lsdtt_holder_hypsometry_result hypsometry_impl(
    hyps_clock::time_point t_start, Cells for_each_cell,
    ZOk z_ok, AOk a_ok, ZAt z_at, AAt a_at,
    const lsdtt_holder_hypsometry_options& opts)
{
    const int threads = resolve_thread_count(opts.n_threads);

    lsdtt_holder_hypsometry_result res;
    res.normalisation_choice = opts.normalisation_choice;

    // --- 1. Gather the used cells (ascending cell order), in double.
    std::int64_t n_considered = 0, n_bad_z = 0, n_bad_a = 0, n_used = 0;
    for_each_cell([&](std::size_t i) {
        ++n_considered;
        if (!z_ok(i)) { ++n_bad_z; return; }
        if (!a_ok(i)) { ++n_bad_a; return; }
        ++n_used;
    });
    res.n_cells_considered       = n_considered;
    res.n_excluded_z_invalid     = n_bad_z;
    res.n_excluded_alpha_invalid = n_bad_a;
    res.n_cells                  = n_used;

    auto fail = [&](const std::string& msg) {
        res.valid = false;
        res.message = msg;
        res.total_seconds = seconds_since(t_start);
        return res;
    };
    if (n_used < 3)
        return fail("fewer than 3 cells with both elevation and alpha (" +
                    std::to_string(n_used) + ")");

    const std::size_t N = static_cast<std::size_t>(n_used);
    std::vector<double> zs, as;
    zs.reserve(N);
    as.reserve(N);
    for_each_cell([&](std::size_t i) {
        if (!z_ok(i) || !a_ok(i)) return;
        zs.push_back(static_cast<double>(z_at(i)));
        as.push_back(static_cast<double>(a_at(i)));
    });

    // --- 2. Normalisation.
    const auto zb = normalisation_bounds(zs, opts);
    const auto ab = normalisation_bounds(as, opts);
    res.z_lower_bound     = zb.first;
    res.z_upper_bound     = zb.second;
    res.alpha_lower_bound = ab.first;
    res.alpha_upper_bound = ab.second;
    const std::string bound_kind =
        (opts.normalisation_choice ==
         lsdtt_holder_hypsometry_options::normalisation::min_max)
            ? "minimum and maximum"
            : "percentile bounds";
    if (!(zb.second > zb.first))
        return fail("elevation " + bound_kind + " coincide (" + number_text(zb.first) +
                    " and " + number_text(zb.second) + "); z* is undefined");
    if (!(ab.second > ab.first))
        return fail("alpha " + bound_kind + " coincide (" + number_text(ab.first) +
                    " and " + number_text(ab.second) + "); alpha* is undefined");
    normalise_in_place(zs, zb.first, zb.second, threads);
    normalise_in_place(as, ab.first, ab.second, threads);

    // --- 3. Number of bands.
    res.n_bands_automatic = (opts.n_bands == 0);
    const std::int64_t nb = res.n_bands_automatic
        ? holder_hypsometry_automatic_n_bands(n_used)
        : static_cast<std::int64_t>(opts.n_bands);
    res.n_bands = static_cast<int>(nb);
    if (nb > n_used)
        return fail("holder_hypsometry_n_bands (" + std::to_string(nb) +
                    ") exceeds the number of cells (" + std::to_string(n_used) + ")");
    const std::int64_t min_per_band = static_cast<std::int64_t>(opts.min_cells_per_band);
    if (nb * min_per_band > n_used)
        return fail(std::to_string(n_used) + " cells for " + std::to_string(nb) +
                    (res.n_bands_automatic ? " (automatic)" : "") +
                    " bands; at least " + std::to_string(min_per_band) +
                    " cells per band (" + std::to_string(nb * min_per_band) +
                    " cells) are needed");

    // --- 4. Integrals, then the two profiles (one banding at a time).
    res.I_hyp   = ordered_mean(zs);
    res.I_alpha = ordered_mean(as);
    build_profile(as, zs, static_cast<std::size_t>(nb), res.I_hyp,
                  opts.compute_profiles, threads, res.hyp_given_alpha);
    build_profile(zs, as, static_cast<std::size_t>(nb), res.I_alpha,
                  opts.compute_profiles, threads, res.alpha_given_z);

    // --- 5. Joint histogram.
    if (opts.compute_joint_histogram)
    {
        const std::size_t jb = static_cast<std::size_t>(opts.joint_histogram_bins);
        lsdtt_histogram_2d h = compute_histogram_2d(as, zs, jb, jb, 0.0, 1.0, 0.0, 1.0);
        res.joint_histogram_bins = opts.joint_histogram_bins;
        res.joint_alpha_edges    = std::move(h.x_edges);
        res.joint_z_edges        = std::move(h.y_edges);
        res.joint_counts         = std::move(h.counts);
    }

    res.valid = true;
    res.total_seconds = seconds_since(t_start);
    return res;
}

} // namespace

// -----------------------------------------------------------------------------
// Names
// -----------------------------------------------------------------------------
lsdtt_holder_hypsometry_options::normalisation
holder_hypsometry_normalisation_from_name(const std::string& name)
{
    if (name == "percentile") return lsdtt_holder_hypsometry_options::normalisation::percentile;
    if (name == "min_max")    return lsdtt_holder_hypsometry_options::normalisation::min_max;
    throw std::invalid_argument(
        "holder_hypsometry_normalisation_choice must be percentile or min_max (got '" +
        name + "')");
}

std::string holder_hypsometry_normalisation_name(
    lsdtt_holder_hypsometry_options::normalisation n)
{
    switch (n)
    {
        case lsdtt_holder_hypsometry_options::normalisation::percentile: return "percentile";
        case lsdtt_holder_hypsometry_options::normalisation::min_max:    return "min_max";
    }
    throw std::invalid_argument(
        "holder_hypsometry_normalisation_choice: unknown normalisation");
}

int holder_hypsometry_automatic_n_bands(std::int64_t n_cells)
{
    if (n_cells <= 0) return 0;
    std::int64_t nb = n_cells / 8000;
    nb = std::max<std::int64_t>(20, std::min<std::int64_t>(500, nb));
    nb = std::min(nb, n_cells);
    return static_cast<int>(nb);
}

void validate_holder_hypsometry_options(const lsdtt_holder_hypsometry_options& opts)
{
    if (opts.normalisation_choice !=
            lsdtt_holder_hypsometry_options::normalisation::percentile &&
        opts.normalisation_choice !=
            lsdtt_holder_hypsometry_options::normalisation::min_max)
        throw std::invalid_argument(
            "holder_hypsometry_normalisation_choice: unknown normalisation");
    const double lo = opts.min_percentile;
    const double hi = opts.max_percentile;
    if (!std::isfinite(lo) || !std::isfinite(hi) || !(lo >= 0.0) || !(hi <= 100.0) ||
        !(lo < hi))
    {
        std::ostringstream os;
        os << "holder_hypsometry_normalisation_min_percentile and "
              "holder_hypsometry_normalisation_max_percentile must satisfy "
              "0 <= min < max <= 100 (got "
           << lo << " and " << hi << ")";
        throw std::invalid_argument(os.str());
    }
    if (opts.n_bands < 0)
        throw std::invalid_argument(
            "holder_hypsometry_n_bands must be >= 0 (0 = automatic; got " +
            std::to_string(opts.n_bands) + ")");
    if (opts.min_cells_per_band < 1)
        throw std::invalid_argument(
            "holder_hypsometry min_cells_per_band must be >= 1 (got " +
            std::to_string(opts.min_cells_per_band) + ")");
    if (opts.joint_histogram_bins < 1)
        throw std::invalid_argument(
            "holder_hypsometry joint_histogram_bins must be >= 1 (got " +
            std::to_string(opts.joint_histogram_bins) + ")");
}

// -----------------------------------------------------------------------------
// compute_holder_hypsometry
// -----------------------------------------------------------------------------
lsdtt_holder_hypsometry_result compute_holder_hypsometry(
    const std::vector<float>&              z,
    const std::vector<float>&              alpha,
    const std::vector<std::uint8_t>&       include,
    const lsdtt_holder_hypsometry_options& opts)
{
    if (z.size() != alpha.size())
        throw std::invalid_argument(
            "compute_holder_hypsometry: z has " + std::to_string(z.size()) +
            " values and alpha " + std::to_string(alpha.size()));
    const hyps_clock::time_point t_start = hyps_clock::now();
    validate_holder_hypsometry_options(opts);
    check_include_size(include, z.size());
    return hypsometry_impl(
        t_start, include_mask_cells{z.size(), include},
        [&](std::size_t i) { return std::isfinite(z[i]); },
        [&](std::size_t i) { return std::isfinite(alpha[i]); },
        [&](std::size_t i) { return z[i]; },
        [&](std::size_t i) { return alpha[i]; },
        opts);
}

namespace
{

// The raster forms: shape checks, then hypsometry_impl over `cells` with the
// raster validity rule (mask non-zero, finite, not no_data_value).
// `cells_for(n)` builds the cell visitor once the cell count n is known (and
// may throw on a bad include or list).
template <typename CellsFor>
lsdtt_holder_hypsometry_result raster_hypsometry(
    hyps_clock::time_point t_start,
    const lsdtt_raster_cpu& dem, const lsdtt_raster_cpu& alpha,
    CellsFor cells_for, const lsdtt_holder_hypsometry_options& opts)
{
    if (dem.n_rows() != alpha.n_rows() || dem.n_cols() != alpha.n_cols())
        throw std::invalid_argument(
            "compute_holder_hypsometry: the DEM is " + std::to_string(dem.n_rows()) +
            " x " + std::to_string(dem.n_cols()) + " but alpha is " +
            std::to_string(alpha.n_rows()) + " x " + std::to_string(alpha.n_cols()));

    const std::vector<float>&        zd = dem.get_data();
    const std::vector<std::uint8_t>& zm = dem.get_mask();
    const lsdtt_raster_meta&         zmeta = dem.get_meta();
    const std::vector<float>&        ad = alpha.get_data();
    const std::vector<std::uint8_t>& am = alpha.get_mask();
    const lsdtt_raster_meta&         ameta = alpha.get_meta();
    const std::size_t n = zd.size();
    if (ad.size() != n || (!zm.empty() && zm.size() != n) || (!am.empty() && am.size() != n))
        throw std::invalid_argument(
            "compute_holder_hypsometry: raster data and mask sizes differ");

    validate_holder_hypsometry_options(opts);
    return hypsometry_impl(
        t_start, cells_for(n),
        [&](std::size_t i) {
            const float v = zd[i];
            return (zm.empty() || zm[i] != 0) && std::isfinite(v) && !zmeta.is_nodata(v);
        },
        [&](std::size_t i) {
            const float v = ad[i];
            return (am.empty() || am[i] != 0) && std::isfinite(v) && !ameta.is_nodata(v);
        },
        [&](std::size_t i) { return zd[i]; },
        [&](std::size_t i) { return ad[i]; },
        opts);
}

} // namespace

lsdtt_holder_hypsometry_result compute_holder_hypsometry(
    const lsdtt_raster_cpu&                dem,
    const lsdtt_raster_cpu&                alpha,
    const std::vector<std::uint8_t>&       include,
    const lsdtt_holder_hypsometry_options& opts)
{
    const hyps_clock::time_point t_start = hyps_clock::now();
    return raster_hypsometry(
        t_start, dem, alpha,
        [&](std::size_t n) {
            check_include_size(include, n);
            return include_mask_cells{n, include};
        },
        opts);
}

lsdtt_holder_hypsometry_result compute_holder_hypsometry(
    const lsdtt_raster_cpu&                dem,
    const lsdtt_raster_cpu&                alpha,
    const std::int64_t*                    cells_begin,
    const std::int64_t*                    cells_end,
    const lsdtt_holder_hypsometry_options& opts)
{
    const hyps_clock::time_point t_start = hyps_clock::now();
    if (cells_begin == nullptr && cells_end != nullptr)
        throw std::invalid_argument("compute_holder_hypsometry: null cell list");
    // Sorted ascending and duplicate-free, so the cells are visited in the
    // order the include-mask form visits them (see CELL LISTS in the header).
    std::vector<std::size_t> cells;
    if (cells_begin != nullptr && cells_end > cells_begin)
        cells.reserve(static_cast<std::size_t>(cells_end - cells_begin));
    for (const std::int64_t* it = cells_begin; it != cells_end; ++it)
        if (*it >= 0) cells.push_back(static_cast<std::size_t>(*it));
    std::sort(cells.begin(), cells.end());
    cells.erase(std::unique(cells.begin(), cells.end()), cells.end());

    return raster_hypsometry(
        t_start, dem, alpha,
        [&](std::size_t n) {
            if (!cells.empty() && cells.back() >= n)
                throw std::invalid_argument(
                    "compute_holder_hypsometry: cell index " +
                    std::to_string(cells.back()) + " is outside the " +
                    std::to_string(n) + " cells of the rasters");
            return listed_cells{cells};
        },
        opts);
}

} // namespace lsdtt
