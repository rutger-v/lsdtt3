// =============================================================================
// lsdtt_holder_hypsometry_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Hölder-conditioned hypsometry (Keylock, Singh, Passalacqua and
// Foufoula-Georgiou 2020, Water Resources Research 56, e2019WR025412): the
// hypsometry of a set of cells (a tile, or one basin) conditioned on the
// pointwise Hölder exponent alpha (lsdtt_holder_exponent_cpu.hpp), and alpha
// conditioned on elevation.
//
// CELLS. A cell is used when it is included (include[i] != 0, or include is
// empty), its z is valid and its alpha is valid. Valid: finite (vector form);
// finite, not the raster's no_data_value and mask non-zero (raster form, the
// same "input data" rule as compute_holder_exponent).
//
// NORMALISATION. Bounds (lo, hi) for z and for alpha over the used cells:
//   percentile (default): the min_percentile and max_percentile percentiles
//                         (compute_percentiles, linear interpolation between
//                         sorted values), resisting extreme alpha at edges,
//                         flats and single-cell spikes;
//   min_max:              the minimum and maximum (Keylock et al. eqs 1-2).
// Then, in double,
//   z*     = clamp((z - z_lo) / (z_hi - z_lo), 0, 1)
//   alpha* = clamp((alpha - a_lo) / (a_hi - a_lo), 0, 1).
// Under percentile normalisation the tails clamp to exactly 0 and 1.
//
// INTEGRALS. I_hyp = mean z* (the elevation-relief ratio, Pike and Wilson 1971,
// with percentile bounds under the default normalisation), I_alpha = mean
// alpha*, over all used cells.
//
// BANDS. n_bands equal-count bands of alpha* and, separately, of z*
// (compute_equal_count_bands, src/utils/lsdtt_histogram.hpp): band b is the
// sorted positions [floor(b N / n_bands), floor((b + 1) N / n_bands)). The sort
// is on the NORMALISED value, by (value, cell) -- cell being the position of
// the used cell in row-major order -- so:
//   TIE RULE. Equal values straddling a band edge are split between the bands
//   by cell order. This includes the clamped tails: every cell clamped to 0 (or
//   1) ties, and they fill the lowest (highest) bands in cell order. A band
//   whose banding values are all identical is counted in
//   n_single_value_bands (with percentile bounds of 1 and 99, about the lowest
//   and highest 1% of cells are each one value, 0 or 1, so the outermost bands
//   are typically single-valued once a band holds fewer than N / 100 cells).
// n_bands = 0 (automatic): clamp(N / 8000, 20, 500) (integer division), then
// min(that, N), so a band holds about 8000 cells (Keylock: 500 bands on a
// 2048^2 DEM). A requested n_bands > N gives an invalid result, and so does
// n_bands x min_cells_per_band > N (min_cells_per_band = 1 by default, when
// the two rules coincide; lsdtt-basin-stats sets 3, so an automatic 20 bands
// need at least 60 used cells).
//
// PROFILES.
//   hyp_given_alpha[b] = mean z* over alpha*-band b, abscissa = the median
//                        alpha* of the band (I_hyp | alpha*);
//   alpha_given_z[b]   = mean alpha* over z*-band b, abscissa = the median z*
//                        of the band (I_alpha | z*).
// Band medians are the middle value, or the mean of the two middle values for
// an even count.
//
// SUMMARY per profile. Residuals r_b = band mean - I (I_hyp or I_alpha), each
// band weight 1: their population standard deviation, skewness and excess
// kurtosis (compute_moment_stats: central moments about the residuals' own
// mean, which is close to but not exactly 0 because band counts differ by up to
// one), and theta, the ordinary least-squares slope of band mean against band
// median (compute_linear_regression; NaN when every band median is equal).
//
// IDENTITY. sum_b n_b mean_b / N = I exactly, up to rounding (each band mean
// is its cell sum over n_b): the cell-weighted mean of the conditional profile
// is the unconditional integral, for both profiles.
//
// JOINT HISTOGRAM (optional). Counts of (alpha*, z*) on [0, 1]^2 in
// joint_histogram_bins x joint_histogram_bins equal-width bins
// (compute_histogram_2d; x = alpha*, y = z*; a value of exactly 1 is in the last
// bin).
//
// DEGENERATE INPUT. Fewer than 3 used cells, z_hi <= z_lo or a_hi <= a_lo (for
// example a flat tile, or more than max_percentile - min_percentile percent of
// the cells on one value), n_bands > N or n_bands x min_cells_per_band > N give
// valid = false with a message;
// nothing is thrown, so a per-basin caller can skip the basin. Only invalid
// options throw (std::invalid_argument).
//
// DETERMINISM. Every sum is in double, in a fixed order (cell order for the
// integrals, sorted order within a band for the band means); the sorts are
// single-threaded on a total order; the only parallel loop is over bands, each
// band summed serially into its own slot. The result is bitwise identical for
// any thread count.
//
// MEMORY. Transient, per used cell: z* and alpha* (2 x 8 B), plus during the
// banding of one variable the sort pairs (16 B) and the order (8 B): at most
// 40 B per used cell (about 400 MB at 10^7 cells). The percentile step needs
// 8 B more for its sorted copy (at most 24 B in all, while it runs). The bands
// of the two variables are built one after the other. Nothing per cell of the
// full grid is allocated (validity is tested in place, twice).
//
// CELL LISTS. The cell-list overload (rasters plus a list of flat indices, e.g.
// one basin) works on the listed cells only: it sorts a copy of the list
// ascending (O(L log L)) and drops negative entries and duplicates, then runs
// the same computation as the include-mask form, so it neither allocates nor
// scans anything per cell of the full grid. Because cells are taken in
// ascending flat index, a list of every cell gives a result bitwise identical
// to the full-grid form with an empty include, and a list of the cells where
// include != 0 one bitwise identical to that include.
// =============================================================================

#ifndef LSDTT_HOLDER_HYPSOMETRY_CPU_HPP
#define LSDTT_HOLDER_HYPSOMETRY_CPU_HPP

#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include "lsdtt_raster_cpu.hpp"

namespace lsdtt
{

// -----------------------------------------------------------------------------
// lsdtt_holder_hypsometry_options
// -----------------------------------------------------------------------------
struct lsdtt_holder_hypsometry_options
{
    // How z and alpha are normalised to [0, 1] (see the file header). CLI
    // names: holder_hypsometry_normalisation_name().
    enum class normalisation { percentile, min_max };
    normalisation normalisation_choice = normalisation::percentile;

    // Percentile bounds (0 <= min < max <= 100), used by percentile only.
    double min_percentile = 1.0;
    double max_percentile = 99.0;

    // Number of equal-count bands; 0 = automatic (see the file header).
    int n_bands = 0;

    // Fewest used cells per band (>= 1): n_bands x min_cells_per_band > N
    // gives an invalid result. 1 (the default) is the plain n_bands > N rule.
    int min_cells_per_band = 1;

    // Return the per-band profiles (the summary statistics are always
    // computed; this only keeps the per-band vectors in the result).
    bool compute_profiles = true;

    // Compute the (alpha*, z*) joint histogram, joint_histogram_bins square.
    bool compute_joint_histogram = false;
    int  joint_histogram_bins    = 50;

    int n_threads = 0;
};

// -----------------------------------------------------------------------------
// lsdtt_holder_hypsometry_profile
//
// One conditional profile: hyp_given_alpha (band of alpha*, mean of z*) or
// alpha_given_z (band of z*, mean of alpha*).
// -----------------------------------------------------------------------------
struct lsdtt_holder_hypsometry_profile
{
    // Per band (empty unless compute_profiles): the median of the banding
    // variable (the abscissa), the mean of the other variable, the cell count,
    // and 1 where every banding value in the band is identical.
    std::vector<double>       band_median;
    std::vector<double>       band_mean;
    std::vector<std::int64_t> band_n_cells;
    std::vector<std::uint8_t> band_single_value;

    // Residuals r_b = band_mean_b - integral, each band weight 1.
    double residual_sd              = std::numeric_limits<double>::quiet_NaN();
    double residual_skewness        = std::numeric_limits<double>::quiet_NaN();
    double residual_excess_kurtosis = std::numeric_limits<double>::quiet_NaN();

    // OLS slope (and intercept) of band mean against band median.
    double theta           = std::numeric_limits<double>::quiet_NaN();
    double theta_intercept = std::numeric_limits<double>::quiet_NaN();

    int n_single_value_bands = 0;
};

// -----------------------------------------------------------------------------
// lsdtt_holder_hypsometry_result
// -----------------------------------------------------------------------------
struct lsdtt_holder_hypsometry_result
{
    // false for degenerate input (see the file header); message says why.
    // When false only the cell counts, the bounds reached and the timing are
    // meaningful.
    bool        valid = false;
    std::string message;

    lsdtt_holder_hypsometry_options::normalisation normalisation_choice =
        lsdtt_holder_hypsometry_options::normalisation::percentile;

    // Cell accounting:
    //   n_cells_considered       cells included (include != 0, or all)
    //   n_excluded_z_invalid     of those, z invalid
    //   n_excluded_alpha_invalid of those, z valid but alpha invalid
    //   n_cells                  used: considered - both exclusions
    std::int64_t n_cells_considered       = 0;
    std::int64_t n_excluded_z_invalid     = 0;
    std::int64_t n_excluded_alpha_invalid = 0;
    std::int64_t n_cells                  = 0;

    // Normalisation bounds (z in DEM units, alpha dimensionless).
    double z_lower_bound     = std::numeric_limits<double>::quiet_NaN();
    double z_upper_bound     = std::numeric_limits<double>::quiet_NaN();
    double alpha_lower_bound = std::numeric_limits<double>::quiet_NaN();
    double alpha_upper_bound = std::numeric_limits<double>::quiet_NaN();

    int  n_bands           = 0;
    bool n_bands_automatic = false;

    double I_hyp   = std::numeric_limits<double>::quiet_NaN();   // mean z*
    double I_alpha = std::numeric_limits<double>::quiet_NaN();   // mean alpha*

    lsdtt_holder_hypsometry_profile hyp_given_alpha;   // mean z* per alpha* band
    lsdtt_holder_hypsometry_profile alpha_given_z;     // mean alpha* per z* band

    // Joint histogram of (alpha*, z*); empty unless compute_joint_histogram.
    // joint_counts[ia * joint_histogram_bins + iz], edges on [0, 1].
    int                       joint_histogram_bins = 0;
    std::vector<double>       joint_alpha_edges;
    std::vector<double>       joint_z_edges;
    std::vector<std::int64_t> joint_counts;

    double total_seconds = 0.0;
};

// -----------------------------------------------------------------------------
// holder_hypsometry_normalisation_from_name / holder_hypsometry_normalisation_name
//
// The CLI names: "percentile", "min_max". An unknown name throws
// std::invalid_argument naming holder_hypsometry_normalisation_choice and the
// allowed values.
// -----------------------------------------------------------------------------
[[nodiscard]] lsdtt_holder_hypsometry_options::normalisation
holder_hypsometry_normalisation_from_name(const std::string& name);
[[nodiscard]] std::string holder_hypsometry_normalisation_name(
    lsdtt_holder_hypsometry_options::normalisation n);

// -----------------------------------------------------------------------------
// holder_hypsometry_automatic_n_bands
//
// clamp(n_cells / 8000, 20, 500) (integer division), then min(that, n_cells);
// 0 for n_cells <= 0.
// -----------------------------------------------------------------------------
[[nodiscard]] int holder_hypsometry_automatic_n_bands(std::int64_t n_cells);

// -----------------------------------------------------------------------------
// validate_holder_hypsometry_options
//
// Throws std::invalid_argument with a message naming the offending option:
// min_percentile and max_percentile finite with 0 <= min < max <= 100 (checked
// whatever the normalisation; named holder_hypsometry_normalisation_min_percentile
// / _max_percentile), n_bands >= 0 (holder_hypsometry_n_bands),
// min_cells_per_band >= 1, joint_histogram_bins >= 1, and a known
// normalisation.
// -----------------------------------------------------------------------------
void validate_holder_hypsometry_options(const lsdtt_holder_hypsometry_options& opts);

// -----------------------------------------------------------------------------
// compute_holder_hypsometry (vectors)
//
// z and alpha: one value per cell (same length); include: empty (all cells) or
// the same length, a cell taking part where include[i] != 0. A value is valid
// when finite. Throws std::invalid_argument on bad options or mismatched
// lengths; degenerate data give valid = false (see the file header).
// -----------------------------------------------------------------------------
[[nodiscard]] lsdtt_holder_hypsometry_result compute_holder_hypsometry(
    const std::vector<float>&               z,
    const std::vector<float>&               alpha,
    const std::vector<std::uint8_t>&        include,
    const lsdtt_holder_hypsometry_options&  opts);

// -----------------------------------------------------------------------------
// compute_holder_hypsometry (rasters)
//
// dem and alpha (e.g. lsdtt_holder_exponent_result::holder_exponent) must have
// the same shape. A value is valid when its mask is non-zero (or the mask is
// empty), it is finite and it is not its raster's no_data_value. include as
// above (row-major). Throws std::invalid_argument on bad options or mismatched
// shapes.
// -----------------------------------------------------------------------------
[[nodiscard]] lsdtt_holder_hypsometry_result compute_holder_hypsometry(
    const lsdtt_raster_cpu&                 dem,
    const lsdtt_raster_cpu&                 alpha,
    const std::vector<std::uint8_t>&        include,
    const lsdtt_holder_hypsometry_options&  opts);

// -----------------------------------------------------------------------------
// compute_holder_hypsometry (rasters, cell list)
//
// As the raster form, on the cells listed in [cells_begin, cells_end): flat
// (row-major) indices into the rasters, in any order. Negative entries are
// skipped (a basin's upslope slice can hold them) and duplicates count once;
// the list is copied and sorted ascending (see CELL LISTS in the file header),
// and the sort is included in total_seconds. n_cells_considered is the number
// of distinct non-negative entries. An entry >= the number of cells throws
// std::invalid_argument, as do bad options and mismatched shapes. An empty
// list gives valid = false.
// -----------------------------------------------------------------------------
[[nodiscard]] lsdtt_holder_hypsometry_result compute_holder_hypsometry(
    const lsdtt_raster_cpu&                 dem,
    const lsdtt_raster_cpu&                 alpha,
    const std::int64_t*                     cells_begin,
    const std::int64_t*                     cells_end,
    const lsdtt_holder_hypsometry_options&  opts);

} // namespace lsdtt

#endif // LSDTT_HOLDER_HYPSOMETRY_CPU_HPP
