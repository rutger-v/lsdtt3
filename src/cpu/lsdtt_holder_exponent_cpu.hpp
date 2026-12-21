// =============================================================================
// lsdtt_holder_exponent_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Pointwise Hölder exponent of a DEM, by one of two estimators, both written
// from their definitions: the oscillation estimator (Kolwankar & Lévy Véhel
// 2002, as used by Keylock et al.; the default) and the second-difference
// estimator (below).
//
// OSCILLATION ESTIMATOR.
//
// For window half-widths delta_1 < ... < delta_K (pixels), at every cell:
//
//   O_k   = max z - min z over the (2 delta_k + 1)^2 square centred on the cell
//   alpha = least-squares slope of log O_k against x_k = log delta_k
//
// x is the log of the half-width in PIXELS, so a plane gives O = 2|a| delta dx
// and alpha = 1 exactly, and a cusp |x - x0|^h gives O = (delta dx)^h and
// alpha = h exactly at x0 (the cell size only shifts the intercept). What it
// resolves: any surface with a non-zero gradient at the window scale (planar,
// convex or concave) gives alpha ~ 1; non-differentiable features (cliffs,
// knickpoints, sharp crests, grid-scale roughness) give alpha < 1; stationary
// points (summits, pits, saddles, crests or floors flat across the window) give
// alpha ~ 2.
//
// HOW IT IS COMPUTED. The window extremes come from the nested 3-point dilation
// (src/utils/lsdtt_nested_extrema.hpp): two comparisons per axis per cell per
// scale, whatever the window size. The fit costs one log and two multiply-adds
// per scale per cell: running sums
//
//   S1 = sum log O_k,   S2 = sum (x_k - xbar) log O_k
//
// with x centred on the mean of ALL K abscissae (xbar), which keeps the float
// sums well conditioned. Where all K scales are usable, alpha = S2 / Sxx with
// Sxx = sum (x_k - xbar)^2, i.e. alpha = sum w_k log O_k with the precomputed
// weights w_k = (x_k - xbar) / Sxx. Elsewhere a 16-bit mask of usable scales
// gives n, sum x' and sum x'^2 and the general least-squares slope.
//
// USABLE SCALES. Scale k is unusable at a cell when:
//   - its window crosses a NON-periodic edge (judged from the cell's distance to
//     that edge; periodic axes wrap),
//   - its window contains any nodata cell (a 0/1 byte field dilated with the
//     same stencil),
//   - O_k <= min_oscillation_metres.
// Fewer than min_valid_scales usable scales gives nodata; nodata input cells
// give nodata.
//
// PRECISION. Extremes are float (exact); O is formed in double from the two
// float extremes, the log is evaluated in double, and S1, S2 (and the optional
// sum of squares for r^2) are stored as float, as the plan allows: alpha is
// good to about 1e-6.
//
// DETERMINISM. Every operation is a max, min, OR or a per-cell sum in a fixed
// scale order; parallel loops are over rows, so the result is bitwise identical
// for any thread count.
//
// MEMORY. Beyond the DEM, about 23-27 bytes per cell while running: max, min
// and scratch fields (float), S1 and S2 (float), the usable-scale mask (uint16),
// the dilated nodata byte and its scratch byte, the available-scale count
// (byte, below); plus 4 bytes for the r^2 sum of squares when requested. The
// outputs reuse the S1 / S2 storage.
//
// SECOND-DIFFERENCE ESTIMATOR (estimator::second_difference; plan §3.5).
// At the same radii delta_k and with the same fit, for the four directions e
// in pixel offsets (0,1) (along the row), (1,0) (along the column), (1,1) and
// (1,-1):
//
//   D2_e  = z(x0 + delta_k e) - 2 z(x0) + z(x0 - delta_k e)
//   D_k   = max( |D2_row|, |D2_col|, |D2_diag1| / 2, |D2_diag2| / 2 )
//   alpha = least-squares slope of log D_k against x_k = log delta_k
//
// A linear trend cancels exactly, so a plane gives D = 0 at every scale (no
// usable scale, alpha nodata; see the below-floor mask), a smooth curved
// surface gives alpha = 2 wherever it is curved (not only at stationary points,
// unlike the oscillation estimator), and a cusp |x - x0|^h keeps alpha = h.
//
// Why the diagonals are divided by 2. The diagonal points are sqrt(2) delta_k
// away, so a diagonal second difference is divided by its lag^2 ratio
// (sqrt 2)^2 = 2: every direction is put on the scale of curvature x delta_k^2.
//   (a) On a smooth (alpha = 2) surface the four values are then directly
//       comparable (an isotropic paraboloid gives 2 delta^2 in every
//       direction), so the winning direction switching between scales adds no
//       offset where alpha = 2; for rougher surfaces the switching offset is
//       (sqrt 2)^(alpha - 2), smaller than the (sqrt 2)^alpha of the
//       un-normalised maximum.
//   (b) Division by 2 is exact in floating point, so a plane still gives
//       D = 0 exactly, z + c leaves D bitwise unchanged and k z scales D
//       exactly (for k, c exact in float).
//   (c) For every analytic test surface (parabola, cusp, ridge, 1-D
//       hillslope) the same direction wins at every scale, so alpha is exact.
// The x_k stay log delta_k: the lag of each direction is a fixed multiple of
// delta_k, which only shifts the intercept.
//
// D2 is formed in double from the float z values, as (z+ - z0) + (z- - z0):
// each difference of two floats is exact in double, and so is their sum for
// floats of similar magnitude (exponents within ~28 binades), so D is exact.
// The halving and the maximum are in double; the log, the float sums S1, S2
// (S3) and the fit are exactly those of the oscillation estimator.
//
// Usable scales (second difference). Scale k is unusable at a cell when any of
// the 8 points x0 +- delta_k e, or x0 itself, is nodata or lies beyond a
// NON-periodic edge (the same distance-to-edge rule as the oscillation window;
// periodic axes wrap modulo n), or when D_k <= min_oscillation_metres (the same
// floor). No dilation is needed. Memory beyond the DEM: the input-nodata byte,
// S1 and S2, the mask, the available-scale count (about 12 bytes per cell,
// 16 with r^2).
//
// BELOW-FLOOR CELLS (both estimators). A scale is GEOMETRICALLY AVAILABLE at a
// cell when it is not refused by an edge or by nodata (whatever its O or D).
// A cell with data is BELOW THE FLOOR when at least min_valid_scales scales are
// available but fewer than min_valid_scales pass the floor: its alpha is
// nodata only because the surface is too smooth at every scale -- "planar"
// under second_difference (D = 0 on any plane), "flat" under oscillation
// (O = 0). This separates planar cells from cells lost to nodata or to an
// edge. The count (diagnostics.n_below_floor_cells) is always computed; the
// 0/1 raster only when compute_below_floor_mask. The bookkeeping is a per-cell
// byte counting the available scales; it never touches S1, S2, S3 or the fit,
// so alpha and r^2 do not depend on it.
// =============================================================================

#ifndef LSDTT_HOLDER_EXPONENT_CPU_HPP
#define LSDTT_HOLDER_EXPONENT_CPU_HPP

#include <cstdint>
#include <string>
#include <vector>

#include "lsdtt_raster_cpu.hpp"

namespace lsdtt
{

// -----------------------------------------------------------------------------
// lsdtt_holder_exponent_options
// -----------------------------------------------------------------------------
struct lsdtt_holder_exponent_options
{
    // Which estimator (see the file header): the window oscillation, or the
    // directional second difference. CLI names: holder_estimator_name().
    enum class estimator { oscillation, second_difference };
    estimator estimator_choice = estimator::oscillation;

    // Window half-widths, in pixels: n_window_scales radii spaced geometrically
    // from min_window_radius_pixels to max_window_radius_pixels (see
    // holder_window_radii).
    int min_window_radius_pixels = 1;
    int max_window_radius_pixels = 16;
    int n_window_scales          = 8;

    // Explicit window half-widths, in pixels. Empty (the default): derived from
    // the three options above. Non-empty: used as given, and
    // min/max_window_radius_pixels are ignored; it must hold n_window_scales
    // radii, each >= 1, strictly increasing (validate_holder_exponent_options).
    // Radii given in metres reach the estimator this way, through
    // holder_window_radii_from_metres.
    std::vector<int> window_radii_pixels;

    // Fewest usable scales for a fit. At least 3: two points always fit a line
    // exactly, so a 2-scale "fit" has no residual and no r^2.
    int min_valid_scales = 4;

    // O <= this (oscillation) or D <= this (second difference), in metres (DEM
    // vertical units), makes a scale unusable at a cell.
    double min_oscillation_metres = 1.0e-6;

    // NESW boundary conditions; only periodicity matters here ('p' wraps, o, n
    // and b are edges). A periodic mismatch is an error.
    std::string boundary_conditions = "oooo";

    // Also return r^2 of each fit (costs 4 bytes per cell and one more
    // multiply-add per scale).
    bool compute_fit_r2 = false;

    // Also return the per-cell mask of usable scales (bit k = scale k).
    bool return_usable_scale_mask = false;

    // Also return the below-floor (planar / flat) 0/1 raster (see the file
    // header). The count of such cells is returned in any case.
    bool compute_below_floor_mask = false;

    // TEST HOOK, not exposed by any CLI: fit every cell, including those with
    // all scales usable, through the general (mask) path rather than the
    // precomputed weights, so the two paths can be compared.
    bool force_general_fit_path = false;

    int n_threads = 0;
};

// -----------------------------------------------------------------------------
// lsdtt_holder_exponent_diagnostics
// -----------------------------------------------------------------------------
struct lsdtt_holder_exponent_diagnostics
{
    // The requested radii, in pixels (delta_1 .. delta_K).
    std::vector<int> radii_pixels;

    // Every radius the dilation chain passed through, including the
    // intermediate unrecorded ones (e.g. 0 -> 1 -> 4 -> 13).
    std::vector<int> chain_radii_pixels;

    // Wall time per requested scale (s): the dilation steps that reach it
    // (including intermediate steps) plus its accumulation into the fit.
    std::vector<double> scale_seconds;

    double setup_seconds = 0.0;   // validation, field initialisation
    double fit_seconds   = 0.0;   // final slopes (and r^2)
    double total_seconds = 0.0;

    std::int64_t n_input_valid_cells = 0;   // cells with data
    std::int64_t n_alpha_cells       = 0;   // cells given an alpha
    std::int64_t n_full_mask_cells   = 0;   // cells with all K scales usable

    // Cells with data, >= min_valid_scales scales available (no edge, no
    // nodata) but < min_valid_scales above the floor: planar (second
    // difference) or flat (oscillation).
    std::int64_t n_below_floor_cells = 0;
};

// -----------------------------------------------------------------------------
// lsdtt_holder_exponent_result
// -----------------------------------------------------------------------------
struct lsdtt_holder_exponent_result
{
    // alpha, shaped like the DEM; nodata (the DEM's no_data_value, mask 0)
    // where the input is nodata or fewer than min_valid_scales scales are usable.
    lsdtt_raster_cpu holder_exponent;

    // r^2 of each fit; empty unless compute_fit_r2. Nodata where alpha is.
    lsdtt_raster_cpu fit_r2;

    // Bit k set where scale k was usable; empty unless return_usable_scale_mask.
    // Row-major, one entry per cell.
    std::vector<std::uint16_t> usable_scale_mask;

    // 1 at below-floor cells, 0 at every other cell with data, nodata (the
    // DEM's no_data_value, mask 0) where the DEM is nodata; empty unless
    // compute_below_floor_mask.
    lsdtt_raster_cpu below_floor_mask;

    lsdtt_holder_exponent_diagnostics diagnostics;
};

// -----------------------------------------------------------------------------
// holder_window_radii
//
// n_scales integer half-widths from min_radius to max_radius:
// delta_k = round(min_radius * r^(k-1)), r = (max/min)^(1/(n_scales-1)), then
// forced strictly increasing (delta_k = max(delta_k, delta_{k-1} + 1)), the last
// pinned to max_radius (and earlier ones lowered if forcing pushed them up to
// it). 1, 16, 8 gives {1, 2, 3, 4, 5, 7, 11, 16}.
//
// Throws std::invalid_argument unless 1 <= min_radius, 2 <= n_scales <= 16 and
// n_scales <= max_radius - min_radius + 1.
// -----------------------------------------------------------------------------
[[nodiscard]] std::vector<int> holder_window_radii(int min_radius_pixels,
                                                   int max_radius_pixels,
                                                   int n_scales);

// -----------------------------------------------------------------------------
// Window radii in metres (decision A10'), so DEMs of different resolution are
// compared over the same physical scales.
//
// validate_holder_window_radius_metres_options: the pure option checks, made
// before the DEM is read. 0 means unset (an explicit 0 equals unset: parameter
// files written from a run carry every default). Returns false when both
// metres options are 0 (the pixel options apply unchanged), true when both
// are set. Throws std::invalid_argument when only one is set; when either is
// non-finite or negative; when min >= max; when either pixel option is away
// from its default (1 and 16, the defaults of lsdtt_holder_exponent_options)
// while the metres options are set; or when n_scales is outside 2 to 16.
//
// holder_window_radii_from_metres: n_scales half-widths delta_k spaced
// geometrically in metres from min_metres to max_metres
// (r = (max/min)^(1/(n_scales-1))), each converted to pixels with
// round(delta_k / cell_size) (std::lround, half away from zero), then forced
// strictly increasing with the last pinned to round(max_metres / cell_size),
// by the same rule as holder_window_radii. Metres equal to the pixel defaults
// times the cell size give the pixel defaults' radii. Throws
// std::invalid_argument on the option errors above, a cell size that is not
// finite and > 0, and when distinct radii are impossible:
// round(min/cell_size) < 1, or
// n_scales > round(max/cell_size) - round(min/cell_size) + 1; that message
// states the cell size and the rounded radii.
//
// holder_cell_size_metres: the DEM's x cell size |dx|, which the conversion
// uses. Throws std::invalid_argument unless |dx| is finite and > 0 and |dx|
// and |dy| (the pixel height) differ by at most 1e-4 relative to |dx|.
// -----------------------------------------------------------------------------
bool validate_holder_window_radius_metres_options(int    min_radius_pixels,
                                                  int    max_radius_pixels,
                                                  int    n_scales,
                                                  double min_radius_metres,
                                                  double max_radius_metres);

[[nodiscard]] std::vector<int> holder_window_radii_from_metres(double min_radius_metres,
                                                               double max_radius_metres,
                                                               int    n_scales,
                                                               double cell_size);

[[nodiscard]] double holder_cell_size_metres(const lsdtt_raster_meta& meta);

// -----------------------------------------------------------------------------
// holder_estimator_from_name / holder_estimator_name
//
// The CLI names of the estimators: "oscillation", "second_difference". An
// unknown name throws std::invalid_argument naming
// holder_estimator_algorithm_choice and the allowed values.
// -----------------------------------------------------------------------------
[[nodiscard]] lsdtt_holder_exponent_options::estimator holder_estimator_from_name(
    const std::string& name);
[[nodiscard]] std::string holder_estimator_name(
    lsdtt_holder_exponent_options::estimator e);

// -----------------------------------------------------------------------------
// validate_holder_exponent_options
//
// Throws std::invalid_argument with a message naming the offending option if
// the options are unusable (a known estimator; radii as above, or, when
// window_radii_pixels is non-empty, 2 <= n_window_scales <= 16 and
// window_radii_pixels holding n_window_scales radii >= 1, strictly increasing;
// 3 <= min_valid_scales <= n_scales; min_oscillation_metres finite and >= 0;
// boundary_conditions four codes from o, n, p, b without a periodic mismatch).
// Returns the radii.
// -----------------------------------------------------------------------------
std::vector<int> validate_holder_exponent_options(
    const lsdtt_holder_exponent_options& opts);

// -----------------------------------------------------------------------------
// compute_holder_exponent
//
// The pointwise Hölder exponent of dem by opts.estimator_choice (see the file
// header). A cell is input
// data when its mask is non-zero (or the mask is empty), its value is finite and
// it is not the no-data value. Throws std::invalid_argument on bad options.
// -----------------------------------------------------------------------------
[[nodiscard]] lsdtt_holder_exponent_result compute_holder_exponent(
    const lsdtt_raster_cpu&              dem,
    const lsdtt_holder_exponent_options& opts);

} // namespace lsdtt

#endif // LSDTT_HOLDER_EXPONENT_CPU_HPP
