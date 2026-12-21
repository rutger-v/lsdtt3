// lsdtt_raster_nodata_filling_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2025 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Interior nodata filling - CPU free functions that identify and fill nodata
// pixels completely surrounded by valid data, leaving edge-connected nodata
// (e.g. the irregular fringe of a shapefile-clipped DEM) untouched.
//
// Two-step approach:
//
//   Step 1 - classify nodata pixels:
//     Seed a flood fill from all nodata pixels on the raster edge.
//     Expand through 8-connected nodata pixels.
//     Any nodata pixel NOT reached is interior (surrounded by valid data).
//
//   Step 2 - fill interior voids only:
//     ITERATIVE_WEIGHTED_AVERAGE - distance-weighted mean of valid 8-neighbours,
//       repeated until convergence. Fast for thin voids (1-10 pixels wide).
//     LAPLACIAN - solves a discrete Laplace equation over the void region using
//       conjugate gradient. Smooth, physically motivated. Recommended for
//       larger or irregularly shaped voids.
//
// fill_voids (below) generalises this: it can fill from a secondary DEM (the
// delta surface fill), fill edge-connected voids, leave the sea alone, and
// returns a per-cell code raster of what was done.
// -----------------------------------------------------------------------------

#pragma once

#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include "lsdtt_raster_cpu.hpp"
#include "../utils/lsdtt_array2d.hpp"

namespace lsdtt {

// -----------------------------------------------------------------------------
// nodata_fill_method
// -----------------------------------------------------------------------------
enum class nodata_fill_method
{
    iterative_weighted_average,
    laplacian
};

// -----------------------------------------------------------------------------
// identify_interior_nodata
//
// Returns lsdtt_array2d<uint8_t> where 1 = interior nodata (will be filled),
// 0 = valid pixel or edge-connected nodata (left unchanged).
// -----------------------------------------------------------------------------
lsdtt_array2d<uint8_t> identify_interior_nodata(
    const lsdtt_raster_cpu& raster
);

// -----------------------------------------------------------------------------
// fill_interior_nodata
// -----------------------------------------------------------------------------
lsdtt_raster_cpu fill_interior_nodata(
    const lsdtt_raster_cpu& raster,
    nodata_fill_method method    = nodata_fill_method::laplacian,
    int                max_iter  = 10000,
    float              tolerance = 1e-6f,
    int                n_threads = 0
);

// -----------------------------------------------------------------------------
// parse_nodata_fill_method
// "laplacian" or "iterative_weighted_average"; throws std::invalid_argument
// otherwise.
// -----------------------------------------------------------------------------
nodata_fill_method parse_nodata_fill_method(const std::string& choice);

// -----------------------------------------------------------------------------
// apply_interior_nodata_method
//
// Applies the interior_nodata_method parameter group (declared by
// declare_interior_nodata_parameters) to a DEM in place:
//   "sink" - leaves the DEM unchanged; interior nodata stay outlets.
//   "fill" - fills interior nodata with fill_choice (see fill_interior_nodata).
// Returns a one-line summary for the log. Throws std::invalid_argument for an
// unknown method or fill choice.
// -----------------------------------------------------------------------------
std::string apply_interior_nodata_method(
    lsdtt_raster_cpu&  dem,
    const std::string& method,
    const std::string& fill_choice,
    int                max_iter,
    int                n_threads
);

// =============================================================================
// fill_voids - void filling with an optional secondary DEM, sea handling and a
// per-cell record of what was done
// =============================================================================
//
// VOIDS are the primary's nodata cells (mask == 0). A void is EDGE-CONNECTED
// when it is 8-connected to the raster edge through nodata (the same notion as
// identify_interior_nodata); otherwise it is INTERIOR. Valid primary cells are
// never changed, whatever the masks say.
//
// THE SEA (per cell, never per component). A void cell is sea when either
//   * sea_mask is 1 there (forces sea, and wins over land_mask), or
//   * it is reached by a flood that starts at void cells on the raster edge and
//     spreads, 8-connected, ONLY through void cells that satisfy the sea
//     predicate: the secondary is nodata there, or
//       - min_elevation unset (NaN, the default): |secondary| <=
//         sea_tolerance_metres (the "about 0 m" rule);
//       - min_elevation set: secondary < min_elevation (the band rule is off).
//     A land_mask cell never satisfies the predicate, so it is never sea by the
//     flood and blocks it.
// With no secondary no cell is sea by the flood (only sea_mask makes sea). An
// interior void is never sea by the flood. Below-sea-level land is never
// removed by default: an edge-cut salt pan at -80 m is not within the tolerance
// of 0 m. Sea cells stay nodata (code 6).
// A coastline vector is passed as sea_mask = its sea and land_mask = everything
// else, so every land void is fillable whatever its elevation.
//
// SCOPE. "interior" fills interior non-sea voids; edge-connected non-sea voids
// stay nodata (code 4). "all" fills edge-connected non-sea voids too, and is
// allowed only with delta_surface or secondary_direct AND a secondary: a membrane
// extrapolated off the raster edge is refused as policy.
//
// METHODS.
//   laplacian, iterative_weighted_average
//       Interior non-sea voids are filled exactly as fill_interior_nodata does
//       (code 1). With no sea_mask the output is bitwise that of
//       fill_interior_nodata. The secondary, if given, is not used (it still
//       defines the sea by the flood, which never reaches an interior void).
//   flat_minimum
//       Each 8-connected component of target voids is set to the minimum primary
//       elevation of its valid rim (the valid 8-neighbours of the component);
//       code 5. A component with no valid rim (enclosed by sea) stays nodata.
//   secondary_direct (needs a secondary)
//       Target voids with a valid secondary get the secondary value; code 3.
//       Leaves a step at the rim equal to the local primary - secondary offset.
//   delta_surface (needs a secondary)
//       A variant of the delta surface fill of Grohman, Kroenung & Strebeck
//       (2006, PE&RS 72(3):213-216), with a robust rim delta:
//       1. Rim cells: valid primary cells 8-adjacent to a target void.
//       2. Rim delta: for each rim cell, the median of (primary - secondary) over
//          the cells within Chebyshev distance delta_ring_pixels of it where both
//          are valid (void cells contribute nothing). No such cell: no delta.
//       3. Outliers: for each rim cell, the median m and MAD (unscaled median
//          absolute deviation) of the rim deltas of the same 8-connected
//          component of target voids within delta_outlier_window_metres of it
//          (Euclidean; a moving window along the rim, so a delta that trends
//          along a long void is not cut); the cell is rejected when
//          |delta - m| > delta_outlier_mads * max(MAD, 0.01 m).
//          The 0.01 m floor keeps float rounding on an exact constant offset
//          (MAD ~ 1e-5 m) from rejecting cells. A rim cell bordering two
//          components is rejected if it is an outlier for either.
//          delta_outlier_mads <= 0 switches the rejection off.
//       4. Rim cells with no delta or a rejected delta are UNKNOWNS in the solve,
//          never fixed values (their primary elevations are unchanged).
//       5. Solve the discrete Laplace equation for delta over (target voids with
//          a valid secondary) U (unknown rim cells), Dirichlet at rim cells with
//          an accepted delta, with the same 8-neighbour operator as the
//          laplacian fill. Neighbours with no delta (sea, left nodata, target
//          voids with no secondary, valid cells off the rim, the raster edge)
//          are left out of the stencil: zero flux.
//          The solve is for delta - m0, m0 the median of the accepted deltas
//          bordering each connected unknown component (constants are exact
//          solutions, so this is the same problem), started from zero. CG stops
//          when ||r||_2 <= tolerance * max(||b||_2, 1 mm), so the target scales
//          with the spread of the rim delta about m0, not its offset.
//       6. Fill = secondary + delta; code 2. An unknown component with no
//          accepted delta anywhere (e.g. an all-void primary) has no Dirichlet
//          condition and is not solved: delta = 0 there, i.e. the secondary is
//          pasted in, code 3, and the summary says so.
//   For secondary_direct and delta_surface, target voids whose secondary is
//   nodata are filled afterwards, when interior, by the Laplacian on elevations
//   using every neighbour that now has a value (code 1); otherwise code 4.
//
// THE GRID. secondary and the masks must be on the primary's grid: rows and
// cols equal, and for the secondary x_min, y_min within 1e-3 pixel and the cell
// size within 1e-3 pixel over the raster width; the EPSG codes must match when
// both carry one. Otherwise std::invalid_argument.
//
// CODES (result.code): 0 valid primary, 1 algorithmic, 2 secondary + delta,
// 3 secondary direct, 4 left nodata, 5 flat_minimum, 6 sea. The counts satisfy
//   n_void = n_filled_algorithmic + n_filled_secondary + n_flat_minimum
//          + n_left + n_sea
// with n_filled_secondary = n_secondary_delta + n_secondary_direct.
//
// Deterministic: the result does not depend on n_threads (only the
// iterative_weighted_average pass is threaded, and it writes per cell).
// -----------------------------------------------------------------------------

enum class void_fill_method
{
    laplacian,
    iterative_weighted_average,
    delta_surface,
    secondary_direct,
    flat_minimum
};

enum class void_fill_scope
{
    interior,
    all
};

// Throw std::invalid_argument naming the parameter and the allowed values.
void_fill_method parse_void_fill_method(const std::string& choice);
void_fill_scope  parse_void_fill_scope(const std::string& choice);

// True for delta_surface and secondary_direct.
bool void_fill_method_needs_secondary(void_fill_method method);

namespace void_fill_code {
inline constexpr uint8_t valid             = 0;
inline constexpr uint8_t algorithmic       = 1;
inline constexpr uint8_t secondary_delta   = 2;
inline constexpr uint8_t secondary_direct  = 3;
inline constexpr uint8_t left_nodata       = 4;
inline constexpr uint8_t flat_minimum      = 5;
inline constexpr uint8_t sea               = 6;
} // namespace void_fill_code

// INTERNAL switches for the delta-surface solve, kept for the solver
// measurement (tests/cpp/measure_void_fill_solver.cpp). Not user parameters.
// Defaults set from that measurement (interior disc voids, harmonic delta,
// tolerance 1e-6):
//   - restart every 50 iterations: iterations grow ~D^1.6 with void diameter D
//     (185 / 928 / 2961 / 8729 at D = 100 / 250 / 500 / 1000 px; 10000 is hit
//     just above 1000 px) against ~1.2 D without it (134 / 327 / 639 / 1198,
//     1999 at 2000 px), and the error is larger with it. So: no restart.
//   - float and double take the same iterations and give the same error to
//     2000 px (dot products are double in both). Double is kept: it costs
//     only the CG vectors and leaves no float rounding floor in r.
struct lsdtt_void_fill_solver_detail
{
    bool use_double       = true;  // double CG instance; false = float (measurement only)
    int  restart_interval = 0;     // recompute r from scratch every N iterations; 0 = never
};

struct lsdtt_void_fill_options
{
    std::string method = "delta_surface";  // laplacian | iterative_weighted_average |
                                           // delta_surface | secondary_direct | flat_minimum
    std::string scope  = "interior";       // interior | all
    int    delta_ring_pixels    = 2;       // Chebyshev radius of the rim delta median (D8)
    double delta_outlier_mads   = 3.0;     // rim outlier cut in MADs; <= 0 = off (D8)
    double delta_outlier_window_metres = 500.0;  // radius of the moving rim window
    double sea_tolerance_metres = 0.5;     // "about 0 m" sea band (C4: 99.27 % of a coast's sea)
    double min_elevation = std::numeric_limits<double>::quiet_NaN();
                                           // set: the flood's sea is secondary < this
                                           // instead of the band; NaN = unset
    int    max_iter  = 10000;
    double tolerance = 1e-6;
    int    n_threads = 0;
    lsdtt_void_fill_solver_detail solver_detail;
};

struct lsdtt_void_fill_result
{
    lsdtt_raster_cpu       filled;
    lsdtt_array2d<uint8_t> code;   // void_fill_code values

    std::int64_t n_void               = 0;
    std::int64_t n_filled_algorithmic = 0;  // code 1
    std::int64_t n_filled_secondary   = 0;  // codes 2 + 3
    std::int64_t n_left               = 0;  // code 4
    std::int64_t n_sea                = 0;  // code 6
    std::int64_t n_flat_minimum       = 0;  // code 5
    std::int64_t n_secondary_delta    = 0;  // code 2
    std::int64_t n_secondary_direct   = 0;  // code 3
    std::int64_t n_secondary_no_anchor = 0; // code 3 cells of delta_surface components
                                            // with no accepted rim delta (delta = 0)

    // delta_surface rim statistics
    std::int64_t n_rim          = 0;  // rim cells
    std::int64_t n_rim_no_delta = 0;  // no cell in the ring had both values
    std::int64_t n_rim_rejected = 0;  // outliers
    double rim_delta_median = 0.0;    // over accepted rim deltas (0 if none)
    double rim_delta_mad    = 0.0;

    int    solver_iterations = 0;     // the delta solve (laplacian: the elevation solve)
    double solver_residual   = 0.0;   // final ||r|| / max(||b||, floor)
    int    elevation_solver_iterations = 0;  // post-fill of voids with no secondary

    std::string summary;              // one line for the log
};

lsdtt_void_fill_result fill_voids(
    const lsdtt_raster_cpu&        primary,
    const lsdtt_raster_cpu*        secondary,   // on primary's grid, or nullptr
    const lsdtt_array2d<uint8_t>*  sea_mask,    // 1 = sea; nullptr = none
    const lsdtt_array2d<uint8_t>*  land_mask,   // 1 = never sea; nullptr = none
    const lsdtt_void_fill_options& options
);

// -----------------------------------------------------------------------------
// clip_to_maximum_rectangle
// -----------------------------------------------------------------------------
lsdtt_raster_cpu clip_to_maximum_rectangle(
    const lsdtt_raster_cpu& raster
);

// -----------------------------------------------------------------------------
// clip_raster_to_bbox
//
// Crop a raster to a coordinate bounding box given in the raster's own CRS.
// Pixel boundaries are snapped outward so every pixel that overlaps the bbox
// is retained. The output raster has updated x_min, y_min, n_rows, n_cols.
//
// Throws std::runtime_error if the bbox does not overlap the raster extent
// or if the raster metadata are invalid.
// -----------------------------------------------------------------------------
lsdtt_raster_cpu clip_raster_to_bbox(
    const lsdtt_raster_cpu& raster,
    double xmin,
    double ymin,
    double xmax,
    double ymax
);

} // namespace lsdtt
