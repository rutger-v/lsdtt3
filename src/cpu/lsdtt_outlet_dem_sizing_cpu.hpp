// lsdtt_outlet_dem_sizing_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// How large a DEM does the basin above an outlet need?
//
// For lsdtt-fetch-raster with bounds_mode outlets and outlet_box_choice
// reported_area. The reported drainage area sets a first box around the
// outlet; the DEM then corrects it:
//   1. fetch the box (on a coarse grid when the basin is large), fill it,
//      route it, snap the outlet and delineate its basin;
//   2. while the basin reaches a side of the box, move that side outwards and
//      fetch again;
//   3. return the box of the basin itself, with a buffer.
//
// The outlet is snapped with snap_sample_basin_outlets, the routine of the
// lsdtt-chi-analysis sample basins, so with the same sample_basin_* values and
// grid both tools take the same channel.
//
// A basin that ends at nodata inside the box (the sea) is complete: only the
// sides of the box count as "reached".
//
// The DEMs come through a function, so nothing here needs the network.
// -----------------------------------------------------------------------------

#pragma once

#include <functional>
#include <limits>
#include <memory>
#include <string>

#include "../core/lsdtt_outlet_bounds_discovery.hpp"
#include "lsdtt_raster_cpu.hpp"
#include "lsdtt_sample_basins_cpu.hpp"

namespace lsdtt {

// WGS84 longitude / latitude, degrees.
struct lsdtt_lonlat_box
{
    double west = 0.0, south = 0.0, east = 0.0, north = 0.0;
};

struct lsdtt_outlet_dem_sizing_options
{
    // First half-width = area_factor * sqrt(reported area) + snap radius, at
    // least min_half_width_km. Without a reported area: no_area_half_width_km.
    double area_factor = 1.5;
    double min_half_width_km = 10.0;
    double no_area_half_width_km = 100.0;

    // Basins with a reported area above coarse_min_area_km2 are located on a
    // grid of coarse_grid_spacing_m; the others, and those the coarse grid
    // does not settle, on final_grid_spacing_m. 0 = never use the coarse grid.
    double coarse_min_area_km2 = 200.0;
    double coarse_grid_spacing_m = 450.0;
    double final_grid_spacing_m = 90.0;

    double expand_factor = 1.8;        // > 1: a reached side moves this much further out
    int    max_passes = 6;             // per grid spacing
    int    edge_buffer_pixels = 3;     // a basin pixel this close to a side reaches it

    // Method, radii, tolerance and (as an upper limit) the channel threshold.
    // The threshold is lowered to half the reported area where that is
    // smaller, so a small basin still has a channel on a coarse grid.
    lsdtt_sample_basin_options snapping;

    int n_threads = 0;
};

// Throws std::invalid_argument naming the parameter at fault.
void check_outlet_dem_sizing_options(const lsdtt_outlet_dem_sizing_options& o);

struct lsdtt_sizing_outlet
{
    double longitude = 0.0, latitude = 0.0;
    double reported_area_km2 = std::numeric_limits<double>::quiet_NaN();   // NaN = none
    int coordinate_decimals = -1;                                          // -1 = unknown
};

// The basin of one outlet on one DEM.
struct lsdtt_outlet_basin_extent
{
    static constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    // complete | incomplete (a side of the box is reached) | area_mismatch
    // (complete, but outside the area tolerance) | not_snapped
    std::string status;
    std::string detail;
    bool reaches_west = false, reaches_south = false, reaches_east = false, reaches_north = false;
    double dem_area_km2 = nan, area_ratio = nan;
    double snapped_longitude = nan, snapped_latitude = nan, snap_distance_m = nan;
    lsdtt_lonlat_box basin_box;        // the basin's pixels, no buffer

    [[nodiscard]] bool reaches_a_side() const
    {
        return reaches_west || reaches_south || reaches_east || reaches_north;
    }
};

// A DEM filled and routed once, for any number of outlets. `requested` is the
// box the DEM was fetched for: its sides are the ones a basin can reach.
class lsdtt_outlet_basin_dem
{
public:
    lsdtt_outlet_basin_dem(const lsdtt_raster_cpu& dem, const lsdtt_lonlat_box& requested, int n_threads = 0);
    ~lsdtt_outlet_basin_dem();
    lsdtt_outlet_basin_dem(const lsdtt_outlet_basin_dem&) = delete;
    lsdtt_outlet_basin_dem& operator=(const lsdtt_outlet_basin_dem&) = delete;

    [[nodiscard]] lsdtt_outlet_basin_extent measure(const lsdtt_sizing_outlet& outlet,
                                                    const lsdtt_outlet_dem_sizing_options& o) const;

private:
    struct impl;
    std::unique_ptr<impl> m;
};

// One DEM request. The function returns the DEM, or throws std::runtime_error
// with the reason it could not be had.
struct lsdtt_sizing_dem_request
{
    lsdtt_lonlat_box box;
    double grid_spacing_m = 0.0;
    int pass = 1;                      // 1-based, per grid spacing
    bool coarse = false;
};
using lsdtt_sizing_dem_source = std::function<lsdtt_raster_cpu(const lsdtt_sizing_dem_request&)>;

struct lsdtt_outlet_dem_size
{
    // complete | area_mismatch: `box` holds the basin. incomplete |
    // not_snapped | fetch_failed | invalid_coordinate: it does not.
    std::string status;
    std::string detail;
    lsdtt_lonlat_box first_box;
    lsdtt_lonlat_box box;
    int n_dems = 0;                        // DEMs asked for
    double located_grid_spacing_m = 0.0;   // the grid the basin was taken from
    lsdtt_outlet_basin_extent basin;

    [[nodiscard]] bool usable() const { return status == "complete" || status == "area_mismatch"; }
};

[[nodiscard]] double first_half_width_km(const lsdtt_sizing_outlet& outlet,
                                         const lsdtt_outlet_dem_sizing_options& o);
// A box of this half-width around a point, clipped to the globe.
[[nodiscard]] lsdtt_lonlat_box box_around_point(double longitude, double latitude, double half_width_km);
// Moves the sides the basin reaches to `factor` times their distance from the
// outlet. False when nothing could move (the sides are at the globe's limits).
bool widen_reached_sides(lsdtt_lonlat_box& box, const lsdtt_outlet_basin_extent& basin,
                         double longitude, double latitude, double factor);

[[nodiscard]] lsdtt_outlet_dem_size size_dem_for_outlet(const lsdtt_sizing_outlet& outlet,
                                                        const lsdtt_outlet_dem_sizing_options& o,
                                                        const lsdtt_sizing_dem_source& source);

} // namespace lsdtt
