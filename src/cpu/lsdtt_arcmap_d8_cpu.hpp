// lsdtt_arcmap_d8_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Ingesting ArcMap D8 flow-direction rasters.
//
// ArcMap / ArcGIS D8 codes: E=1, SE=2, S=4, SW=8, W=16, NW=32, N=64, NE=128,
// and 0 for an outlet. lsdtt3 writes them with
// lsdtt_flowinfo::print_arcmap_d8_flowdirection (lsdtt-channel-extraction's
// write_arcmap_d8_flowdirection_raster, lsdtt-internal-drainage) and
// lsdtt-synthetic-networks writes its OCN graph that way; other programs
// (ArcGIS, TauDEM-style tools, Whitebox) exchange the same codes.
//
// lsdtt3's own D8 encoding (lsdtt_flowinfo::get_d8_flow_direction_raster,
// write_d8_flow_direction_raster) is the d8_clockwise direction 0..7 (N, NE, E,
// SE, S, SW, W, NW) of each cell's receiver and 255 (k_no_direction) for an
// outlet. The two cannot be told apart from their values (1, 2, 4 are valid in
// both), so a caller always says which one it holds.
//
// Three entry points:
//
//   lsdtt_d8_from_arcmap_d8_raster    ArcMap codes -> lsdtt3 D8 raster, on the
//                                     same grid. Cells without a direction
//                                     (mask 0, non-finite, the raster's nodata
//                                     value) stay nodata. Feeding it a raster
//                                     written by print_arcmap_d8_flowdirection
//                                     returns exactly what
//                                     get_d8_flow_direction_raster gives for the
//                                     same flow object.
//   make_flow_base_from_arcmap_d8     a flow object routed on the ArcMap codes,
//                                     no DEM needed: the valid cells are the
//                                     cells with a direction.
//   imposed_d8_directions_from_arcmap_raster
//                                     the codes for
//                                     lsdtt_flowinfo_options::imposed_d8_directions
//                                     when a DEM is also used (its elevations
//                                     for analysis): checks the grid and that
//                                     every DEM cell has a direction.
//
// Errors throw std::invalid_argument naming the first offending cell in
// row-major order: a value that is not 0 or one of the eight codes; for the
// DEM form, a grid mismatch or a DEM cell without a direction. Whether a step
// off the grid or into nodata ends at an outlet is decided by the flow object
// (boundary conditions; see lsdtt_flowinfo_options::imposed_d8_directions).
// -----------------------------------------------------------------------------

#pragma once

#include <cstdint>
#include <memory>
#include <vector>

#include "../core/lsdtt_flow_base.hpp"
#include "lsdtt_raster_cpu.hpp"

namespace lsdtt
{

// ArcMap D8 raster -> lsdtt3 D8 raster (0..7, 255 outlet; nodata where the
// input has no direction). Same grid and georeference as the input.
[[nodiscard]] lsdtt_raster_cpu lsdtt_d8_from_arcmap_d8_raster(const lsdtt_raster_cpu& arcmap);

// A flow object routed on an ArcMap D8 raster alone. The valid cells are the
// cells with a direction; options are used as given except that
// imposed_d8_directions is filled from the raster (any codes already in it are
// replaced). Elevation-based queries on the result see a constant surface.
[[nodiscard]] std::unique_ptr<lsdtt_flow_base> make_flow_base_from_arcmap_d8(
    const lsdtt_raster_cpu&        arcmap,
    lsdtt_flowinfo_options         options = lsdtt_flowinfo_options{});

struct lsdtt_imposed_d8_directions
{
    // n_rows * n_cols codes for lsdtt_flowinfo_options::imposed_d8_directions.
    std::vector<std::uint8_t> codes;
    std::int64_t n_direction_cells = 0;   // DEM cells given one of the 8 codes
    std::int64_t n_outlet_cells    = 0;   // DEM cells given 0 (outlet)
};

// The ArcMap codes as imposed_d8_directions for routing a DEM's valid cells:
// the rasters must share a grid and every DEM cell with data (mask != 0) needs
// a direction; cells where the DEM has no data are ignored (code 255).
[[nodiscard]] lsdtt_imposed_d8_directions imposed_d8_directions_from_arcmap_raster(
    const lsdtt_raster_cpu& directions,
    const lsdtt_raster_cpu& dem);

} // namespace lsdtt
