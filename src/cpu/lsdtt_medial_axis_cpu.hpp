// lsdtt_medial_axis_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Interior shrinking-ball medial-axis analysis on a raster DEM.
// -----------------------------------------------------------------------------

#pragma once

#include <cstddef>
#include <vector>

#include "lsdtt_raster_cpu.hpp"
#include "../utils/lsdtt_kd_tree_3d.hpp"

namespace lsdtt
{

struct medial_axis_options
{
    double initial_radius_metres = 1500.0;
    double detect_planar_degrees = 10.0;
    double denoise_degrees = 8.0;
    double radius_convergence_metres = 0.005;
    int max_iterations = 30;
};

struct medial_axis_point
{
    point3d center;
    double radius_metres = 0.0;
    std::size_t source_cell = 0;
    point3d source_surface_point;
    std::size_t neighbour_cell = 0;
};

struct medial_axis_ridge_point
{
    point3d surface_point;
    double radius_largest_metres = 0.0;
    std::vector<double> radii_metres;
    std::size_t count = 0;
};

struct medial_axis_result
{
    std::vector<medial_axis_point> points;
    std::size_t valid_surface_cells = 0;
    std::size_t rejected_surface_cells = 0;
};

// Compute interior medial balls from a DEM and upward unit normals derived
// from a direct-polyfit gradient field. Normals are supplied as aligned
// eastward and northward gradient rasters (dz/dx and dz/dy); the upward normal
// is formed internally. Only cells valid in the DEM and both gradient rasters
// are considered. Returned cell indices refer to row-major DEM storage.
[[nodiscard]] medial_axis_result compute_interior_medial_axis(
    const lsdtt_raster_cpu& dem,
    const lsdtt_raster_cpu& dzdx,
    const lsdtt_raster_cpu& dzdy,
    const medial_axis_options& options = {});

// Project interior MAT centers to the closest valid DEM cell-center sample
// using the p-q perpendicular-line method from MAT_ridge_point_detection.py.
// Returns one record per selected surface cell, aggregating all contributing
// medial-ball radii in input point order.
[[nodiscard]] std::vector<medial_axis_ridge_point>
project_interior_medial_axis_to_dem_cells(
    const lsdtt_raster_cpu& dem,
    const std::vector<medial_axis_point>& medial_points);

} // namespace lsdtt
