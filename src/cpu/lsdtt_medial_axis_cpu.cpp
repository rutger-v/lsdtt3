// lsdtt_medial_axis_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_medial_axis_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include "../utils/lsdtt_raster_geometry.hpp"

namespace lsdtt
{
namespace
{

double dot(const point3d& a, const point3d& b) noexcept
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

point3d subtract(const point3d& a, const point3d& b) noexcept
{
    return point3d{a.x - b.x, a.y - b.y, a.z - b.z};
}

double norm(const point3d& a) noexcept
{
    return std::sqrt(dot(a, a));
}

double clamped_cosine(const point3d& a, const point3d& b)
{
    const double denominator = norm(a) * norm(b);
    if (!(denominator > 0.0) || !std::isfinite(denominator))
        return std::numeric_limits<double>::quiet_NaN();
    return std::clamp(dot(a, b) / denominator, -1.0, 1.0);
}

double angle_between(const point3d& a, const point3d& b)
{
    const double cosine = clamped_cosine(a, b);
    return std::isfinite(cosine)
        ? std::acos(cosine)
        : std::numeric_limits<double>::quiet_NaN();
}

struct ball_result
{
    point3d center;
    double radius = 0.0;
    std::size_t neighbour_cell = 0;
};

bool shrink_ball_at_cell(
    const std::vector<point3d>& points,
    const std::vector<point3d>& normals,
    const std::vector<std::size_t>& point_cells,
    const kd_tree_3d& tree,
    std::size_t point_index,
    const medial_axis_options& options,
    ball_result& result)
{
    const point3d& p = points[point_index];
    const point3d& normal = normals[point_index];
    double radius_previous = options.initial_radius_metres;
    std::size_t neighbour_previous = kd_tree_3d::no_exclusion;
    point3d q_next{};
    point3d center_next{};
    std::size_t neighbour_next = kd_tree_3d::no_exclusion;
    double radius = options.initial_radius_metres;
    int iteration = 0;
    bool stopped_on_radius_limit = false;
    bool converged_or_stopped = false;

    for (; iteration <= options.max_iterations; ++iteration)
    {
        if (iteration > 0)
        {
            neighbour_previous = neighbour_next;
        }

        const point3d center{
            p.x - normal.x * radius_previous,
            p.y - normal.y * radius_previous,
            p.z - normal.z * radius_previous};
        const std::vector<kd_tree_3d::neighbour> candidates =
            tree.nearest_excluding_location(center, 1, point_index);
        if (candidates.empty()) return false;

        neighbour_next = candidates.front().index;
        q_next = points[neighbour_next];
        const point3d p_minus_q = subtract(p, q_next);
        const double distance = norm(p_minus_q);
        if (!(distance > 0.0) || !std::isfinite(distance)) return false;

        // Interior balls lie below the terrain surface. With the upward
        // normal, q must be on the side opposite the normal from p, so
        // dot(n, p-q) is strictly positive. Reject the opposite side rather
        // than taking an absolute radius (which would accept exterior balls).
        const double normal_projection = dot(normal, p_minus_q);
        if (!std::isfinite(normal_projection) ||
            normal_projection < 1e-14 * distance)
            return false;

        radius = distance * distance / (2.0 * normal_projection);
        if (!std::isfinite(radius)) return false;
        if (radius >= options.initial_radius_metres)
        {
            radius = options.initial_radius_metres;
            stopped_on_radius_limit = true;
            break;
        }

        center_next = point3d{
            p.x - normal.x * radius,
            p.y - normal.y * radius,
            p.z - normal.z * radius};

        if (iteration > 0 && options.denoise_degrees > 0.0 &&
            radius > distance)
        {
            const double angle = angle_between(
                subtract(p, center_next), subtract(q_next, center_next));
            if (std::isfinite(angle) && angle <
                options.denoise_degrees * (std::acos(-1.0) / 180.0))
            {
                if (iteration < 2)
                {
                    radius = options.initial_radius_metres;
                    stopped_on_radius_limit = true;
                    break;
                }
                radius = radius_previous;
                center_next = point3d{
                    p.x - normal.x * radius,
                    p.y - normal.y * radius,
                    p.z - normal.z * radius};
                neighbour_next = neighbour_previous;
                if (neighbour_next == kd_tree_3d::no_exclusion) return false;
                break;
            }
        }

        if (iteration == 0 && options.detect_planar_degrees > 0.0 &&
            radius > distance)
        {
            const double angle = angle_between(
                subtract(p, center_next), subtract(q_next, center_next));
            if (std::isfinite(angle) && angle <
                options.detect_planar_degrees * (std::acos(-1.0) / 180.0))
            {
                radius = options.initial_radius_metres;
                stopped_on_radius_limit = true;
                break;
            }
        }

        const double radius_change = std::abs(radius_previous - radius);
        if (radius_change < options.radius_convergence_metres)
        {
            converged_or_stopped = true;
            break;
        }
        radius_previous = radius;
        if (iteration == options.max_iterations)
        {
            // Keep the last finite estimate when the safety cap is reached.
            converged_or_stopped = true;
            break;
        }
    }

    if (stopped_on_radius_limit || !converged_or_stopped ||
        !(radius < options.initial_radius_metres) ||
        neighbour_next == kd_tree_3d::no_exclusion)
        return false;

    result.center = center_next;
    result.radius = radius;
    result.neighbour_cell = point_cells[neighbour_next];
    return true;
}

void validate_options(const medial_axis_options& options)
{
    if (!(options.initial_radius_metres > 0.0) ||
        !std::isfinite(options.initial_radius_metres))
        throw std::invalid_argument(
            "initial_radius_metres must be positive and finite");
    if (!(options.radius_convergence_metres > 0.0) ||
        !std::isfinite(options.radius_convergence_metres))
        throw std::invalid_argument(
            "radius_convergence_metres must be positive and finite");
    if (options.detect_planar_degrees < 0.0 ||
        options.detect_planar_degrees >= 180.0 ||
        !std::isfinite(options.detect_planar_degrees))
        throw std::invalid_argument(
            "detect_planar_degrees must be finite and in [0, 180)");
    if (options.denoise_degrees < 0.0 || options.denoise_degrees >= 180.0 ||
        !std::isfinite(options.denoise_degrees))
        throw std::invalid_argument(
            "denoise_degrees must be finite and in [0, 180)");
    if (options.max_iterations < 0)
        throw std::invalid_argument("max_iterations must be non-negative");
}

void validate_aligned_raster(const lsdtt_raster_cpu& reference,
                             const lsdtt_raster_cpu& candidate,
                             const char* name)
{
    const auto& a = reference.get_meta();
    const auto& b = candidate.get_meta();
    if (reference.empty() || candidate.empty() ||
        a.n_rows != b.n_rows || a.n_cols != b.n_cols ||
        a.x_min != b.x_min || a.y_min != b.y_min ||
        a.cell_size != b.cell_size || a.crs_wkt != b.crs_wkt ||
        reference.get_data().size() != candidate.get_data().size() ||
        reference.get_mask().size() != candidate.get_mask().size())
        throw std::invalid_argument(std::string(name) +
                                    " raster must match the DEM grid");
}

} // namespace

medial_axis_result compute_interior_medial_axis(
    const lsdtt_raster_cpu& dem,
    const lsdtt_raster_cpu& dzdx,
    const lsdtt_raster_cpu& dzdy,
    const medial_axis_options& options)
{
    validate_options(options);
    if (dem.empty()) throw std::invalid_argument("DEM raster is empty");
    dem.get_meta().check_projected_metres();
    validate_aligned_raster(dem, dzdx, "dzdx");
    validate_aligned_raster(dem, dzdy, "dzdy");

    const auto& z = dem.get_data();
    const auto& dem_mask = dem.get_mask();
    const auto& p_data = dzdx.get_data();
    const auto& q_data = dzdy.get_data();
    const auto& gradient_mask_x = dzdx.get_mask();
    const auto& gradient_mask_y = dzdy.get_mask();
    const auto& meta = dem.get_meta();

    std::vector<point3d> points;
    std::vector<point3d> normals;
    std::vector<std::size_t> point_cells;
    const std::size_t cell_count = z.size();
    points.reserve(cell_count);
    normals.reserve(cell_count);
    point_cells.reserve(cell_count);

    for (int row = 0; row < meta.n_rows; ++row)
    {
        for (int col = 0; col < meta.n_cols; ++col)
        {
            const std::size_t cell = static_cast<std::size_t>(row) *
                                     static_cast<std::size_t>(meta.n_cols) +
                                     static_cast<std::size_t>(col);
            if (dem_mask[cell] == 0u || gradient_mask_x[cell] == 0u ||
                gradient_mask_y[cell] == 0u)
                continue;
            const double px = p_data[cell];
            const double qy = q_data[cell];
            const double elevation = z[cell];
            if (meta.is_nodata(elevation) ||
                dzdx.get_meta().is_nodata(px) ||
                dzdy.get_meta().is_nodata(qy) ||
                !std::isfinite(px) || !std::isfinite(qy) ||
                !std::isfinite(elevation))
                continue;

            const double normal_length = std::sqrt(px * px + qy * qy + 1.0);
            points.push_back(point3d{
                cell_centre_x(meta, col), cell_centre_y(meta, row),
                elevation});
            normals.push_back(point3d{
                -px / normal_length, -qy / normal_length, 1.0 / normal_length});
            point_cells.push_back(cell);
        }
    }

    medial_axis_result result;
    result.valid_surface_cells = points.size();
    if (points.size() < 2)
    {
        result.rejected_surface_cells = points.size();
        return result;
    }

    const kd_tree_3d tree(points);
    result.points.reserve(points.size());
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        ball_result ball;
        if (!shrink_ball_at_cell(points, normals, point_cells, tree, i,
                                 options, ball))
        {
            ++result.rejected_surface_cells;
            continue;
        }
        result.points.push_back(medial_axis_point{
            ball.center, ball.radius, point_cells[i], ball.neighbour_cell});
    }
    return result;
}

} // namespace lsdtt
