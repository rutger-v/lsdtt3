// lsdtt_kd_tree_3d.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// A lightweight exact 3D k-d tree for a fixed set of valid points.
//
// This utility owns no point data: it stores a reference to the caller's
// std::vector and returns source indices. The vector must outlive the index and
// must not be modified while the index is in use. Raster validity filtering
// belongs to the caller, not this generic index.
// -----------------------------------------------------------------------------

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace lsdtt
{

struct point3d
{
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    double operator[](std::size_t axis) const noexcept
    {
        return axis == 0 ? x : (axis == 1 ? y : z);
    }
};

class kd_tree_3d
{
public:
    struct neighbour
    {
        std::size_t index = 0;
        double distance_squared = std::numeric_limits<double>::infinity();
    };

    explicit kd_tree_3d(const std::vector<point3d>& points)
        : points_(points), order_(points.size())
    {
        for (const point3d& point : points_)
        {
            if (!std::isfinite(point.x) || !std::isfinite(point.y) ||
                !std::isfinite(point.z))
                throw std::invalid_argument(
                    "kd_tree_3d points must have finite coordinates");
        }
        std::iota(order_.begin(), order_.end(), std::size_t{0});
        nodes_.reserve(points.size());
        root_ = build(0, order_.size(), 0);
    }

    [[nodiscard]] bool empty() const noexcept { return points_.empty(); }
    [[nodiscard]] std::size_t size() const noexcept { return points_.size(); }

    // Return up to k nearest point indices, excluding exclude_index if present.
    // Results are ordered by increasing squared Euclidean distance, then by
    // increasing source index for deterministic ties.
    [[nodiscard]] std::vector<neighbour> nearest(
        const point3d& query,
        std::size_t k = 1,
        std::size_t exclude_index = no_exclusion) const
    {
        validate_query(query);
        if (k == 0 || points_.empty()) return {};

        const std::size_t available = points_.size() -
            ((exclude_index < points_.size()) ? 1u : 0u);
        k = std::min(k, available);
        if (k == 0) return {};

        std::vector<neighbour> best;
        best.reserve(k);
        search(root_, query, k, exclude_index, best);
        return best;
    }

    // Return indices within a Euclidean radius, ordered by source index.
    [[nodiscard]] std::vector<std::size_t> radius_search(
        const point3d& query, double radius) const
    {
        validate_query(query);
        if (!std::isfinite(radius) || radius < 0.0)
            throw std::invalid_argument(
                "kd_tree_3d search radius must be finite and non-negative");
        std::vector<std::size_t> result;
        radius_search(root_, query, radius * radius, result);
        std::sort(result.begin(), result.end());
        return result;
    }

    // Return up to k nearest indices excluding every point at exactly the same
    // coordinates as excluded_index. Useful when duplicate raster samples
    // represent the same geometric surface location.
    [[nodiscard]] std::vector<neighbour> nearest_excluding_location(
        const point3d& query,
        std::size_t k,
        std::size_t excluded_index) const
    {
        validate_query(query);
        if (excluded_index >= points_.size())
            return nearest(query, k);
        if (k == 0 || points_.empty()) return {};

        std::vector<neighbour> best;
        best.reserve(std::min(k, points_.size()));
        search_excluding_location(root_, query, k, points_[excluded_index], best);
        return best;
    }

    static constexpr std::size_t no_exclusion =
        std::numeric_limits<std::size_t>::max();

private:
    struct node
    {
        std::size_t point_index = 0;
        int left = -1;
        int right = -1;
        std::uint8_t axis = 0;
    };

    static double distance_squared(const point3d& a, const point3d& b) noexcept
    {
        const double dx = a.x - b.x;
        const double dy = a.y - b.y;
        const double dz = a.z - b.z;
        return dx * dx + dy * dy + dz * dz;
    }

    static bool less_on_axis(const point3d& a, const point3d& b,
                             std::size_t axis, std::size_t ia,
                             std::size_t ib) noexcept
    {
        if (a[axis] < b[axis]) return true;
        if (a[axis] > b[axis]) return false;
        return ia < ib;
    }

    int build(std::size_t begin, std::size_t end, std::size_t depth)
    {
        if (begin >= end) return -1;
        const std::size_t axis = depth % 3;
        const std::size_t middle = begin + (end - begin) / 2;
        std::nth_element(order_.begin() + static_cast<std::ptrdiff_t>(begin),
                         order_.begin() + static_cast<std::ptrdiff_t>(middle),
                         order_.begin() + static_cast<std::ptrdiff_t>(end),
            [&](std::size_t a, std::size_t b)
            {
                return less_on_axis(points_[a], points_[b], axis, a, b);
            });

        const int current = static_cast<int>(nodes_.size());
        nodes_.push_back(node{order_[middle], -1, -1,
                              static_cast<std::uint8_t>(axis)});
        const int left = build(begin, middle, depth + 1);
        const int right = build(middle + 1, end, depth + 1);
        nodes_[static_cast<std::size_t>(current)].left = left;
        nodes_[static_cast<std::size_t>(current)].right = right;
        return current;
    }

    void search(int node_index, const point3d& query, std::size_t k,
                std::size_t exclude_index,
                std::vector<neighbour>& best) const
    {
        if (node_index < 0) return;
        const node& current = nodes_[static_cast<std::size_t>(node_index)];
        const point3d& point = points_[current.point_index];
        const double d2 = distance_squared(query, point);
        if (current.point_index != exclude_index)
        {
            const neighbour candidate{current.point_index, d2};
            auto position = std::lower_bound(best.begin(), best.end(), candidate,
                [](const neighbour& a, const neighbour& b)
                {
                    return a.distance_squared < b.distance_squared ||
                        (a.distance_squared == b.distance_squared &&
                         a.index < b.index);
                });
            if (position != best.end() || best.size() < k)
            {
                best.insert(position, candidate);
                if (best.size() > k) best.pop_back();
            }
        }

        const std::size_t axis = current.axis;
        const double delta = query[axis] - point[axis];
        const int near_child = delta <= 0.0 ? current.left : current.right;
        const int far_child = delta <= 0.0 ? current.right : current.left;
        search(near_child, query, k, exclude_index, best);

        const double worst = best.size() < k
            ? std::numeric_limits<double>::infinity()
            : best.back().distance_squared;
        if (delta * delta <= worst)
            search(far_child, query, k, exclude_index, best);
    }

    void search_excluding_location(
        int node_index, const point3d& query, std::size_t k,
        const point3d& excluded_point, std::vector<neighbour>& best) const
    {
        if (node_index < 0) return;
        const node& current = nodes_[static_cast<std::size_t>(node_index)];
        const point3d& point = points_[current.point_index];
        const double d2 = distance_squared(query, point);
        if (point.x != excluded_point.x || point.y != excluded_point.y ||
            point.z != excluded_point.z)
        {
            const neighbour candidate{current.point_index, d2};
            auto position = std::lower_bound(best.begin(), best.end(), candidate,
                [](const neighbour& a, const neighbour& b)
                {
                    return a.distance_squared < b.distance_squared ||
                        (a.distance_squared == b.distance_squared &&
                         a.index < b.index);
                });
            if (position != best.end() || best.size() < k)
            {
                best.insert(position, candidate);
                if (best.size() > k) best.pop_back();
            }
        }

        const std::size_t axis = current.axis;
        const double delta = query[axis] - point[axis];
        const int near_child = delta <= 0.0 ? current.left : current.right;
        const int far_child = delta <= 0.0 ? current.right : current.left;
        search_excluding_location(near_child, query, k, excluded_point, best);

        const double worst = best.size() < k
            ? std::numeric_limits<double>::infinity()
            : best.back().distance_squared;
        if (delta * delta <= worst)
            search_excluding_location(far_child, query, k, excluded_point, best);
    }

    void radius_search(int node_index, const point3d& query,
                       double radius_squared,
                       std::vector<std::size_t>& result) const
    {
        if (node_index < 0) return;
        const node& current = nodes_[static_cast<std::size_t>(node_index)];
        const point3d& point = points_[current.point_index];
        if (distance_squared(query, point) <= radius_squared)
            result.push_back(current.point_index);

        const double delta = query[current.axis] - point[current.axis];
        const int near_child = delta <= 0.0 ? current.left : current.right;
        const int far_child = delta <= 0.0 ? current.right : current.left;
        radius_search(near_child, query, radius_squared, result);
        if (delta * delta <= radius_squared)
            radius_search(far_child, query, radius_squared, result);
    }

    static void validate_query(const point3d& query)
    {
        if (!std::isfinite(query.x) || !std::isfinite(query.y) ||
            !std::isfinite(query.z))
            throw std::invalid_argument(
                "kd_tree_3d query coordinates must be finite");
    }

    const std::vector<point3d>& points_;
    std::vector<std::size_t> order_;
    std::vector<node> nodes_;
    int root_ = -1;
};

} // namespace lsdtt
