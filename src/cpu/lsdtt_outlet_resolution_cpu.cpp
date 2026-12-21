// lsdtt_outlet_resolution_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_outlet_resolution_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>

#include "lsdtt_flowinfo_cpu.hpp"
#include "lsdtt_sample_basins_cpu.hpp"

namespace lsdtt
{

std::vector<std::int64_t> resolve_outlet_flats_auto(
    const lsdtt_flow_base&           flow,
    const outlet_resolution_options& options,
    outlet_resolution_report&        report
)
{
    report = outlet_resolution_report{};
    report.from_file = false;

    std::vector<std::int64_t> all_outlets =
        get_all_basin_outlet_flats(flow, options.source_pixels_threshold);

    report.n_detected = all_outlets.size();

    if (all_outlets.empty())
    {
        throw std::runtime_error("No basin outlets found in the flow object.");
    }

    std::vector<std::int64_t> resolved;
    resolved.reserve(all_outlets.size());

    for (const std::int64_t o : all_outlets)
    {
        std::int64_t outlet = o;

        // An INTERIOR outlet drains to nodata rather than off the raster edge --
        // an island coast, for instance -- so it sits on the nodata fringe where
        // chi and drainage area are unreliable. Walking up the main stem lifts
        // it clear. Edge outlets are already fine and are left alone.
        if (options.n_pixels_move_outlet_upstream > 0 &&
            !is_flat_on_dem_edge(flow, o))
        {
            outlet = move_outlet_upstream(
                flow, o, options.n_pixels_move_outlet_upstream);
            if (outlet != o) ++report.n_moved_upstream;
        }

        // Re-check: moving upstream reduces contributing area, so an outlet that
        // qualified at its original position may not qualify here.
        if (flow.s_vector_size_unchecked(outlet) <
            static_cast<std::uint64_t>(options.source_pixels_threshold))
        {
            ++report.n_below_threshold;
            continue;
        }

        resolved.push_back(outlet);
    }

    // Two outlets can walk onto the same pixel, so de-duplicate.
    const std::size_t before = resolved.size();
    std::sort(resolved.begin(), resolved.end());
    resolved.erase(std::unique(resolved.begin(), resolved.end()), resolved.end());
    report.n_duplicates = before - resolved.size();

    if (resolved.empty())
    {
        throw std::runtime_error(
            "No basin outlets remain after the upstream move / threshold filter.");
    }

    return resolved;
}


std::vector<lsdtt_snap_result> snap_outlet_points(
    const lsdtt_flow_base&                flow,
    const std::vector<lsdtt_input_point>& points,
    const outlet_resolution_options&      options
)
{
    // The sample-basin layer's snap stage (plan_sample_basin_consolidation
    // S2/S4): one sample per point, nothing past snapping.
    const std::string& method = options.snapping_method;
    if (method != "none" && method != "expanding_square" && method != "downstream" && method != "largest_area")
        throw std::invalid_argument("basin_outlet_snapping_method must be one of none, expanding_square, "
                                    "downstream, largest_area (got '" + method + "')");
    // The core reads a negative pixel radius as "use metres"; here it is an error.
    if (options.square_snap.max_search_radius_pixels < 0 || options.square_snap.min_search_radius_pixels < 0)
        throw std::invalid_argument("basin_outlet_snap_min_search_radius_pixels and "
                                    "basin_outlet_snap_max_search_radius_pixels must be >= 0");
    std::vector<lsdtt_basin_sample> samples(points.size());
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        samples[i].point = points[i];
        samples[i].sample_id = std::to_string(points[i].point_id);
    }
    lsdtt_sample_basin_options so;
    so.snapping_method = method;
    // A threshold of 0 and of 1 pixel select the same cells (every cell
    // drains at least itself); the core asks for >= 1.
    so.channel_threshold_pixels = std::max<std::uint64_t>(
        1, method == "downstream" ? options.downstream_snap.contributing_pixels_threshold
                                  : options.square_snap.contributing_pixels_threshold);
    so.snap_max_distance_pixels = options.square_snap.max_search_radius_pixels;
    so.snap_min_search_radius_pixels = options.square_snap.min_search_radius_pixels;
    const lsdtt_sample_basins_result res =
        snap_sample_basin_outlets(flow, basin_sample_pointers(samples), so, lsdtt_sample_basin_pass{});
    std::vector<lsdtt_snap_result> out(points.size());
    for (std::size_t i = 0; i < points.size(); ++i) out[i] = res.basins[i].snap;
    return out;
}


namespace
{
const char* point_status_name(lsdtt_point_input_status st)
{
    switch (st)
    {
        case lsdtt_point_input_status::success:                     return "success";
        case lsdtt_point_input_status::outside_raster_extent:       return "outside_raster_extent";
        case lsdtt_point_input_status::coordinate_transform_failed: return "coordinate_transform_failed";
        case lsdtt_point_input_status::unsupported_geometry_type:   return "unsupported_geometry_type";
        case lsdtt_point_input_status::empty_geometry:              return "empty_geometry";
        case lsdtt_point_input_status::missing_source_crs:          return "missing_source_crs";
    }
    return "unknown";
}
} // namespace

void write_outlet_snap_csv(
    const std::string&                    path,
    const lsdtt_flow_base&                flow,
    const std::vector<lsdtt_input_point>& points,
    const std::vector<lsdtt_snap_result>& snaps,
    const std::string&                    snapping_method
)
{
    if (!snaps.empty() && snaps.size() != points.size())
        throw std::invalid_argument("write_outlet_snap_csv: the snap results and the points differ in size");
    std::ofstream out(path);
    if (!out) throw std::runtime_error("cannot write the basin outlet snap report: " + path);
    const lsdtt_raster_meta& meta = flow.meta();
    const double dx = flow.cell_size();
    out << std::setprecision(10);
    out << "point_id,original_x,original_y,original_is_longitude_latitude,x,y,point_status,input_row,"
           "input_col,snapping_method,outcome,snap_status,snapped_row,snapped_col,snapped_x,snapped_y,"
           "snap_distance_m,search_radius_pixels,downstream_steps,input_contributing_pixels,"
           "snapped_contributing_pixels\n";
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        const lsdtt_input_point& p = points[i];
        const bool on_grid = p.status == lsdtt_point_input_status::success;
        out << p.point_id << ',';
        if (p.has_original_coordinates) out << p.original_x << ',' << p.original_y << ',';
        else out << ",,";
        out << (p.original_coordinates_are_longitude_latitude ? "true" : "false") << ',';
        if (on_grid) out << p.x << ',' << p.y << ',';
        else out << ",,";
        out << point_status_name(p.status) << ',';
        if (on_grid) out << p.row << ',' << p.col << ',';
        else out << ",,";
        out << snapping_method << ',';
        if (!on_grid)
        {
            out << "not_on_grid,,,,,,,,,,\n";
            continue;
        }
        if (snaps.empty())
        {
            out << "not_snapped,,,,,,,,,,\n";
            continue;
        }
        const lsdtt_snap_result& s = snaps[i];
        const bool ok = s.status == lsdtt_snap_status::success;
        out << (ok ? "snapped" : "snap_failed") << ',' << snap_status_to_string(s.status) << ',';
        if (ok)
        {
            const double sx = meta.x_min + (s.snapped_col + 0.5) * dx;
            const double sy = meta.y_min + (meta.n_rows - s.snapped_row - 0.5) * dx;
            out << s.snapped_row << ',' << s.snapped_col << ',' << sx << ',' << sy << ','
                << std::hypot(sx - p.x, sy - p.y) << ',';
        }
        else
            out << ",,,,,";
        if (s.search_radius_pixels >= 0) out << s.search_radius_pixels;
        out << ',';
        if (s.downstream_steps >= 0) out << s.downstream_steps;
        out << ',' << s.input_contributing_pixels << ',';
        if (ok) out << s.snapped_contributing_pixels;
        out << '\n';
    }
    if (!out) throw std::runtime_error("writing the basin outlet snap report failed: " + path);
}


std::vector<std::int64_t> resolve_outlet_flats_from_file(
    const lsdtt_raster_cpu&          dem,
    const lsdtt_flow_base&           flow,
    const std::string&               outlet_file_path,
    const outlet_resolution_options& options,
    outlet_resolution_report&        report
)
{
    report = outlet_resolution_report{};
    report.from_file = true;

    std::vector<lsdtt_input_point> requested =
        load_points_in_raster_crs(outlet_file_path, dem.get_meta());

    if (requested.empty())
    {
        throw std::runtime_error("Outlet file contained no usable points.");
    }

    for (const lsdtt_input_point& pt : requested)
    {
        switch (pt.status)
        {
            case lsdtt_point_input_status::coordinate_transform_failed:
                ++report.input_summary.transform_failed;   break;
            case lsdtt_point_input_status::unsupported_geometry_type:
                ++report.input_summary.unsupported_geom;   break;
            case lsdtt_point_input_status::outside_raster_extent:
                ++report.input_summary.outside_raster;     break;
            case lsdtt_point_input_status::empty_geometry:
                ++report.input_summary.empty_geometry;     break;
            case lsdtt_point_input_status::missing_source_crs:
                ++report.input_summary.missing_source_crs; break;
            default: break;
        }
    }

    const std::vector<lsdtt_snap_result> snapped = snap_outlet_points(flow, requested, options);
    std::vector<std::int64_t> outlet_flats;
    outlet_flats.reserve(requested.size());
    for (std::size_t i = 0; i < requested.size(); ++i)
    {
        if (snapped[i].status != lsdtt_snap_status::success)
            report.unsnappable_point_ids.push_back(requested[i].point_id);
        else
            outlet_flats.push_back(snapped[i].snapped_flat);
    }

    if (outlet_flats.empty())
    {
        throw std::runtime_error(
            "No valid outlet flats were produced from the outlet file.");
    }

    return outlet_flats;
}

} // namespace lsdtt
