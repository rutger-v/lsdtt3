// lsdtt_outlet_dem_sizing_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_outlet_dem_sizing_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <sstream>
#include <stdexcept>

#include "../core/lsdtt_vector_utils.hpp"
#include "../utils/lsdtt_raster_geometry.hpp"
#include "lsdtt_flowinfo_cpu.hpp"
#include "lsdtt_raster_flow_preprocessing_cpu.hpp"

namespace lsdtt {

namespace {

constexpr double k_km_per_degree = 111.32;

double cos_latitude(double latitude)
{
    return std::max(1.0e-6, std::fabs(std::cos(latitude * 3.14159265358979323846 / 180.0)));
}

void clip_to_globe(lsdtt_lonlat_box& b)
{
    b.west = std::max(b.west, -180.0);
    b.east = std::min(b.east, 180.0);
    b.south = std::max(b.south, -90.0);
    b.north = std::min(b.north, 90.0);
}

bool has_area(const lsdtt_sizing_outlet& p)
{
    return std::isfinite(p.reported_area_km2) && p.reported_area_km2 > 0.0;
}

double snap_radius_m(const lsdtt_sizing_outlet& p, const lsdtt_sample_basin_options& s)
{
    const bool coarse = s.coarse_coordinate_decimals >= 0 && p.coordinate_decimals >= 0 &&
                        p.coordinate_decimals <= s.coarse_coordinate_decimals;
    return coarse ? s.coarse_snap_max_distance_m : s.snap_max_distance_m;
}

} // namespace

void check_outlet_dem_sizing_options(const lsdtt_outlet_dem_sizing_options& o)
{
    const auto need = [](bool ok, const char* text) { if (!ok) throw std::invalid_argument(text); };
    need(std::isfinite(o.area_factor) && o.area_factor > 0.0, "outlet_box_area_factor must be > 0");
    need(std::isfinite(o.min_half_width_km) && o.min_half_width_km > 0.0,
         "outlet_box_min_half_width_km must be > 0");
    need(std::isfinite(o.no_area_half_width_km) && o.no_area_half_width_km > 0.0,
         "prefetch_initial_radius_km must be > 0");
    need(std::isfinite(o.coarse_min_area_km2) && o.coarse_min_area_km2 >= 0.0,
         "outlet_coarse_locate_min_area_km2 must be >= 0 (0 = never use the coarse grid)");
    need(std::isfinite(o.coarse_grid_spacing_m) && o.coarse_grid_spacing_m > 0.0,
         "outlet_coarse_locate_grid_spacing must be > 0");
    need(std::isfinite(o.final_grid_spacing_m) && o.final_grid_spacing_m > 0.0, "grid_spacing must be > 0");
    need(std::isfinite(o.expand_factor) && o.expand_factor > 1.0, "prefetch_expand_factor must be > 1");
    need(o.max_passes >= 1, "prefetch_max_iters must be >= 1");
    need(o.edge_buffer_pixels >= 1, "prefetch_edge_buffer_pixels must be >= 1");
    check_sample_basin_options(o.snapping);
}

double first_half_width_km(const lsdtt_sizing_outlet& p, const lsdtt_outlet_dem_sizing_options& o)
{
    if (!has_area(p)) return o.no_area_half_width_km;
    return std::max(o.min_half_width_km,
                    o.area_factor * std::sqrt(p.reported_area_km2) + snap_radius_m(p, o.snapping) / 1000.0);
}

lsdtt_lonlat_box box_around_point(double longitude, double latitude, double half_width_km)
{
    const double d_lat = half_width_km / k_km_per_degree;
    const double d_lon = d_lat / cos_latitude(latitude);
    lsdtt_lonlat_box b{longitude - d_lon, latitude - d_lat, longitude + d_lon, latitude + d_lat};
    clip_to_globe(b);
    return b;
}

bool widen_reached_sides(lsdtt_lonlat_box& box, const lsdtt_outlet_basin_extent& basin,
                         double longitude, double latitude, double factor)
{
    const lsdtt_lonlat_box before = box;
    if (basin.reaches_west)  box.west  = longitude - factor * (longitude - box.west);
    if (basin.reaches_east)  box.east  = longitude + factor * (box.east - longitude);
    if (basin.reaches_south) box.south = latitude - factor * (latitude - box.south);
    if (basin.reaches_north) box.north = latitude + factor * (box.north - latitude);
    clip_to_globe(box);
    return box.west < before.west || box.east > before.east || box.south < before.south ||
           box.north > before.north;
}

namespace
{
// fill_pits looks for nodata exits only when a cell inside the outermost ring
// is nodata. A warped DEM can have its nodata in that ring alone; the cells
// beside it would then be no exits and be filled as a closed basin. One more
// ring of nodata around such a DEM moves the old ring inside.
lsdtt_raster_cpu with_edge_nodata_inside(const lsdtt_raster_cpu& dem)
{
    const lsdtt_raster_meta& old = dem.get_meta();
    const auto& z = dem.get_data_array();
    const auto& valid = dem.get_mask_array();
    bool edge_nodata = false;
    for (int c = 0; c < old.n_cols && !edge_nodata; ++c)
        edge_nodata = valid(0, c) == 0 || valid(old.n_rows - 1, c) == 0;
    for (int r = 0; r < old.n_rows && !edge_nodata; ++r)
        edge_nodata = valid(r, 0) == 0 || valid(r, old.n_cols - 1) == 0;
    if (!edge_nodata) return dem;

    lsdtt_raster_meta meta = old;
    meta.n_rows += 2;
    meta.n_cols += 2;
    meta.x_min -= meta.cell_size;
    meta.y_min -= meta.cell_size;
    const std::size_t n = static_cast<std::size_t>(meta.n_rows) * static_cast<std::size_t>(meta.n_cols);
    std::vector<float> data(n, static_cast<float>(meta.no_data_value));
    std::vector<std::uint8_t> mask(n, 0);
    for (int r = 0; r < old.n_rows; ++r)
        for (int c = 0; c < old.n_cols; ++c)
        {
            const std::size_t i = static_cast<std::size_t>(r + 1) * meta.n_cols + c + 1;
            data[i] = z(r, c);
            mask[i] = valid(r, c);
        }
    return lsdtt_raster_cpu(std::move(data), std::move(mask), meta);
}
} // namespace

struct lsdtt_outlet_basin_dem::impl
{
    lsdtt_lonlat_box requested;
    lsdtt_raster_meta meta;
    std::unique_ptr<lsdtt_flow_base> flow;
    lsdtt_array2d_u8 mask;
    lsdtt_coordinate_transform to_dem, to_lonlat;
};

lsdtt_outlet_basin_dem::lsdtt_outlet_basin_dem(const lsdtt_raster_cpu& raw, const lsdtt_lonlat_box& requested,
                                               int n_threads)
    : m(std::make_unique<impl>())
{
    const lsdtt_raster_cpu dem = with_edge_nodata_inside(raw);
    m->requested = requested;
    m->meta = dem.get_meta();
    if (m->meta.crs_wkt.empty()) throw std::runtime_error("the DEM has no projection");
    m->to_dem = lsdtt_coordinate_transform::from_source_epsg(4326, m->meta.crs_wkt);
    m->to_lonlat = lsdtt_coordinate_transform::from_epsg(m->meta.crs_wkt, 4326);

    // A pit in the raw DEM would cut the basin short, so fill before routing,
    // as the analysis CLIs do.
    const lsdtt_raster_cpu filled = fill_pits(dem, 0.0001f, n_threads);
    m->mask = filled.get_mask_array();
    lsdtt_flowinfo_options fo;
    fo.boundary_conditions = "oooo";
    fo.interior_nodata_is_outlet = true;
    fo.build_topological_order = true;
    fo.build_s_vector = true;
    fo.n_threads = n_threads;
    m->flow = make_flow_base(filled.get_data_array(), filled.get_mask_array(), filled.get_meta(), fo);
}

lsdtt_outlet_basin_dem::~lsdtt_outlet_basin_dem() = default;

lsdtt_outlet_basin_extent lsdtt_outlet_basin_dem::measure(const lsdtt_sizing_outlet& p,
                                                          const lsdtt_outlet_dem_sizing_options& o) const
{
    lsdtt_outlet_basin_extent out;
    const lsdtt_raster_meta& meta = m->meta;
    const double dx = meta.cell_size;

    lsdtt_basin_sample sample;
    double x = p.longitude, y = p.latitude;
    m->to_dem.transform_in_place(x, y);
    const double col = std::floor((x - meta.x_min) / dx);
    const double row = std::floor((meta.y_max() - y) / dx);
    if (col >= 0.0 && col < meta.n_cols && row >= 0.0 && row < meta.n_rows)
    {
        sample.point.status = lsdtt_point_input_status::success;
        sample.point.row = static_cast<int>(row);
        sample.point.col = static_cast<int>(col);
    }
    sample.point.x = x;
    sample.point.y = y;
    sample.coordinate_decimals = p.coordinate_decimals;
    if (has_area(p)) sample.reported_area_m2 = p.reported_area_km2 * 1.0e6;

    lsdtt_sample_basin_options snapping = o.snapping;
    if (has_area(p))
    {
        const double half = std::floor(0.5 * sample.reported_area_m2 / (dx * dx));
        snapping.channel_threshold_pixels = static_cast<std::uint64_t>(
            std::max(1.0, std::min(half, static_cast<double>(snapping.channel_threshold_pixels))));
    }
    lsdtt_sample_basins_result snapped =
        snap_sample_basin_outlets(*m->flow, {&sample}, snapping, lsdtt_sample_basin_pass{});
    std::string snap_failure;
    if (snapped.basins.front().outlet_flat < 0)
    {
        // No channel of that size here. The box may have cut the basin off, so
        // look at the largest stream near the outlet: if its basin reaches a
        // side the box is too small, otherwise there is no such channel.
        snap_failure = sample.status_detail;
        sample.status.clear();
        sample.status_detail.clear();
        snapping.snapping_method = "largest_area";
        snapping.channel_threshold_pixels = 1;
        snapped = snap_sample_basin_outlets(*m->flow, {&sample}, snapping, lsdtt_sample_basin_pass{});
    }
    const lsdtt_sample_basin& b = snapped.basins.front();
    if (b.outlet_flat < 0)
    {
        out.status = "not_snapped";
        out.detail = snap_failure;
        return out;
    }
    out.snap_distance_m = b.snap_distance_m;
    out.dem_area_km2 = b.dem_area_m2 / 1.0e6;
    out.snapped_longitude = b.snapped_x;
    out.snapped_latitude = b.snapped_y;
    m->to_lonlat.transform_in_place(out.snapped_longitude, out.snapped_latitude);

    // The basin's box, and the sides it reaches. A pixel next to the edge of
    // the data reaches a side only if that side of the requested box is
    // there: a warped DEM has slanted nodata margins along its sides, while
    // nodata further in is the sea.
    const int k = o.edge_buffer_pixels;
    const double near_lat = (k + 2) * dx / (1000.0 * k_km_per_degree);
    lsdtt_lonlat_box& bb = out.basin_box;
    bb = {180.0, 90.0, -180.0, -90.0};
    const auto include = [&](double lon, double lat)
    {
        bb.west = std::min(bb.west, lon);
        bb.east = std::max(bb.east, lon);
        bb.south = std::min(bb.south, lat);
        bb.north = std::max(bb.north, lat);
    };
    const auto no_data = [&](int r, int c)
    {
        return r < 0 || c < 0 || r >= meta.n_rows || c >= meta.n_cols || m->mask(r, c) == 0;
    };
    for (const std::int64_t flat : m->flow->upslope_nodes(b.outlet_flat))
    {
        const int r = static_cast<int>(flat / meta.n_cols);
        const int c = static_cast<int>(flat % meta.n_cols);
        bool data_edge = false, basin_edge = false;
        for (int dr = -1; dr <= 1 && !data_edge; ++dr)
            for (int dc = -1; dc <= 1 && !data_edge; ++dc)
                data_edge = no_data(r + dr * k, c + dc * k) || no_data(r + dr, c + dc);
        // Only pixels on the basin's outline can set its box.
        if (!data_edge)
        {
            for (int dr = -1; dr <= 1 && !basin_edge; ++dr)
                for (int dc = -1; dc <= 1 && !basin_edge; ++dc)
                    basin_edge = (dr != 0 || dc != 0) &&
                                 !m->flow->is_upslope_of(static_cast<std::int64_t>(r + dr) * meta.n_cols + c + dc,
                                                      b.outlet_flat);
            if (!basin_edge) continue;
        }
        double lon = meta.x_min + (c + 0.5) * dx;
        double lat = meta.y_max() - (r + 0.5) * dx;
        m->to_lonlat.transform_in_place(lon, lat);
        include(lon, lat);
        if (!data_edge) continue;
        const double near_lon = near_lat / cos_latitude(lat);
        const lsdtt_lonlat_box& q = m->requested;
        if (lon - q.west <= near_lon)  out.reaches_west = true;
        if (q.east - lon <= near_lon)  out.reaches_east = true;
        if (lat - q.south <= near_lat) out.reaches_south = true;
        if (q.north - lat <= near_lat) out.reaches_north = true;
    }

    std::ostringstream text;
    const double tol = o.snapping.area_ratio_tolerance;
    if (has_area(p)) out.area_ratio = out.dem_area_km2 / p.reported_area_km2;
    if (out.reaches_a_side())
    {
        out.status = "incomplete";
        text << "the basin reaches the box's side(s):" << (out.reaches_west ? " west" : "")
             << (out.reaches_south ? " south" : "") << (out.reaches_east ? " east" : "")
             << (out.reaches_north ? " north" : "");
    }
    else if (!snap_failure.empty())
    {
        out.status = "not_snapped";
        text << snap_failure << "; the largest stream there has " << out.dem_area_km2 << " km^2";
    }
    else if (has_area(p) && !(out.area_ratio <= tol && out.area_ratio >= 1.0 / tol))
    {
        out.status = "area_mismatch";
        text << "DEM area " << out.dem_area_km2 << " km^2 against " << p.reported_area_km2 << " km^2 reported";
    }
    else
    {
        out.status = "complete";
    }
    out.detail = text.str();
    return out;
}

lsdtt_outlet_dem_size size_dem_for_outlet(const lsdtt_sizing_outlet& p, const lsdtt_outlet_dem_sizing_options& o,
                                          const lsdtt_sizing_dem_source& source)
{
    check_outlet_dem_sizing_options(o);
    lsdtt_outlet_dem_size res;
    if (!(p.longitude >= -180.0 && p.longitude <= 180.0 && p.latitude > -90.0 && p.latitude < 90.0))
    {
        res.status = "invalid_coordinate";
        res.detail = "the outlet is outside the WGS84 range";
        return res;
    }
    res.first_box = box_around_point(p.longitude, p.latitude, first_half_width_km(p, o));

    const bool try_coarse = has_area(p) && o.coarse_min_area_km2 > 0.0 &&
                            p.reported_area_km2 > o.coarse_min_area_km2 &&
                            o.coarse_grid_spacing_m > o.final_grid_spacing_m;
    const auto locate = [&](bool coarse)
    {
        const double spacing = coarse ? o.coarse_grid_spacing_m : o.final_grid_spacing_m;
        lsdtt_lonlat_box box = res.first_box;
        for (int pass = 1; pass <= o.max_passes; ++pass)
        {
            ++res.n_dems;
            res.located_grid_spacing_m = spacing;
            try
            {
                const lsdtt_raster_cpu dem = source({box, spacing, pass, coarse});
                res.basin = lsdtt_outlet_basin_dem(dem, box, o.n_threads).measure(p, o);
            }
            catch (const std::exception& e)
            {
                res.status = "fetch_failed";
                res.detail = e.what();
                return;
            }
            res.status = res.basin.status;
            res.detail = res.basin.detail;
            if (!res.basin.reaches_a_side()) return;
            if (!widen_reached_sides(box, res.basin, p.longitude, p.latitude, o.expand_factor)) return;
        }
    };
    locate(try_coarse);
    // The coarse grid can miss the channel or take a neighbour: the final
    // grid decides. A DEM that could not be had is not asked for again.
    if (try_coarse && res.status != "complete" && res.status != "fetch_failed") locate(false);
    if (!res.usable()) return res;

    // Everything a later analysis needs: the basin, the outlet as given with
    // its snap radius, and a margin wider than the completeness buffer.
    const double buffer_m = std::max(2.0 * res.located_grid_spacing_m,
                                     (o.edge_buffer_pixels + 5) * o.final_grid_spacing_m);
    const auto pad = [](double lon, double lat, double metres, lsdtt_lonlat_box& b)
    {
        const double d_lat = metres / (1000.0 * k_km_per_degree), d_lon = d_lat / cos_latitude(lat);
        b.west = std::min(b.west, lon - d_lon);
        b.east = std::max(b.east, lon + d_lon);
        b.south = std::min(b.south, lat - d_lat);
        b.north = std::max(b.north, lat + d_lat);
    };
    const lsdtt_lonlat_box& bb = res.basin.basin_box;
    res.box = bb;
    // The corner furthest from the equator has the widest degrees of longitude.
    const double wide_lat = std::fabs(bb.north) > std::fabs(bb.south) ? bb.north : bb.south;
    const double narrow_lat = std::fabs(bb.north) > std::fabs(bb.south) ? bb.south : bb.north;
    pad(bb.west, wide_lat, buffer_m, res.box);
    pad(bb.east, wide_lat, buffer_m, res.box);
    pad(bb.west, narrow_lat, buffer_m, res.box);
    pad(p.longitude, p.latitude, snap_radius_m(p, o.snapping) + buffer_m, res.box);
    clip_to_globe(res.box);
    return res;
}

} // namespace lsdtt
