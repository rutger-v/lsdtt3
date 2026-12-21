// lsdtt_sample_basin_dams_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)

#include "lsdtt_sample_basin_dams_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <stdexcept>

#include "../utils/lsdtt_string_utils.hpp"

namespace lsdtt
{

lsdtt_dams_read_result read_dams(const lsdtt_raster_meta& meta, const lsdtt_dams_input_options& o)
{
    if (o.path.empty() || !std::filesystem::exists(o.path))
        throw std::invalid_argument("dams_fname does not exist: " + o.path);
    lsdtt_point_input_options po;
    po.vector_layer_name = o.layer_name;
    po.csv_latitude_field_name = o.latitude_column;
    po.csv_longitude_field_name = o.longitude_column;
    const lsdtt_point_attribute_read_result read = load_point_layer_with_attributes(
        o.path, meta,
        {o.id_column, o.catchment_area_column, o.capacity_column, "TIMELINE", "YEAR_DAM", "PRE_YEAR", "DOR_PC"}, po);
    const auto need = [&](const char* parameter, const std::string& column)
    {
        if (!sample_layer_has_column(read.fields_found, column))
            throw std::invalid_argument(std::string(parameter) + ": '" + column + "' is not a column of " + o.path);
    };
    need("dams_id_column", o.id_column);
    need("dams_catchment_area_column", o.catchment_area_column);
    need("dams_capacity_column", o.capacity_column);

    lsdtt_dams_read_result res;
    res.n_in_file = read.records.size();
    for (std::size_t i = 0; i < read.records.size(); ++i)
    {
        const lsdtt_input_point_with_attributes& rec = read.records[i];
        if (rec.point.status != lsdtt_point_input_status::success)
        {
            ++res.n_outside_dem;
            continue;
        }
        const auto text = [&](const std::string& column) -> std::string
        {
            const lsdtt_point_attribute_value* v = find_sample_attribute(rec, column);
            std::string s;
            if (v) (void)v->as_string(s);
            return s;
        };
        const auto positive = [&](const std::string& column)
        {
            const double v = sample_attribute_number(find_sample_attribute(rec, column));
            return v > 0.0 ? v : lsdtt_dam::nan;
        };
        const std::string timeline = to_lower_ascii(text("TIMELINE"));
        if (timeline == "planned" || timeline == "under construction" || timeline == "removed" ||
            timeline == "destroyed" || timeline == "replaced" || timeline == "subsumed")
        {
            ++res.n_not_standing;
            continue;
        }
        lsdtt_dam d;
        d.input_row = static_cast<int>(i) + 1;
        d.sample_id = text(o.id_column);
        d.point = rec.point;
        d.reported_area_m2 = positive(o.catchment_area_column) * 1.0e6;
        d.capacity_mcm = positive(o.capacity_column);
        const double dor = sample_attribute_number(find_sample_attribute(rec, "DOR_PC"));
        if (dor >= 0.0) d.degree_of_regulation_pc = dor;
        for (const char* column : {"YEAR_DAM", "PRE_YEAR"})
            if (d.year == 0 && positive(column) > 0.0) d.year = static_cast<int>(positive(column));
        res.dams.push_back(std::move(d));
    }
    return res;
}

void check_dam_matching_options(const lsdtt_dam_matching_options& o)
{
    if (!(o.snap_max_distance_m >= 0.0))
        throw std::invalid_argument("dams_snap_max_search_radius_metres must be >= 0");
    if (!(o.area_ratio_tolerance > 1.0))
        throw std::invalid_argument("dams_area_mismatch_tolerance must be > 1");
}

std::vector<lsdtt_basin_dams> measure_sample_basin_dams(const lsdtt_flow_base& flow,
                                                        const lsdtt_sample_basins_result& basins,
                                                        std::vector<lsdtt_dam>& dams,
                                                        const lsdtt_dam_matching_options& o)
{
    check_dam_matching_options(o);
    if (!basins.completeness_checked)
        throw std::invalid_argument("measure_sample_basin_dams: run check_sample_basin_completeness first");

    // Where each dam is. Only dams with a catchment area are snapped: without
    // one the snapper would take the nearest channel, whatever its size.
    std::vector<lsdtt_basin_sample*> to_snap;
    std::vector<lsdtt_dam*> snapped_dams;
    for (lsdtt_dam& d : dams)
    {
        d.matched = false;
        d.status.clear();
        d.status_detail.clear();
        d.flat = flow.flat_index(d.point.row, d.point.col);
        if (!flow.is_valid_cell(d.flat)) d.flat = -1;
        if (std::isnan(d.reported_area_m2)) continue;
        to_snap.push_back(&d);
        snapped_dams.push_back(&d);
    }
    if (!to_snap.empty())
    {
        lsdtt_sample_basin_options so;
        so.snapping_method = "reported_area";
        so.snap_max_distance_m = o.snap_max_distance_m;
        so.area_ratio_tolerance = o.area_ratio_tolerance;
        so.channel_threshold_pixels = o.channel_threshold_pixels;
        lsdtt_sample_basin_pass pass;
        pass.mark_too_small_for_dem = true;
        lsdtt_sample_basins_result snapped = snap_sample_basin_outlets(flow, to_snap, so, pass);
        check_sample_basin_areas(to_snap, snapped);
        for (std::size_t i = 0; i < snapped_dams.size(); ++i)
        {
            const lsdtt_sample_basin& b = snapped.basins[i];
            if (b.outlet_flat < 0 || b.area_check != "ok") continue;
            lsdtt_dam& d = *snapped_dams[i];
            d.matched = true;
            d.flat = b.outlet_flat;
            d.dem_area_m2 = b.dem_area_m2;
            d.snap_distance_m = b.snap_distance_m;
        }
    }

    std::vector<lsdtt_basin_dams> out(basins.basins.size());
    for (std::size_t i = 0; i < out.size(); ++i)
    {
        const lsdtt_sample_basin& b = basins.basins[i];
        lsdtt_basin_dams& r = out[i];
        if (b.outlet_flat < 0 || !b.complete) continue;
        r.measured = true;
        double storage_mcm = 0.0, dammed_m2 = 0.0;
        for (std::size_t k = 0; k < dams.size(); ++k)
        {
            const lsdtt_dam& d = dams[k];
            if (d.flat < 0 || !flow.is_upslope_of(d.flat, b.outlet_flat)) continue;
            if (!d.matched && d.reported_area_m2 > b.dem_area_m2 * o.area_ratio_tolerance) continue;
            r.dams.push_back(static_cast<int>(k));
            if (!d.matched) ++r.n_unmatched;
            if (std::isnan(d.capacity_mcm)) ++r.n_unknown_capacity;
            else storage_mcm += d.capacity_mcm;
            // fmax ignores a NaN.
            r.max_capacity_mcm = std::fmax(r.max_capacity_mcm, d.capacity_mcm);
            r.max_degree_of_regulation_pc = std::fmax(r.max_degree_of_regulation_pc, d.degree_of_regulation_pc);
            if (d.year == 0) ++r.n_unknown_year;
            else
            {
                r.first_year = r.first_year == 0 ? d.year : std::min(r.first_year, d.year);
                r.last_year = std::max(r.last_year, d.year);
            }
        }
        // Dams in series share their catchment: count only those with no other
        // matched dam of this basin downstream, and one of any on the same pixel.
        for (std::size_t a = 0; a < r.dams.size(); ++a)
        {
            const lsdtt_dam& d = dams[static_cast<std::size_t>(r.dams[a])];
            if (!d.matched) continue;
            bool counted = false;
            for (std::size_t c = 0; c < r.dams.size() && !counted; ++c)
            {
                const lsdtt_dam& e = dams[static_cast<std::size_t>(r.dams[c])];
                if (c == a || !e.matched) continue;
                counted = e.flat == d.flat ? c < a : flow.is_upslope_of(d.flat, e.flat);
            }
            if (!counted) dammed_m2 += d.dem_area_m2;
        }
        r.storage_mm = storage_mcm * 1.0e6 / b.dem_area_m2 * 1000.0;
        r.dammed_area_fraction = dammed_m2 / b.dem_area_m2;
    }
    return out;
}

} // namespace lsdtt
