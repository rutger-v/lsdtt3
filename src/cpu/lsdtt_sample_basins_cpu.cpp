// lsdtt_sample_basins_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_sample_basins_cpu.hpp"
#include "lsdtt_sample_basin_dams_cpu.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <variant>

#include "../core/lsdtt_csv_table.hpp"
#include "../core/lsdtt_vector_utils.hpp"
#include "lsdtt_basin_cpu.hpp"
#include "lsdtt_basin_outline_cpu.hpp"
#include "lsdtt_flow_snapping_cpu.hpp"
#include "lsdtt_lithology_channel_stats_cpu.hpp"

namespace lsdtt
{

namespace
{

constexpr double k_sb_nan = std::numeric_limits<double>::quiet_NaN();

std::string sb_lower_trimmed(const std::string& s)
{
    std::size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    std::string out = s.substr(a, b - a);
    for (char& c : out) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return out;
}

std::string sb_num(double v, int precision = 10)
{
    if (std::isnan(v)) return "nan";
    std::ostringstream s;
    s << std::setprecision(precision) << v;
    return s.str();
}

std::string sb_csv(const std::string& s)
{
    if (s.find_first_of(",\"\n") == std::string::npos) return s;
    std::string q = "\"";
    for (char c : s) { if (c == '"') q += "\"\""; else q += c; }
    return q + "\"";
}

// Union-find over sample indices.
struct sb_union_find
{
    std::vector<int> parent;
    explicit sb_union_find(std::size_t n) : parent(n) { std::iota(parent.begin(), parent.end(), 0); }
    int find(int a) { while (parent[a] != a) a = parent[a] = parent[parent[a]]; return a; }
    void unite(int a, int b) { a = find(a); b = find(b); if (a != b) parent[std::max(a, b)] = std::min(a, b); }
};

std::ofstream sb_open_out(const std::string& path)
{
    std::ofstream out(path);
    if (!out) throw std::runtime_error("cannot write " + path);
    return out;
}

std::string sb_join_labels(const std::vector<int>& idx, const std::vector<lsdtt_basin_sample>& samples)
{
    std::string out;
    for (int i : idx) out += (out.empty() ? "" : ";") + samples[static_cast<std::size_t>(i)].sample_id;
    return out;
}

std::string sb_strip_bom(const std::string& s)
{
    if (s.size() >= 3 && static_cast<unsigned char>(s[0]) == 0xEF &&
        static_cast<unsigned char>(s[1]) == 0xBB && static_cast<unsigned char>(s[2]) == 0xBF)
        return s.substr(3);
    return s;
}

// The decimals of the latitude / longitude text of every data row of a CSV,
// aligned with the point reader's records (blank lines skipped, as there).
// Every value is -1 when the columns cannot be found or the rows do not line
// up with the records (counts differ, or a token does not parse to the
// record's coordinate).
std::vector<int> csv_coordinate_decimals(const std::string& path, const std::string& latitude_column,
                                         const std::string& longitude_column,
                                         const std::vector<lsdtt_input_point_with_attributes>& records)
{
    std::vector<int> unknown(records.size(), -1);
    std::ifstream in(path);
    std::string line;
    if (!in || !std::getline(in, line)) return unknown;
    const std::vector<std::string> header = csv_split_row_trimmed(sb_strip_bom(line));
    const std::string lat_key = sb_lower_trimmed(latitude_column), lon_key = sb_lower_trimmed(longitude_column);
    int lat_col = -1, lon_col = -1;
    for (std::size_t i = 0; i < header.size(); ++i)
    {
        const std::string k = sb_lower_trimmed(header[i]);
        if (k == lat_key) lat_col = static_cast<int>(i);
        else if (k == lon_key) lon_col = static_cast<int>(i);
    }
    if (lat_col < 0 || lon_col < 0) return unknown;
    std::vector<int> out;
    out.reserve(records.size());
    while (std::getline(in, line))
    {
        if (csv_trim(line).empty()) continue;
        const std::size_t k = out.size();
        if (k >= records.size()) return unknown;
        const std::vector<std::string> tok = csv_split_row_trimmed(line);
        int d = -1;
        if (static_cast<int>(tok.size()) > std::max(lat_col, lon_col))
        {
            const std::string& la = tok[static_cast<std::size_t>(lat_col)];
            const std::string& lo = tok[static_cast<std::size_t>(lon_col)];
            const int dla = coordinate_text_decimals(la), dlo = coordinate_text_decimals(lo);
            const auto& p = records[k].point;
            if (dla >= 0 && dlo >= 0 && p.has_original_coordinates)
            {
                // Guard the alignment: the tokens must be the record's coordinates.
                const double vla = std::stod(csv_trim(la)), vlo = std::stod(csv_trim(lo));
                if (vla == p.original_y && vlo == p.original_x) d = std::min(dla, dlo);
            }
        }
        out.push_back(d);
    }
    if (out.size() != records.size()) return unknown;
    return out;
}

} // namespace

// ===========================================================================
// Reading
// ===========================================================================
int coordinate_text_decimals(const std::string& text)
{
    const std::string t = csv_trim(text);
    std::size_t i = 0;
    if (i < t.size() && (t[i] == '+' || t[i] == '-')) ++i;
    std::size_t n_int = 0, n_dec = 0;
    while (i < t.size() && std::isdigit(static_cast<unsigned char>(t[i]))) { ++i; ++n_int; }
    bool point = false;
    if (i < t.size() && t[i] == '.')
    {
        point = true;
        ++i;
        while (i < t.size() && std::isdigit(static_cast<unsigned char>(t[i]))) { ++i; ++n_dec; }
    }
    if (i != t.size() || n_int + n_dec == 0) return -1;
    return point ? static_cast<int>(n_dec) : 0;
}

const lsdtt_point_attribute_value* find_sample_attribute(const lsdtt_input_point_with_attributes& rec,
                                                         const std::string& column)
{
    if (column.empty()) return nullptr;
    const auto exact = rec.attributes.find(column);
    if (exact != rec.attributes.end()) return &exact->second;
    const std::string want = sb_lower_trimmed(column);
    for (const auto& [k, v] : rec.attributes)
        if (sb_lower_trimmed(k) == want) return &v;
    return nullptr;
}

bool sample_layer_has_column(const std::vector<std::string>& columns, const std::string& column)
{
    if (column.empty()) return false;
    const std::string want = sb_lower_trimmed(column);
    for (const auto& c : columns)
        if (sb_lower_trimmed(c) == want) return true;
    return false;
}

std::string join_sample_layer_columns(const std::vector<std::string>& columns)
{
    std::string out;
    for (const auto& c : columns) out += (out.empty() ? "" : ", ") + c;
    return out.empty() ? "(none)" : out;
}

double sample_attribute_number(const lsdtt_point_attribute_value* v)
{
    double d = k_sb_nan;
    if (v == nullptr || !v->is_present()) return d;
    if (!v->as_double(d)) return k_sb_nan;
    return d;
}

std::vector<std::string> split_sample_column_list(const std::string& list)
{
    std::vector<std::string> out;
    std::stringstream ss(list);
    std::string tok;
    while (std::getline(ss, tok, ','))
    {
        tok = csv_trim(tok);
        if (!tok.empty()) out.push_back(tok);
    }
    return out;
}

lsdtt_sample_point_layer read_sample_point_layer(const std::string& path, const lsdtt_raster_meta& meta,
                                                 const std::string& layer_name,
                                                 const std::string& latitude_column,
                                                 const std::string& longitude_column)
{
    lsdtt_point_input_options po;
    po.vector_layer_name = layer_name;
    po.csv_latitude_field_name = latitude_column;
    po.csv_longitude_field_name = longitude_column;
    po.keep_points_outside_raster = true;
    lsdtt_sample_point_layer out;
    out.read = load_point_layer_with_attributes(path, meta, {}, po);
    out.coordinate_decimals.assign(out.read.records.size(), -1);
    bool csv_lonlat = false;
    for (const auto& rec : out.read.records)
        if (rec.point.source_format == lsdtt_point_input_format::csv_latitude_longitude_epsg4326 &&
            rec.point.has_original_coordinates)
        {
            csv_lonlat = rec.point.original_coordinates_are_longitude_latitude;
            break;
        }
    if (csv_lonlat)
        out.coordinate_decimals = csv_coordinate_decimals(path, latitude_column, longitude_column, out.read.records);
    return out;
}

lsdtt_sample_points_read_result read_sample_points(const lsdtt_raster_meta& meta,
                                                   const lsdtt_sample_points_input_options& o)
{
    if (o.path.empty() || !std::filesystem::exists(o.path))
        throw std::invalid_argument("sample_points_fname does not exist: " + o.path);
    if (o.id_columns.empty())
        throw std::invalid_argument("sample_points_id_columns is empty; give at least one column");
    lsdtt_sample_points_read_result res;
    res.id_columns = o.id_columns;
    res.passthrough_columns = o.passthrough_columns;
    const lsdtt_sample_point_layer layer =
        read_sample_point_layer(o.path, meta, o.layer_name, o.latitude_column, o.longitude_column);
    res.columns = layer.read.fields_found;
    for (const auto& c : o.id_columns)
        if (!sample_layer_has_column(res.columns, c))
            throw std::invalid_argument("sample_points_id_columns: '" + c + "' is not a column of " + o.path +
                                        "; the columns are: " + join_sample_layer_columns(res.columns));
    for (const auto& c : o.passthrough_columns)
        if (!sample_layer_has_column(res.columns, c))
            throw std::invalid_argument("sample_points_passthrough_columns: '" + c + "' is not a column of " +
                                        o.path + "; the columns are: " + join_sample_layer_columns(res.columns));
    res.has_reported_area = sample_layer_has_column(res.columns, o.reported_area_column);

    auto text_of = [](const lsdtt_point_attribute_value* v) {
        std::string s;
        if (v && v->is_present()) (void)v->as_source_string(s);
        return s;
    };
    int row = 0;
    for (std::size_t r = 0; r < layer.read.records.size(); ++r)
    {
        const auto& rec = layer.read.records[r];
        ++row;
        lsdtt_basin_sample s;
        s.input_row = row;
        s.point = rec.point;
        s.coordinate_decimals = layer.coordinate_decimals[r];
        bool any_id = false;
        for (const auto& c : o.id_columns)
        {
            s.id_values.push_back(text_of(find_sample_attribute(rec, c)));
            any_id = any_id || !csv_trim(s.id_values.back()).empty();
            s.sample_id += (s.sample_id.empty() && s.id_values.size() == 1 ? "" : ":") + s.id_values.back();
        }
        if (!any_id) s.sample_id = "row_" + std::to_string(row);
        for (const auto& c : o.passthrough_columns)
            s.passthrough_values.push_back(text_of(find_sample_attribute(rec, c)));
        if (res.has_reported_area)
        {
            const double a = sample_attribute_number(find_sample_attribute(rec, o.reported_area_column));
            if (std::isfinite(a) && a > 0.0) s.reported_area_m2 = a * 1.0e6;
        }
        res.samples.push_back(std::move(s));
    }
    return res;
}

// ===========================================================================
// Basins
// ===========================================================================
void check_sample_basin_options(const lsdtt_sample_basin_options& o)
{
    const std::string& method = o.snapping_method;
    if (method != "reported_area" && method != "expanding_square" && method != "downstream" &&
        method != "largest_area" && method != "none")
        throw std::invalid_argument("sample_basin_snapping_method must be one of reported_area, "
                                    "expanding_square, downstream, largest_area, none (got '" +
                                    method + "')");
    if (o.nested_policy != "keep" && o.nested_policy != "outermost" && o.nested_policy != "innermost")
        throw std::invalid_argument("sample_basin_nesting_policy must be one of keep, outermost, "
                                    "innermost (got '" + o.nested_policy + "')");
    if (!(o.area_ratio_tolerance > 1.0) || !std::isfinite(o.area_ratio_tolerance))
        throw std::invalid_argument("sample_basin_area_mismatch_tolerance must be > 1");
    if (!(o.snap_max_distance_m >= 0.0) || !std::isfinite(o.snap_max_distance_m))
        throw std::invalid_argument("sample_basin_snap_max_search_radius_metres must be >= 0");
    if (o.coarse_coordinate_decimals < -1)
        throw std::invalid_argument("sample_basin_coarse_coordinate_decimals must be >= 0, or -1 for off");
    if (o.coarse_coordinate_decimals >= 0 &&
        (!(o.coarse_snap_max_distance_m >= 0.0) || !std::isfinite(o.coarse_snap_max_distance_m)))
        throw std::invalid_argument("sample_basin_coarse_coordinate_snap_max_search_radius_metres must be >= 0");
    if (o.channel_threshold_pixels == 0)
        throw std::invalid_argument("the channel threshold must be > 0 pixels");
    if (o.snap_min_search_radius_pixels < 0)
        throw std::invalid_argument("the minimum snap search radius must be >= 0 pixels");
    if (o.snap_max_distance_pixels < -1)
        throw std::invalid_argument("the snap search radius in pixels must be >= 0 (or -1 for metres)");
}

namespace
{
bool sb_kept_on_entry(const lsdtt_sample_basin_pass& pass, const std::string& st)
{
    return st.empty() ||
           std::find(pass.statuses_kept_on_entry.begin(), pass.statuses_kept_on_entry.end(), st) !=
               pass.statuses_kept_on_entry.end();
}

// A sample a stage still acts on: snapped, and not taken out by an earlier stage.
bool sb_in(const lsdtt_sample_basins_result& res, std::size_t i)
{
    const auto& b = res.basins[i];
    return b.outlet_flat >= 0 && !b.excluded;
}

void sb_check_sizes(const std::vector<lsdtt_basin_sample*>& samples, const lsdtt_sample_basins_result& res,
                    const char* stage)
{
    if (res.basins.size() != samples.size())
        throw std::invalid_argument(std::string(stage) +
                                    ": the samples and the result differ in size (run snap_sample_basin_outlets "
                                    "on the same samples first)");
}
} // namespace

lsdtt_sample_basins_result snap_sample_basin_outlets(const lsdtt_flow_base& flow,
                                                     const std::vector<lsdtt_basin_sample*>& samples,
                                                     const lsdtt_sample_basin_options& o,
                                                     const lsdtt_sample_basin_pass& pass)
{
    check_sample_basin_options(o);
    const std::string& method = o.snapping_method;

    lsdtt_sample_basins_result res;
    res.options = o;
    const lsdtt_raster_meta& meta = flow.meta();
    const double dx = flow.cell_size();
    auto to_pixels = [&](double m) { return static_cast<int>(std::ceil(m / dx - 1e-9)); };
    const bool radius_in_pixels = o.snap_max_distance_pixels >= 0;
    res.search_radius_pixels = radius_in_pixels ? o.snap_max_distance_pixels : to_pixels(o.snap_max_distance_m);
    const double radius_m = radius_in_pixels ? o.snap_max_distance_pixels * dx : o.snap_max_distance_m;
    const bool coarse_on = o.coarse_coordinate_decimals >= 0;
    if (coarse_on) res.coarse_search_radius_pixels = to_pixels(o.coarse_snap_max_distance_m);
    // The minimum ring applies only to the expanding-square search (also
    // reported_area's fallback to it); downstream, largest_area and none
    // ignore it, so a minimum above the radius is no error for them.
    const bool ring_search = method == "expanding_square" || method == "reported_area";
    if (ring_search && (res.search_radius_pixels < o.snap_min_search_radius_pixels ||
                        (coarse_on && res.coarse_search_radius_pixels < o.snap_min_search_radius_pixels)))
        throw std::invalid_argument("the sample snap radius (" + sb_num(radius_m, 6) + " m = " +
                                    std::to_string(res.search_radius_pixels) +
                                    " px) is below the minimum search radius of " +
                                    std::to_string(o.snap_min_search_radius_pixels) + " px");
    res.basins.resize(samples.size());

    lsdtt_square_snap_options sq;
    sq.contributing_pixels_threshold = o.channel_threshold_pixels;
    sq.min_search_radius_pixels = o.snap_min_search_radius_pixels;
    lsdtt_downstream_snap_options ds;
    ds.contributing_pixels_threshold = o.channel_threshold_pixels;
    lsdtt_reported_area_snap_options ao;
    ao.contributing_pixels_threshold = o.channel_threshold_pixels;
    ao.area_ratio_tolerance = o.area_ratio_tolerance;

    const double min_area_m2 = static_cast<double>(o.channel_threshold_pixels) * dx * dx;
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        auto& smp = *samples[i];
        auto& b = res.basins[i];
        if (smp.point.status != lsdtt_point_input_status::success || smp.point.row < 0)
        {
            smp.status = "outside_dem";
            smp.status_detail = "the point is not on the DEM grid";
            b.excluded = true;
            ++res.n_outside;
            continue;
        }
        const bool has_area = std::isfinite(smp.reported_area_m2) && smp.reported_area_m2 > 0.0;
        if (pass.mark_too_small_for_dem && has_area && smp.reported_area_m2 < min_area_m2)
        {
            smp.status = "too_small_for_dem";
            std::ostringstream d;
            d << "reported area " << sb_num(smp.reported_area_m2 / 1e6, 6) << " km^2 is below the channel "
              << "threshold area " << sb_num(min_area_m2 / 1e6, 6) << " km^2 ("
              << o.channel_threshold_pixels << " pixels)";
            smp.status_detail = d.str();
            b.excluded = true;
            ++res.n_too_small;
            continue;
        }
        const bool coarse = coarse_on && smp.coordinate_decimals >= 0 &&
                            smp.coordinate_decimals <= o.coarse_coordinate_decimals;
        b.snap_max_search_radius_m = coarse ? o.coarse_snap_max_distance_m : radius_m;
        b.snap_max_search_radius_pixels = coarse ? res.coarse_search_radius_pixels : res.search_radius_pixels;
        if (coarse) ++res.n_coarse_radius;
        sq.max_search_radius_pixels = b.snap_max_search_radius_pixels;
        ao.max_search_radius_pixels = b.snap_max_search_radius_pixels;

        b.snapping_method = method == "reported_area" && !has_area ? "expanding_square" : method;
        const lsdtt_snap_result snap = snap_pixel_by_method(
            flow, smp.point.row, smp.point.col, b.snapping_method, sq, ds,
            has_area ? smp.reported_area_m2 : 1.0, ao);
        b.snap = snap;
        if (snap.status != lsdtt_snap_status::success || snap.snapped_flat < 0)
        {
            smp.status = "snap_failed";
            smp.status_detail = std::string("snapping: ") + snap_status_to_string(snap.status);
            b.excluded = true;
            ++res.n_snap_failed;
            continue;
        }
        b.outlet_flat = snap.snapped_flat;
        b.outlet_row = snap.snapped_row;
        b.outlet_col = snap.snapped_col;
        b.snapped_x = meta.x_min + (b.outlet_col + 0.5) * dx;
        b.snapped_y = meta.y_min + (meta.n_rows - b.outlet_row - 0.5) * dx;
        b.snap_distance_m = std::hypot(b.snapped_x - smp.point.x, b.snapped_y - smp.point.y);
        const lsdtt_basin_cpu basin(b.outlet_flat, flow);
        b.dem_area_m2 = static_cast<double>(basin.get_number_of_basin_pixels()) * dx * dx;
    }
    return res;
}

outlet_resolution_options sample_basin_point_snap_options(const std::string& method, double max_radius_m,
                                                          int max_radius_pixels, double cell_size,
                                                          std::uint64_t channel_threshold_pixels)
{
    if (method != "reported_area" && method != "expanding_square" && method != "downstream" &&
        method != "largest_area" && method != "none")
        throw std::invalid_argument("sample_basin_snapping_method must be reported_area, expanding_square, "
                                    "downstream, largest_area or none (got '" + method + "')");
    int radius_px = max_radius_pixels;
    if (radius_px < 0)
    {
        if (!(max_radius_m >= 0.0) || !std::isfinite(max_radius_m))
            throw std::invalid_argument("sample_basin_snap_max_search_radius_metres must be >= 0");
        if (!(cell_size > 0.0))
            throw std::invalid_argument("sample_basin_point_snap_options: the cell size must be > 0");
        radius_px = static_cast<int>(std::ceil(max_radius_m / cell_size - 1e-9));
    }
    outlet_resolution_options o;
    o.snapping_method = method == "reported_area" ? "expanding_square" : method;
    o.square_snap.contributing_pixels_threshold = channel_threshold_pixels;
    o.square_snap.min_search_radius_pixels = 0;
    o.square_snap.max_search_radius_pixels = radius_px;
    o.downstream_snap.contributing_pixels_threshold = channel_threshold_pixels;
    return o;
}

bool sample_basin_is_complete(const lsdtt_flow_base& flow, std::int64_t outlet_flat)
{
    return lsdtt_basin_cpu(outlet_flat, flow).check_basin_completeness();
}

void check_sample_basin_completeness(const lsdtt_flow_base& flow, const std::vector<lsdtt_basin_sample*>& samples,
                                     lsdtt_sample_basins_result& res)
{
    sb_check_sizes(samples, res, "check_sample_basin_completeness");
    res.completeness_checked = true;
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        if (!sb_in(res, i)) continue;
        auto& b = res.basins[i];
        b.complete = sample_basin_is_complete(flow, b.outlet_flat);
        if (b.complete) continue;
        samples[i]->status = "incomplete_basin";
        samples[i]->status_detail = "the basin reaches the DEM edge or nodata";
        b.excluded = true;
        ++res.n_incomplete;
    }
}

void exclude_sample_basins_by_entry_status(const std::vector<lsdtt_basin_sample*>& samples,
                                           lsdtt_sample_basins_result& res, const lsdtt_sample_basin_pass& pass)
{
    sb_check_sizes(samples, res, "exclude_sample_basins_by_entry_status");
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        if (!sb_in(res, i) || sb_kept_on_entry(pass, samples[i]->status)) continue;
        res.basins[i].excluded = true;
        ++res.n_bad_rate;
    }
}

void check_sample_basin_areas(const std::vector<lsdtt_basin_sample*>& samples, lsdtt_sample_basins_result& res)
{
    sb_check_sizes(samples, res, "check_sample_basin_areas");
    const lsdtt_sample_basin_options& o = res.options;
    const double tol_ln = std::log(o.area_ratio_tolerance);
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        auto& smp = *samples[i];
        auto& b = res.basins[i];
        if (b.outlet_flat < 0) continue;
        // The ratio and the check are reported for every snapped basin, also
        // one an earlier stage took out; only a sample still in is excluded.
        if (std::isfinite(smp.reported_area_m2) && smp.reported_area_m2 > 0.0)
        {
            b.area_ratio = b.dem_area_m2 / smp.reported_area_m2;
            b.area_check = std::fabs(std::log(b.area_ratio)) <= tol_ln + 1e-12 ? "ok" : "mismatch";
        }
        else
        {
            b.area_check = "no_reported_area";
            ++res.n_no_reported_area;
        }
        if (b.excluded || b.area_check != "mismatch") continue;
        if (!o.area_mismatch_excludes)
        {
            ++res.n_area_flagged;
            continue;
        }
        smp.status = "area_mismatch";
        smp.status_detail = "DEM area / reported area = " + sb_num(b.area_ratio, 6) + ", outside 1/" +
                            sb_num(o.area_ratio_tolerance, 6) + ".." + sb_num(o.area_ratio_tolerance, 6);
        b.excluded = true;
        ++res.n_area_mismatch;
    }
}

void nest_sample_basins(const lsdtt_flow_base& flow, const std::vector<lsdtt_basin_sample*>& samples,
                        lsdtt_sample_basins_result& res, const lsdtt_sample_basin_pass& pass)
{
    sb_check_sizes(samples, res, "nest_sample_basins");
    const lsdtt_sample_basin_options& o = res.options;

    // Duplicates and nesting among the samples still in.
    std::vector<int> kept;
    for (std::size_t i = 0; i < samples.size(); ++i)
        if (sb_in(res, i)) kept.push_back(static_cast<int>(i));
    std::unordered_map<std::int64_t, std::vector<int>> samples_at;
    std::vector<std::int64_t> distinct;
    for (int i : kept)
    {
        auto& v = samples_at[res.basins[i].outlet_flat];
        if (v.empty()) distinct.push_back(res.basins[i].outlet_flat);
        v.push_back(i);
    }
    for (const auto& kv : samples_at)
        for (int i : kv.second)
            for (int j : kv.second)
                if (i != j) res.basins[i].duplicates.push_back(j);
    for (std::int64_t oa : distinct)
    {
        for (const std::int64_t f : flow.upslope_nodes(oa))
        {
            if (f == oa) continue;
            const auto it = samples_at.find(f);
            if (it == samples_at.end()) continue;
            for (int b_inner : it->second)
            {
                for (int a_outer : samples_at[oa])
                {
                    res.basins[b_inner].nested_in.push_back(a_outer);
                    ++res.basins[a_outer].n_samples_inside;
                }
            }
        }
    }
    for (int i : kept)
    {
        auto& b = res.basins[i];
        std::sort(b.nested_in.begin(), b.nested_in.end());
        std::sort(b.duplicates.begin(), b.duplicates.end());
        if (!b.nested_in.empty()) ++res.n_nested;
        if (!b.duplicates.empty()) ++res.n_duplicates;
    }

    // The nesting policy.
    if (o.nested_policy != "keep")
        for (int i : kept)
        {
            auto& b = res.basins[i];
            const bool drop = o.nested_policy == "outermost" ? !b.nested_in.empty() : b.n_samples_inside > 0;
            if (!drop) continue;
            samples[i]->status = "nested_excluded";
            samples[i]->status_detail = o.nested_policy == "outermost"
                                            ? "nested in another sample (sample_basin_nesting_policy: outermost)"
                                            : "holds another sample (sample_basin_nesting_policy: innermost)";
            b.excluded = true;
            ++res.n_nested_excluded;
        }

    // Nesting groups over the samples still in.
    sb_union_find uf(samples.size());
    std::vector<int> final_kept;
    for (int i : kept)
        if (!res.basins[i].excluded) final_kept.push_back(i);
    std::vector<std::uint8_t> is_final(samples.size(), 0);
    for (int i : final_kept) is_final[static_cast<std::size_t>(i)] = 1;
    for (int i : final_kept)
    {
        for (int j : res.basins[i].duplicates)
            if (is_final[static_cast<std::size_t>(j)]) uf.unite(i, j);
        for (int j : res.basins[i].nested_in)
            if (is_final[static_cast<std::size_t>(j)]) uf.unite(i, j);
    }
    std::map<int, int> group_of_root;
    for (int i : final_kept)
    {
        const int root = uf.find(i);
        auto it = group_of_root.find(root);
        if (it == group_of_root.end())
            it = group_of_root.emplace(root, static_cast<int>(group_of_root.size())).first;
        res.basins[i].nesting_group = it->second;
        if (std::find(res.outlets.begin(), res.outlets.end(), res.basins[i].outlet_flat) == res.outlets.end())
            res.outlets.push_back(res.basins[i].outlet_flat);
    }
    res.n_groups = group_of_root.size();
    if (!pass.kept_status.empty())
        for (int i : final_kept)
            if (samples[i]->status.empty()) samples[i]->status = pass.kept_status;
}

void add_sample_basin_lithology(const lsdtt_flow_base& flow, const std::vector<lsdtt_basin_sample*>& samples,
                                lsdtt_sample_basins_result& res, const lsdtt_lithology_units_on_grid& units)
{
    sb_check_sizes(samples, res, "add_sample_basin_lithology");
    if (!res.completeness_checked)
        throw std::invalid_argument("add_sample_basin_lithology: run check_sample_basin_completeness first "
                                    "(the composition is reported for complete basins only)");
    const lsdtt_raster_meta& meta = flow.meta();
    const double dx = flow.cell_size();
    if (units.code_of_pixel.size() != static_cast<std::size_t>(meta.n_rows) * meta.n_cols)
        throw std::invalid_argument("the lithologic units are not on the flow grid");
    res.has_lithology = true;
    // Every complete basin, whatever later stages decided (an excluded
    // sample's composition is still written).
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        auto& b = res.basins[i];
        if (!b.complete || b.outlet_flat < 0) continue;
        std::map<std::int32_t, lsdtt_sample_basin_unit> by;
        std::vector<std::int64_t> channel;
        double total_area = 0.0;
        for (const std::int64_t f : flow.upslope_nodes(b.outlet_flat))
        {
            const std::int32_t c = units.code_of_pixel[static_cast<std::size_t>(f)];
            auto& u = by[c];
            u.code = c;
            u.area_m2 += dx * dx;
            total_area += dx * dx;
            if (flow.s_vector_size(f) >= res.options.channel_threshold_pixels) channel.push_back(f);
        }
        const std::vector<double> len = lithology_node_step_lengths(flow, channel);
        for (std::size_t k = 0; k < channel.size(); ++k)
        {
            auto& u = by[units.code_of_pixel[static_cast<std::size_t>(channel[k])]];
            u.channel_length_m += len[k];
            b.channel_length_m += len[k];
        }
        double best = -1.0;
        for (const auto& kv : by)
        {
            b.units.push_back(kv.second);
            if (kv.first >= 0 && kv.second.area_m2 > best)
            {
                best = kv.second.area_m2;
                b.dominant_code = kv.first;
                b.dominant_area_fraction = kv.second.area_m2 / total_area;
                b.dominant_channel_length_fraction =
                    b.channel_length_m > 0.0 ? kv.second.channel_length_m / b.channel_length_m : k_sb_nan;
            }
        }
        const auto un = by.find(-1);
        b.unmapped_area_fraction = un == by.end() ? 0.0 : un->second.area_m2 / total_area;
    }
}

lsdtt_sample_basins_result delineate_sample_basin_pointers(const lsdtt_flow_base& flow,
                                                           const std::vector<lsdtt_basin_sample*>& samples,
                                                           const lsdtt_sample_basin_options& o,
                                                           const lsdtt_lithology_units_on_grid* units,
                                                           const lsdtt_sample_basin_pass& pass)
{
    lsdtt_sample_basins_result res = snap_sample_basin_outlets(flow, samples, o, pass);
    check_sample_basin_completeness(flow, samples, res);
    exclude_sample_basins_by_entry_status(samples, res, pass);
    check_sample_basin_areas(samples, res);
    nest_sample_basins(flow, samples, res, pass);
    if (units != nullptr) add_sample_basin_lithology(flow, samples, res, *units);
    return res;
}

lsdtt_sample_basins_result delineate_sample_basins(const lsdtt_flow_base& flow,
                                                   std::vector<lsdtt_basin_sample>& samples,
                                                   const lsdtt_sample_basin_options& opts,
                                                   const lsdtt_lithology_units_on_grid* units)
{
    lsdtt_sample_basin_pass pass;
    pass.mark_too_small_for_dem = true;
    pass.kept_status = "ok";
    return delineate_sample_basin_pointers(flow, basin_sample_pointers(samples), opts, units, pass);
}

void fill_sample_basin_lonlat(lsdtt_sample_basins_result& basins,
                              const std::vector<const lsdtt_basin_sample*>& samples,
                              const std::string& raster_crs_wkt)
{
    std::unique_ptr<lsdtt_coordinate_transform> to_wgs84;
    try
    {
        to_wgs84 = std::make_unique<lsdtt_coordinate_transform>(
            lsdtt_coordinate_transform::from_epsg(raster_crs_wkt, 4326));
    }
    catch (const std::exception&) { to_wgs84.reset(); }
    for (std::size_t i = 0; i < samples.size() && i < basins.basins.size(); ++i)
    {
        const auto& pt = samples[i]->point;
        auto& b = basins.basins[i];
        if (pt.has_original_coordinates && pt.original_coordinates_are_longitude_latitude)
        {
            b.input_longitude = pt.original_x;
            b.input_latitude = pt.original_y;
        }
        else if (to_wgs84 && pt.status != lsdtt_point_input_status::coordinate_transform_failed)
        {
            const lsdtt_lonlat ll = xy_to_lonlat(pt.x, pt.y, *to_wgs84);
            b.input_longitude = ll.longitude;
            b.input_latitude = ll.latitude;
        }
        if (to_wgs84 && b.outlet_flat >= 0)
        {
            const lsdtt_lonlat ll = xy_to_lonlat(b.snapped_x, b.snapped_y, *to_wgs84);
            b.snapped_longitude = ll.longitude;
            b.snapped_latitude = ll.latitude;
        }
    }
}

std::string sample_basin_unit_name(const lsdtt_lithology_units_on_grid* units, std::int32_t code)
{
    if (code < 0) return "unmapped";
    if (units)
        for (const auto& u : units->units)
            if (u.code == code) return u.name;
    return "";
}

std::size_t count_basin_samples_with_status(const std::vector<const lsdtt_basin_sample*>& samples,
                                            const std::string& status)
{
    return static_cast<std::size_t>(std::count_if(samples.begin(), samples.end(),
        [&](const lsdtt_basin_sample* s) { return s->status == status; }));
}

int next_downstream_sample(const lsdtt_sample_basins_result& basins, std::size_t i)
{
    int down = -1;
    for (int j : basins.basins[i].nested_in)   // ascending
        if (down < 0 || basins.basins[static_cast<std::size_t>(j)].dem_area_m2 <
                            basins.basins[static_cast<std::size_t>(down)].dem_area_m2)
            down = j;
    return down;
}

// ===========================================================================
// Writers
// ===========================================================================
void write_sample_basins_csv(const std::string& path, const std::vector<lsdtt_basin_sample>& samples,
                             const lsdtt_sample_basins_result& basins,
                             const std::vector<std::string>& id_columns,
                             const std::vector<std::string>& passthrough_columns,
                             const lsdtt_lithology_units_on_grid* units,
                             const std::vector<lsdtt_basin_dams>* dams)
{
    if (dams && dams->size() != samples.size())
        throw std::invalid_argument("write_sample_basins_csv: the dams and the samples differ in size");
    std::ofstream out = sb_open_out(path);
    for (const auto& c : id_columns) out << sb_csv(c) << ",";
    for (const auto& c : passthrough_columns) out << sb_csv(c) << ",";
    out << "input_row,input_latitude,input_longitude,coordinate_decimals,snap_max_search_radius_m,"
           "snapped_latitude,snapped_longitude,snapping_method,snap_distance_m,outlet_flat,status,"
           "status_detail,reported_area_km2,dem_area_km2,area_ratio,area_check,nesting_group,nested_in,"
           "n_samples_inside,duplicate_outlet_of";
    if (units)
        out << ",dominant_lith_code,dominant_lith_name,dominant_area_fraction,"
               "dominant_channel_length_fraction,unmapped_area_fraction";
    if (dams)
        out << ",n_dams,n_dams_unmatched,n_dams_unknown_capacity,n_dams_unknown_year,dam_storage_mm,"
               "max_dam_capacity_mcm,max_dam_dor_pc,dammed_area_fraction,first_dam_year,last_dam_year";
    out << "\n";
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        const auto& s = samples[i];
        const auto& b = basins.basins[i];
        for (std::size_t k = 0; k < id_columns.size(); ++k)
            out << sb_csv(k < s.id_values.size() ? s.id_values[k] : std::string()) << ",";
        for (std::size_t k = 0; k < passthrough_columns.size(); ++k)
            out << sb_csv(k < s.passthrough_values.size() ? s.passthrough_values[k] : std::string()) << ",";
        out << s.input_row << "," << sb_num(b.input_latitude, 12) << "," << sb_num(b.input_longitude, 12) << ","
            << s.coordinate_decimals << "," << sb_num(b.snap_max_search_radius_m) << ","
            << sb_num(b.snapped_latitude, 12) << "," << sb_num(b.snapped_longitude, 12) << ","
            << b.snapping_method << "," << sb_num(b.snap_distance_m) << "," << b.outlet_flat << ","
            << s.status << "," << sb_csv(s.status_detail) << "," << sb_num(s.reported_area_m2 / 1e6) << ","
            << sb_num(b.dem_area_m2 / 1e6) << "," << sb_num(b.area_ratio) << "," << b.area_check << ","
            << b.nesting_group << "," << sb_csv(sb_join_labels(b.nested_in, samples)) << ","
            << b.n_samples_inside << "," << sb_csv(sb_join_labels(b.duplicates, samples));
        if (units)
            out << "," << b.dominant_code << ","
                << sb_csv(basins.has_lithology && b.complete ? sample_basin_unit_name(units, b.dominant_code) : "")
                << "," << sb_num(b.dominant_area_fraction) << "," << sb_num(b.dominant_channel_length_fraction)
                << "," << sb_num(b.unmapped_area_fraction);
        if (dams)
        {
            const lsdtt_basin_dams& d = (*dams)[i];
            const auto count = [&](std::size_t n) { return d.measured ? std::to_string(n) : std::string("nan"); };
            const auto year = [](int y) { return y > 0 ? std::to_string(y) : std::string("nan"); };
            out << "," << count(d.dams.size()) << "," << count(static_cast<std::size_t>(d.n_unmatched)) << ","
                << count(static_cast<std::size_t>(d.n_unknown_capacity)) << ","
                << count(static_cast<std::size_t>(d.n_unknown_year)) << "," << sb_num(d.storage_mm) << ","
                << sb_num(d.max_capacity_mcm) << "," << sb_num(d.max_degree_of_regulation_pc) << ","
                << sb_num(d.dammed_area_fraction) << "," << year(d.first_year) << "," << year(d.last_year);
        }
        out << "\n";
    }
}

void write_sample_basins_dams_csv(const std::string& path, const std::vector<lsdtt_basin_sample>& samples,
                                  const std::vector<lsdtt_basin_dams>& basin_dams,
                                  const std::vector<lsdtt_dam>& dams, const std::vector<std::string>& id_columns)
{
    std::ofstream out = sb_open_out(path);
    for (const auto& c : id_columns) out << sb_csv(c) << ",";
    out << "dam_id,dam_position,snap_distance_m,dam_catchment_area_km2,dam_dem_area_km2,dam_capacity_mcm,"
           "dam_degree_of_regulation_pc,dam_year\n";
    for (std::size_t i = 0; i < samples.size(); ++i)
        for (const int k : basin_dams[i].dams)
        {
            const lsdtt_dam& d = dams[static_cast<std::size_t>(k)];
            for (std::size_t c = 0; c < id_columns.size(); ++c)
                out << sb_csv(c < samples[i].id_values.size() ? samples[i].id_values[c] : std::string()) << ",";
            out << sb_csv(d.sample_id) << "," << (d.matched ? "matched" : "by_position") << ","
                << sb_num(d.snap_distance_m) << "," << sb_num(d.reported_area_m2 / 1e6) << ","
                << sb_num(d.dem_area_m2 / 1e6) << "," << sb_num(d.capacity_mcm) << ","
                << sb_num(d.degree_of_regulation_pc) << "," << (d.year > 0 ? std::to_string(d.year) : "nan") << "\n";
        }
}

void write_sample_basins_nesting_csv(const std::string& path, const std::vector<lsdtt_basin_sample>& samples,
                                     const lsdtt_sample_basins_result& basins,
                                     const std::vector<std::string>& id_columns)
{
    std::ofstream out = sb_open_out(path);
    for (const auto& c : id_columns) out << sb_csv(c) << ",";
    for (const auto& c : id_columns) out << sb_csv("downstream_" + c) << ",";
    out << "relation,duplicate_of,dem_area_km2,reported_area_km2,downstream_dem_area_km2,"
           "downstream_reported_area_km2,nesting_group\n";
    auto id_at = [&](const lsdtt_basin_sample& s, std::size_t k) {
        return k < s.id_values.size() ? s.id_values[k] : std::string();
    };
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        const auto& s = samples[i];
        const auto& b = basins.basins[i];
        if (b.outlet_flat < 0) continue;
        const int d = next_downstream_sample(basins, i);
        for (std::size_t k = 0; k < id_columns.size(); ++k) out << sb_csv(id_at(s, k)) << ",";
        for (std::size_t k = 0; k < id_columns.size(); ++k)
            out << (d >= 0 ? sb_csv(id_at(samples[static_cast<std::size_t>(d)], k)) : std::string()) << ",";
        const double d_dem = d >= 0 ? basins.basins[static_cast<std::size_t>(d)].dem_area_m2 : k_sb_nan;
        const double d_rep = d >= 0 ? samples[static_cast<std::size_t>(d)].reported_area_m2 : k_sb_nan;
        out << (d >= 0 ? "nested" : "none") << "," << sb_csv(sb_join_labels(b.duplicates, samples)) << ","
            << sb_num(b.dem_area_m2 / 1e6) << "," << sb_num(s.reported_area_m2 / 1e6) << ","
            << sb_num(d_dem / 1e6) << "," << sb_num(d_rep / 1e6) << "," << b.nesting_group << "\n";
    }
}

void write_sample_basins_ksn_csv(const std::string& path, const std::vector<lsdtt_basin_sample>& samples,
                                 const lsdtt_sample_basins_result& basins,
                                 const std::vector<lsdtt_sample_basin_ksn>& ksn,
                                 const std::vector<std::string>& id_columns, double m_over_n, double A_0)
{
    std::ofstream out = sb_open_out(path);
    for (const auto& c : id_columns) out << sb_csv(c) << ",";
    out << "m_over_n,A_0,k_sn,n_reaches,n_reaches_qualifying,"
           "k_sn_reach_iqr_over_median,k_sn_chi_z_slope,chi_z_r_squared,k_sn_segment_median,"
           "k_sn_chi_weighted_mean\n";
    std::unordered_map<std::int64_t, std::size_t> ksn_of;
    for (std::size_t i = 0; i < ksn.size(); ++i) ksn_of[ksn[i].outlet_flat] = i;
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        const auto& s = samples[i];
        const auto& b = basins.basins[i];
        if (s.status != "ok" || b.outlet_flat < 0) continue;
        const auto it = ksn_of.find(b.outlet_flat);
        const lsdtt_sample_basin_ksn none;
        const auto& k = it == ksn_of.end() ? none : ksn[it->second];
        for (std::size_t c = 0; c < id_columns.size(); ++c)
            out << sb_csv(c < s.id_values.size() ? s.id_values[c] : std::string()) << ",";
        out << sb_num(m_over_n) << "," << sb_num(A_0) << "," << sb_num(k.reach_median) << ","
            << k.n_reaches << ","
            << k.n_reaches_qualifying << "," << sb_num(k.iqr_over_median) << "," << sb_num(k.chi_z_slope) << ","
            << sb_num(k.chi_z_r_squared) << "," << sb_num(k.segment_median) << ","
            << sb_num(k.chi_weighted_mean) << "\n";
    }
}

void write_sample_basins_chi_steady_state_csv(const std::string& path,
                                              const std::vector<lsdtt_basin_sample>& samples,
                                              const lsdtt_sample_basins_result& basins,
                                              const lsdtt_chi_steady_state_result& scores,
                                              const std::vector<std::string>& id_columns, double A_0)
{
    std::ofstream out = sb_open_out(path);
    for (const auto& c : id_columns) out << sb_csv(c) << ",";
    out << "A_0," << chi_steady_state_summary_csv_columns() << "\n";
    std::unordered_map<std::int64_t, std::size_t> summary_of;
    for (std::size_t i = 0; i < scores.basins.size(); ++i) summary_of[scores.basins[i].outlet_flat] = i;
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        const auto& s = samples[i];
        const auto& b = basins.basins[i];
        if (s.status != "ok" || b.outlet_flat < 0) continue;
        lsdtt_chi_steady_state_basin_summary none;
        none.outlet_flat = b.outlet_flat;
        none.status = "not_scored";
        const auto it = summary_of.find(b.outlet_flat);
        const auto& row = it == summary_of.end() ? none : scores.basins[it->second];
        for (std::size_t c = 0; c < id_columns.size(); ++c)
            out << sb_csv(c < s.id_values.size() ? s.id_values[c] : std::string()) << ",";
        out << sb_num(A_0) << ",";
        write_chi_steady_state_summary_csv_fields(out, row);
        out << "\n";
    }
}

void write_sample_basins_chi_steady_state_sweep_csv(const std::string& path,
                                                    const std::vector<lsdtt_basin_sample>& samples,
                                                    const lsdtt_sample_basins_result& basins,
                                                    const lsdtt_chi_steady_state_result& scores,
                                                    const std::vector<std::string>& id_columns, double A_0)
{
    std::ofstream out = sb_open_out(path);
    for (const auto& c : id_columns) out << sb_csv(c) << ",";
    out << "A_0," << chi_steady_state_sweep_csv_columns() << "\n";
    // The sweep rows of each outlet, in the order scored (ascending m/n).
    std::unordered_map<std::int64_t, std::vector<std::size_t>> rows_of;
    for (std::size_t i = 0; i < scores.sweep.size(); ++i) rows_of[scores.sweep[i].outlet_flat].push_back(i);
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        const auto& s = samples[i];
        const auto& b = basins.basins[i];
        if (s.status != "ok" || b.outlet_flat < 0) continue;
        const auto it = rows_of.find(b.outlet_flat);
        if (it == rows_of.end()) continue;
        for (const std::size_t r : it->second)
        {
            for (std::size_t c = 0; c < id_columns.size(); ++c)
                out << sb_csv(c < s.id_values.size() ? s.id_values[c] : std::string()) << ",";
            out << sb_num(A_0) << ",";
            write_chi_steady_state_sweep_csv_fields(out, scores.sweep[r]);
            out << "\n";
        }
    }
}

namespace
{

// One table over the networks of `scores`, keyed by sample: `n_rows` rows per
// network, the fields of row i written by `fields`.
template <typename NRows, typename Fields>
void write_sample_network_csv(const std::string& path, const std::vector<lsdtt_basin_sample>& samples,
                              const lsdtt_sample_basins_result& basins,
                              const lsdtt_chi_steady_state_result& scores,
                              const std::vector<std::string>& id_columns, double A_0,
                              const std::string& columns, NRows n_rows, Fields fields)
{
    std::ofstream out = sb_open_out(path);
    for (const auto& c : id_columns) out << sb_csv(c) << ",";
    out << "A_0," << columns << "\n";
    std::unordered_map<std::int64_t, std::size_t> network_of;
    for (std::size_t i = 0; i < scores.networks.size(); ++i) network_of[scores.networks[i].outlet_flat] = i;
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        const auto& s = samples[i];
        const auto it = network_of.find(basins.basins[i].outlet_flat);
        if (s.status != "ok" || it == network_of.end()) continue;
        std::ostringstream key;
        for (std::size_t c = 0; c < id_columns.size(); ++c)
            key << sb_csv(c < s.id_values.size() ? s.id_values[c] : std::string()) << ",";
        key << sb_num(A_0) << ",";
        const auto& n = scores.networks[it->second];
        for (std::size_t r = 0; r < n_rows(n); ++r)
        {
            out << key.str();
            fields(out, n, r);
            out << "\n";
        }
    }
}

} // namespace

void write_sample_basins_chi_steady_state_points_csv(const std::string& path,
                                                     const std::vector<lsdtt_basin_sample>& samples,
                                                     const lsdtt_sample_basins_result& basins,
                                                     const lsdtt_chi_steady_state_result& scores,
                                                     const std::vector<std::string>& id_columns, double A_0)
{
    write_sample_network_csv(path, samples, basins, scores, id_columns, A_0, chi_steady_state_points_csv_columns(),
                             [](const lsdtt_chi_steady_state_network& n) { return n.chi.size(); },
                             write_chi_steady_state_points_csv_fields);
}

void write_sample_basins_chi_steady_state_misfit_bins_csv(const std::string& path,
                                                          const std::vector<lsdtt_basin_sample>& samples,
                                                          const lsdtt_sample_basins_result& basins,
                                                          const lsdtt_chi_steady_state_result& scores,
                                                          const std::vector<std::string>& id_columns, double A_0)
{
    write_sample_network_csv(path, samples, basins, scores, id_columns, A_0,
                             chi_steady_state_misfit_bins_csv_columns(),
                             [](const lsdtt_chi_steady_state_network& n) { return n.bins.size(); },
                             write_chi_steady_state_misfit_bins_csv_fields);
}

std::size_t write_sample_basin_polygons(const std::string& path, const lsdtt_flow_base& flow,
                                        const std::vector<const lsdtt_basin_sample*>& samples,
                                        const lsdtt_sample_basins_result& basins, const std::string& crs_wkt,
                                        vector_output_format format, const std::string& layer_name)
{
    lsdtt_vector_schema schema;
    schema.field_names = {"sample_id", "status", "nesting_group", "dem_area_km2", "reported_area_km2",
                          "area_ratio"};
    schema.field_types = {lsdtt_vector_field_type::string_type, lsdtt_vector_field_type::string_type,
                          lsdtt_vector_field_type::int64_type, lsdtt_vector_field_type::double_type,
                          lsdtt_vector_field_type::double_type, lsdtt_vector_field_type::double_type};
    lsdtt_data_loader loader;
    loader.begin_vector_write(path, layer_name, schema, crs_wkt, format, false);
    std::size_t n = 0;
    auto dv = [](double v) -> lsdtt_vector_field_value {
        if (std::isfinite(v)) return v;
        return std::monostate{};
    };
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        const auto& b = basins.basins[i];
        if (!b.complete || b.outlet_flat < 0) continue;
        const lsdtt_basin_cpu basin(b.outlet_flat, flow);
        lsdtt_vector_record rec =
            basin.get_basin_outline().get_outline_as_polygon_record(static_cast<std::int32_t>(i));
        rec.field_values = {samples[i]->sample_id,
                            samples[i]->status.empty() ? std::string("kept") : samples[i]->status,
                            static_cast<std::int64_t>(b.nesting_group), dv(b.dem_area_m2 / 1e6),
                            dv(samples[i]->reported_area_m2 / 1e6), dv(b.area_ratio)};
        if (write_polygon_record(loader, rec)) ++n;
    }
    loader.finish_vector_write();
    return n;
}

} // namespace lsdtt
