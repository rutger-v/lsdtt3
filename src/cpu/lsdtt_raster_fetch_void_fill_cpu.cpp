// lsdtt_raster_fetch_void_fill_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See lsdtt_raster_fetch_void_fill_cpu.hpp.

#include "lsdtt_raster_fetch_void_fill_cpu.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "gdal.h"
#include "cpl_conv.h"
#include "cpl_string.h"
#include "cpl_vsi.h"
#include "ogr_srs_api.h"

#include "../core/lsdtt_data_loader.hpp"
#include "../core/lsdtt_raster_fetch_detail.hpp"
#include "../core/lsdtt_raster_warp.hpp"
#include "../core/lsdtt_secret.hpp"
#include "lsdtt_vector_rasterise_cpu.hpp"

namespace lsdtt {

namespace {

std::string lower_ascii(std::string s)
{
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

std::string trimmed(const std::string& s)
{
    const std::size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    const std::size_t b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

std::string percent_text(double value)
{
    char buffer[64];
    std::snprintf(buffer, sizeof(buffer), "%.2f", value);
    return buffer;
}

lsdtt_void_fill_stage_result failed(const std::string& message)
{
    lsdtt_void_fill_stage_result r;
    r.ok = false;
    r.message = message;
    return r;
}

// The EPSG code a CRS carries as its authority (identified when the WKT has
// none), or 0. The loader leaves lsdtt_raster_meta::epsg_code at 0.
int epsg_of(const lsdtt_raster_meta& meta)
{
    if (meta.epsg_code > 0) return meta.epsg_code;
    if (meta.crs_wkt.empty()) return 0;
    OGRSpatialReferenceH srs = OSRNewSpatialReference(nullptr);
    int epsg = 0;
    if (OSRSetFromUserInput(srs, meta.crs_wkt.c_str()) == OGRERR_NONE)
    {
        if (OSRGetAuthorityCode(srs, nullptr) == nullptr) OSRAutoIdentifyEPSG(srs);
        const char* name = OSRGetAuthorityName(srs, nullptr);
        const char* code = OSRGetAuthorityCode(srs, nullptr);
        if (name != nullptr && code != nullptr && std::string(name) == "EPSG")
            epsg = std::atoi(code);
    }
    OSRDestroySpatialReference(srs);
    return epsg;
}

void_fill_detail::secondary_fetcher& fetcher_hook()
{
    static void_fill_detail::secondary_fetcher fetcher;
    return fetcher;
}

// Removes the /vsimem staging file of the secondary (and any sidecar GDAL
// made beside it) on every exit path.
class secondary_staging_guard
{
public:
    secondary_staging_guard()
    {
        static int counter = 0;
        path_ = "/vsimem/lsdtt_void_fill_secondary_" + std::to_string(++counter) + ".tif";
    }
    ~secondary_staging_guard()
    {
        VSIUnlink(path_.c_str());
        VSIUnlink((path_ + ".aux.xml").c_str());
        VSIUnlink((path_ + ".msk").c_str());
    }
    secondary_staging_guard(const secondary_staging_guard&)            = delete;
    secondary_staging_guard& operator=(const secondary_staging_guard&) = delete;

    const std::string& path() const { return path_; }

private:
    std::string path_;
};

// The LSDTT_* metadata items of a raster, in file order.
std::vector<std::pair<std::string, std::string>> lsdtt_metadata_items(const std::string& path)
{
    std::vector<std::pair<std::string, std::string>> items;
    CPLPushErrorHandler(CPLQuietErrorHandler);
    GDALDatasetH ds = GDALOpen(path.c_str(), GA_ReadOnly);
    CPLPopErrorHandler();
    if (ds == nullptr) return items;
    CSLConstList md = GDALGetMetadata(ds, nullptr);
    for (int i = 0; md != nullptr && md[i] != nullptr; ++i)
    {
        const std::string entry = md[i];
        const std::size_t eq = entry.find('=');
        if (entry.rfind("LSDTT_", 0) == 0 && eq != std::string::npos)
            items.emplace_back(entry.substr(0, eq), entry.substr(eq + 1));
    }
    GDALClose(ds);
    return items;
}

std::string item_value(const std::vector<std::pair<std::string, std::string>>& items,
                       const std::string& key)
{
    for (const auto& kv : items)
        if (kv.first == key) return kv.second;
    return "";
}

void write_code_raster(const lsdtt_void_fill_result& fill,
                       const lsdtt_raster_meta&      grid,
                       const std::string&            path,
                       raster_output_format          format)
{
    const std::vector<uint8_t>& codes = fill.code.get_vector();
    std::vector<float> values(codes.begin(), codes.end());
    lsdtt_raster_meta meta = grid;
    meta.no_data_value = 255.0;   // 0 is a code (valid primary), not nodata
    lsdtt_data_loader writer;
    writer.write_full(values, meta, path, format, lsdtt_pixel_type::uint8);
}

} // namespace

// -----------------------------------------------------------------------------
// Options
// -----------------------------------------------------------------------------
std::string check_void_fill_options(const lsdtt_void_fill_options& options,
                                    bool                            has_secondary,
                                    const std::string&              secondary_parameter)
{
    void_fill_method method;
    void_fill_scope  scope;
    try
    {
        method = parse_void_fill_method(options.method);
        scope  = parse_void_fill_scope(options.scope);
    }
    catch (const std::exception& e)
    {
        return e.what();
    }
    if (void_fill_method_needs_secondary(method) && !has_secondary)
        return "nodata_fill_method_choice " + options.method + " fills from a secondary DEM, "
               "and none is given: set " + secondary_parameter + ", or choose laplacian, "
               "iterative_weighted_average or flat_minimum";
    if (scope == void_fill_scope::all)
    {
        if (!void_fill_method_needs_secondary(method))
            return "nodata_fill_scope_choice all fills voids that touch the raster edge, "
                   "which needs nodata_fill_method_choice delta_surface or secondary_direct "
                   "(a membrane extrapolated off the edge is refused), not " + options.method;
        if (!has_secondary)
            return "nodata_fill_scope_choice all needs a secondary DEM: set " +
                   secondary_parameter;
    }
    if (!(options.sea_tolerance_metres >= 0.0))
        return "nodata_fill_sea_tolerance_metres must be >= 0";
    if (options.max_iter < 1) return "nodata_fill_max_iter must be >= 1";
    return "";
}

// -----------------------------------------------------------------------------
// Datum guard
// -----------------------------------------------------------------------------
std::string read_vertical_datum_tag(const std::string& raster_path)
{
    const std::string value =
        trimmed(item_value(lsdtt_metadata_items(raster_path), "LSDTT_VERTICAL_DATUM"));
    if (value.empty() || lower_ascii(value).rfind("not recorded", 0) == 0) return "";
    return value;
}

lsdtt_void_fill_datum_check check_void_fill_datums(const std::string& primary_datum,
                                                   const std::string& secondary_datum,
                                                   const std::string& primary_label,
                                                   const std::string& secondary_label,
                                                   bool               allow_mismatch)
{
    lsdtt_void_fill_datum_check c;
    const std::string p = trimmed(primary_datum);
    const std::string s = trimmed(secondary_datum);
    if (p.empty() || s.empty())
    {
        std::string missing;
        if (p.empty()) missing = primary_label;
        if (s.empty()) missing += (missing.empty() ? "" : " and ") + secondary_label;
        c.warnings.push_back(
            "the vertical datum of " + missing + " is not recorded (no LSDTT_VERTICAL_DATUM "
            "tag): the fill assumes " + primary_label + " (" + (p.empty() ? "unknown" : p) +
            ") and " + secondary_label + " (" + (s.empty() ? "unknown" : s) +
            ") are on the same vertical datum. A datum offset would appear as a step at "
            "every void rim (delta_surface absorbs a constant offset, secondary_direct "
            "does not)");
        return c;
    }
    if (lower_ascii(p) == lower_ascii(s)) return c;

    const std::string text = "the vertical datum of " + primary_label + " is " + p +
                             " but that of " + secondary_label + " is " + s;
    if (allow_mismatch)
    {
        c.warnings.push_back(text + "; filling anyway (nodata_fill_allow_datum_mismatch: "
                             "true). The fill carries the datum difference");
        return c;
    }
    c.ok = false;
    c.message = text + ". Filling one from the other would carry the datum difference "
                "(a geoid-ellipsoid offset is tens of metres) into every filled cell. "
                "Convert one to the other's datum (e.g. lsdtt-raster-calculator), or set "
                "nodata_fill_allow_datum_mismatch: true to fill anyway";
    return c;
}

// -----------------------------------------------------------------------------
// The secondary on the primary grid
// -----------------------------------------------------------------------------
lsdtt_raster_cpu secondary_on_primary_grid(const lsdtt_raster_cpu& primary,
                                           const std::string&      secondary_path,
                                           const std::string&      resampling)
{
    const lsdtt_raster_meta& grid = primary.get_meta();
    lsdtt_warp_options wopt;
    wopt.resampling_method = resampling;
    wopt.output_format = raster_output_format::gtiff;
    wopt.error_if_no_overlap = true;
    wopt.force_float32 = true;
    wopt.invalidate_incomplete_kernels = true;
    lsdtt_raster_tile tile = warp_raster_to_grid_in_memory(secondary_path, grid, wopt);

    // On the primary's grid, with its nodata value, whatever the source's.
    const float nodata = static_cast<float>(grid.no_data_value);
    for (std::size_t i = 0; i < tile.data.size(); ++i)
        if (tile.mask[i] == 0u || !std::isfinite(tile.data[i]) || tile.meta.is_nodata(tile.data[i]))
        {
            tile.data[i] = nodata;
            tile.mask[i] = 0u;
        }
    return lsdtt_raster_cpu(std::move(tile.data), std::move(tile.mask), grid);
}

// -----------------------------------------------------------------------------
// fill_raster_voids
// -----------------------------------------------------------------------------
lsdtt_void_fill_stage_result fill_raster_voids(
    const lsdtt_raster_cpu&              primary,
    const std::string&                   primary_datum,
    const std::string&                   secondary_path,
    const std::string&                   secondary_label,
    const lsdtt_array2d<uint8_t>*        sea_mask,
    const lsdtt_array2d<uint8_t>*        land_mask,
    const lsdtt_void_fill_stage_options& options)
{
    const bool has_secondary = !secondary_path.empty();
    const std::string option_error =
        check_void_fill_options(options.fill, has_secondary, "a secondary DEM");
    if (!option_error.empty()) return failed(option_error);

    lsdtt_void_fill_stage_result r;
    const std::string label = secondary_label.empty() ? secondary_path : secondary_label;

    lsdtt_raster_cpu secondary;
    if (has_secondary)
    {
        const lsdtt_void_fill_datum_check datums = check_void_fill_datums(
            primary_datum, read_vertical_datum_tag(secondary_path), "the DEM",
            "the void-fill secondary (" + label + ")", options.allow_datum_mismatch);
        r.warnings.insert(r.warnings.end(), datums.warnings.begin(), datums.warnings.end());
        if (!datums.ok)
        {
            lsdtt_void_fill_stage_result refused = failed(datums.message);
            refused.warnings = r.warnings;
            return refused;
        }
        try
        {
            secondary = secondary_on_primary_grid(primary, secondary_path, options.resampling);
        }
        catch (const std::exception& e)
        {
            lsdtt_void_fill_stage_result bad = failed(
                "could not put the void-fill secondary (" + label + ") onto the DEM grid: " +
                e.what());
            bad.warnings = r.warnings;
            return bad;
        }
    }

    try
    {
        r.fill = fill_voids(primary, has_secondary ? &secondary : nullptr, sea_mask, land_mask,
                            options.fill);
    }
    catch (const std::exception& e)
    {
        lsdtt_void_fill_stage_result bad = failed(std::string("void fill: ") + e.what());
        bad.warnings = r.warnings;
        return bad;
    }

    const lsdtt_void_fill_result& f = r.fill;
    const double n_cells = static_cast<double>(primary.n_rows()) * primary.n_cols();
    const double n_void  = static_cast<double>(f.n_void);
    if (n_cells > 0.0) r.void_percent = 100.0 * n_void / n_cells;
    if (n_void > 0.0)
    {
        r.filled_percent = 100.0 * static_cast<double>(f.n_filled_algorithmic +
                                                       f.n_filled_secondary +
                                                       f.n_flat_minimum) / n_void;
        r.left_percent = 100.0 * static_cast<double>(f.n_left) / n_void;
        r.sea_percent  = 100.0 * static_cast<double>(f.n_sea) / n_void;
    }

    // An all-void primary: every void touches the edge, so scope interior
    // fills nothing (only the sea rule can apply).
    if (n_cells > 0.0 && f.n_void == static_cast<std::int64_t>(n_cells) &&
        options.fill.scope == "interior")
    {
        r.warnings.push_back(
            "the DEM has no valid cells, so every void touches the raster edge and "
            "nodata_fill_scope_choice: interior fills none of it (" +
            std::to_string(f.n_left) + " cells left nodata, code 4; " +
            std::to_string(f.n_sea) + " sea, code 6). Set nodata_fill_scope_choice: all "
            "to fill it from the secondary");
    }

    r.provenance = {
        {"LSDTT_NODATA_FILL_METHOD", options.fill.method + " (scope " + options.fill.scope + ")"},
        {"LSDTT_NODATA_FILL_SECONDARY", has_secondary ? label : std::string("none")},
        {"LSDTT_NODATA_VOID_PERCENT", percent_text(r.void_percent)},
        {"LSDTT_NODATA_FILLED_PERCENT", percent_text(r.filled_percent)},
        {"LSDTT_NODATA_LEFT_PERCENT", percent_text(r.left_percent)},
        {"LSDTT_NODATA_SEA_PERCENT", percent_text(r.sea_percent)}};

    if (!options.code_raster_path.empty())
    {
        try
        {
            write_code_raster(f, primary.get_meta(), options.code_raster_path,
                              options.code_raster_format);
            r.code_raster_path = options.code_raster_path;
        }
        catch (const std::exception& e)
        {
            lsdtt_void_fill_stage_result bad = failed(
                "could not write the void-fill code raster " + options.code_raster_path +
                ": " + e.what());
            bad.warnings = r.warnings;
            return bad;
        }
    }

    r.ok = true;
    r.message = f.summary;
    return r;
}

// -----------------------------------------------------------------------------
// fill_dem_file_voids
// -----------------------------------------------------------------------------
lsdtt_sea_land_masks sea_and_land_from_vector(const lsdtt_raster_cpu&   dem,
                                              const std::string&        vector_path,
                                              const std::string&        layer,
                                              const sea_mask_options&   options,
                                              std::vector<std::string>& notes)
{
    const vector_layer_grid_geometry vg = read_vector_layer_on_grid(dem, vector_path, layer);
    notes.push_back("Sea mask file: " + vector_path + " (layer " + vg.layer_name + "): " +
                    std::to_string(vg.n_polygon_features) + " polygon and " +
                    std::to_string(vg.n_line_features) + " line feature(s) meeting the DEM" +
                    (vg.n_other_features ? ", " + std::to_string(vg.n_other_features) +
                                               " other(s) ignored"
                                         : std::string()));
    if (vg.n_polygon_features > 0 && vg.n_line_features > 0)
        throw std::invalid_argument("the file holds both polygons and lines; give one kind");
    sea_mask_result sr;
    if (vg.n_polygon_features > 0)   sr = sea_mask_from_polygons(dem, vg.polygon_cover, options);
    else if (vg.n_line_features > 0) sr = sea_mask_from_lines(dem, vg.line_cells, vg.lines, options);
    else
    {
        sr.sea.assign(dem.get_mask().size(), 0);
        sr.notes.push_back("no polygon or line of the sea mask meets the DEM: no sea, all land");
    }
    for (const std::string& n : sr.notes) notes.push_back(n);
    if (!sr.side_used.empty())
        notes.push_back("Side: " + sr.side_used +
                        (sr.evidence.empty() ? std::string() : " (" + sr.evidence + ")"));

    const int nr = dem.n_rows(), nc = dem.n_cols();
    lsdtt_sea_land_masks m;
    m.sea.resize(nr, nc, uint8_t{0});
    m.land.resize(nr, nc, uint8_t{1});
    m.fell_back = sr.fell_back;
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
            if (sr.sea[static_cast<std::size_t>(r) * nc + c] != 0)
            {
                m.sea(r, c)  = 1;
                m.land(r, c) = 0;
                ++m.n_sea;
            }
    notes.push_back("Sea mask: " + std::to_string(m.n_sea) + " cell(s) on the sea side" +
                    (sr.fell_back ? " (fallback band after a leak)" : ""));
    return m;
}

lsdtt_void_fill_stage_result fill_dem_file_voids(
    const std::string&                   dem_path,
    const std::string&                   secondary_path,
    const std::string&                   secondary_label,
    const lsdtt_void_fill_stage_options& options)
{
    lsdtt_raster_cpu primary;
    try
    {
        lsdtt_data_loader loader;
        loader.open_raster(dem_path);
        primary = lsdtt_raster_cpu(loader);
    }
    catch (const std::exception& e)
    {
        return failed("could not read the DEM " + dem_path + " for the void fill: " + e.what());
    }

    // The fetch's provenance survives the rewrite.
    const std::vector<std::pair<std::string, std::string>> kept = lsdtt_metadata_items(dem_path);
    std::string primary_datum = trimmed(item_value(kept, "LSDTT_VERTICAL_DATUM"));
    if (lower_ascii(primary_datum).rfind("not recorded", 0) == 0) primary_datum.clear();

    lsdtt_sea_land_masks masks;
    std::vector<std::string> sea_notes;
    const bool have_vector = !options.sea_vector_path.empty();
    if (have_vector)
    {
        try
        {
            masks = sea_and_land_from_vector(primary, options.sea_vector_path,
                                             options.sea_vector_layer,
                                             options.sea_vector_options, sea_notes);
        }
        catch (const std::exception& e)
        {
            return failed("sea_mask_fname " + options.sea_vector_path + ": " + e.what());
        }
    }

    lsdtt_void_fill_stage_result r = fill_raster_voids(
        primary, primary_datum, secondary_path, secondary_label,
        have_vector ? &masks.sea : nullptr, have_vector ? &masks.land : nullptr, options);
    r.notes.insert(r.notes.begin(), sea_notes.begin(), sea_notes.end());
    if (masks.fell_back)
        r.warnings.push_back("sea_mask_fname: the coastline flood leaked to the land side (a gap, "
                             "or lines that do not cross the DEM); the sea side within "
                             "sea_mask_max_distance_metres was used instead");
    if (!r.ok) return r;

    try
    {
        lsdtt_raster_cpu& filled = r.fill.filled;
        std::vector<float> values = filled.get_data();
        const std::vector<uint8_t>& mask = filled.get_mask();
        const float nodata = static_cast<float>(filled.get_meta().no_data_value);
        for (std::size_t i = 0; i < values.size(); ++i)
            if (mask[i] == 0u) values[i] = nodata;
        lsdtt_data_loader writer;
        writer.write_full(values, filled.get_meta(), dem_path, raster_output_format::gtiff);
    }
    catch (const std::exception& e)
    {
        return failed("could not write the filled DEM " + dem_path + ": " + e.what());
    }

    std::vector<std::pair<std::string, std::string>> items = kept;
    items.insert(items.end(), r.provenance.begin(), r.provenance.end());
    std::string error;
    if (!fetch_detail::stamp_provenance(dem_path, items, error))
        return failed("the filled DEM was written but its provenance was not: " + error);
    return r;
}

// -----------------------------------------------------------------------------
// The fetch stage
// -----------------------------------------------------------------------------
double void_fill_secondary_pad_metres(double secondary_pixel_metres,
                                      const std::string& resampling)
{
    const std::string r = lower_ascii(resampling);
    double kernel = 4.0;
    if (r == "near" || r == "nearest") kernel = 1.0;
    else if (r == "bilinear") kernel = 2.0;
    else if (r == "cubic" || r == "cubicspline") kernel = 4.0;
    else if (r == "lanczos") kernel = 6.0;
    return (1.0 + kernel) * secondary_pixel_metres;
}

lsdtt_void_fill_stage_result fill_fetched_dem_voids(
    const std::string&                     dem_path,
    const lsdtt_fetch_options&             primary_options,
    const lsdtt_fetched_void_fill_options& options)
{
    const lsdtt_dem_source_info& info = dem_source_info(options.secondary_source);
    const std::string product = "the void-fill secondary, " + info.title + " (" + info.name + ")";

    const std::string option_error =
        check_void_fill_options(options.stage.fill, true, "nodata_fill_secondary_source");
    if (!option_error.empty()) return failed(option_error);

    lsdtt_raster_meta grid;
    try
    {
        lsdtt_data_loader loader;
        loader.open_raster(dem_path);
        grid = loader.get_meta();
    }
    catch (const std::exception& e)
    {
        return failed("could not read the fetched DEM " + dem_path + ": " + e.what());
    }

    // ---- the secondary request ----
    lsdtt_fetch_options so;
    so.source = options.secondary_source;
    so.api_key = options.secondary_api_key;
    so.resampling = primary_options.resampling;
    so.no_data_value = primary_options.no_data_value;
    so.size_px = 0;
    so.cache_dir.clear();
    so.max_output_pixels = primary_options.max_output_pixels;
    so.max_download_megabytes = primary_options.max_download_megabytes;
    so.max_tiles = primary_options.max_tiles;
    so.request_delay_milliseconds = primary_options.request_delay_milliseconds;
    so.http_timeout_seconds = primary_options.http_timeout_seconds;
    so.http_connect_timeout_seconds = primary_options.http_connect_timeout_seconds;
    so.http_max_retry = primary_options.http_max_retry;
    so.diagnose_link_failures = primary_options.diagnose_link_failures;
    so.allow_no_valid_cells = true;   // no secondary there: nothing is filled from it
    so.void_fill_secondary = true;

    const double native = info.default_resolution_metres > 0.0 ? info.default_resolution_metres
                                                                : 30.0;
    if (primary_options.use_frame)
    {
        // Straight into the primary's frame: the secondary lands on the
        // primary grid in one resampling (fetch_dem pads the frame itself).
        so.use_frame = true;
        so.frame = primary_options.frame;
        so.grid_spacing = primary_options.frame.cell_size;
        so.target_epsg = 0;
        so.frame_file_path.clear();
    }
    else
    {
        const lsdtt_bounds_from_vector_result footprint = bounds_from_vector_file(dem_path);
        if (!footprint.ok)
            return failed("could not find the WGS84 footprint of " + dem_path +
                          " for the void-fill secondary: " + footprint.message);
        const double pad = void_fill_secondary_pad_metres(native, so.resampling);
        const double metres_per_degree = 111320.0;
        const double max_abs_lat = std::min(89.0, std::max(std::abs(footprint.south),
                                                           std::abs(footprint.north)));
        const double dlat = pad / metres_per_degree;
        const double dlon = pad / (metres_per_degree * std::cos(max_abs_lat * 3.14159265358979323846 / 180.0));
        so.west  = std::max(-180.0, footprint.west - dlon);
        so.east  = std::min( 180.0, footprint.east + dlon);
        so.south = std::max( -90.0, footprint.south - dlat);
        so.north = std::min(  90.0, footprint.north + dlat);
        const int primary_epsg = epsg_of(grid);
        so.target_epsg = primary_epsg > 0 ? primary_epsg : primary_options.target_epsg;
        so.grid_spacing = native;
    }

    secondary_staging_guard staging;
    const void_fill_detail::secondary_fetcher& hook = fetcher_hook();
    const lsdtt_fetch_result fetched =
        hook ? hook(so, staging.path()) : fetch_dem(so, staging.path());

    if (!fetched.ok)
    {
        lsdtt_void_fill_stage_result r;
        r.ok = false;
        r.secondary_fetch_failed = true;
        r.secondary_link_stale = fetched.link_stale;
        const std::string reason = mask_secret(fetched.message, so.api_key);
        // A stale link's message is the standard text, which names the
        // void-fill secondary in its "You were trying to download" line.
        r.message = fetched.link_stale
                        ? reason
                        : "could not fetch " + product + (fetched.skipped ? " (skipped)" : "") +
                              ": " + reason;
        return r;
    }

    std::string label = item_value(fetched.provenance, "LSDTT_DEM_SOURCE");
    if (label.empty()) label = info.name;
    const std::string dataset = item_value(fetched.provenance, "LSDTT_SOURCE_DATASET");
    if (!dataset.empty()) label += ", dataset " + dataset;

    lsdtt_void_fill_stage_result r = fill_dem_file_voids(dem_path, staging.path(), label,
                                                         options.stage);
    for (const std::string& w : fetched.warnings) r.warnings.push_back("void-fill secondary: " + w);
    r.secondary_tiles = fetched.tiles;
    r.secondary_licence = info.licence_attribution;
    return r;
}

void_fill_detail::secondary_fetcher void_fill_detail::set_secondary_fetcher(
    secondary_fetcher fetcher)
{
    secondary_fetcher previous = fetcher_hook();
    fetcher_hook() = std::move(fetcher);
    return previous;
}

} // namespace lsdtt
