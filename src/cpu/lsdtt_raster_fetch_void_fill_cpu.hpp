// lsdtt_raster_fetch_void_fill_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// The void-fill stage of lsdtt-fetch-raster and lsdtt-raster-preprocessing:
// everything around fill_voids (lsdtt_raster_nodata_filling_cpu.hpp) that
// needs files, GDAL or the fetch library.
//
//   * the secondary DEM is put onto the primary's grid (in memory,
//     warp_raster_to_grid_in_memory), whatever its CRS and cell size;
//   * the vertical-datum guard (LSDTT_VERTICAL_DATUM on each side);
//   * the provenance items (LSDTT_NODATA_FILL_*) and the code raster;
//   * for a fetched DEM, the secondary fetch itself: over the primary's WGS84
//     footprint padded by one secondary pixel plus the resampling kernel,
//     staged in /vsimem and removed on every exit path, so nothing but the
//     asked outputs is left on disk.
//
// This lives in src/cpu, not beside the fetch library in src/core, because it
// calls fill_voids (lsdtt3_cpu), and lsdtt3_cpu already depends on lsdtt3_core.
// The CLIs and (later) the Python bindings call these routines, so both reach
// the same fill with the same options.
// -----------------------------------------------------------------------------

#pragma once

#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "lsdtt_raster_cpu.hpp"
#include "lsdtt_raster_nodata_filling_cpu.hpp"
#include "lsdtt_sea_mask_cpu.hpp"
#include "../core/lsdtt_raster_fetch.hpp"
#include "../utils/lsdtt_array2d.hpp"

namespace lsdtt {

// -----------------------------------------------------------------------------
// Options shared by both CLIs
// -----------------------------------------------------------------------------
struct lsdtt_void_fill_stage_options
{
    lsdtt_void_fill_options fill;          // method, scope, sea tolerance, max_iter, ...
    std::string resampling = "cubic";      // the warp of the secondary onto the primary grid
    bool allow_datum_mismatch = false;     // fill even when both datum tags differ
    std::string code_raster_path;          // empty: the code raster is not written
    raster_output_format code_raster_format = raster_output_format::gtiff;

    // fill_dem_file_voids only (lsdtt-fetch-raster sea_mask_fname): a vector of
    // sea or land polygons, or a coastline, read onto the DEM grid
    // (read_vector_layer_on_grid + lsdtt_sea_mask_cpu). Void cells on its sea
    // side are sea (code 6); every other cell is land (land_mask), so no other
    // sea rule applies. Empty: none.
    std::string      sea_vector_path;
    std::string      sea_vector_layer;
    sea_mask_options sea_vector_options;
};

// -----------------------------------------------------------------------------
// Result of one fill stage
// -----------------------------------------------------------------------------
struct lsdtt_void_fill_stage_result
{
    bool ok = false;
    std::string message;                   // why it failed, or a one-line summary
    std::vector<std::string> warnings;     // for the caller to print (datum, all-void, ...)
    std::vector<std::string> notes;        // information for the log (the sea vector)

    lsdtt_void_fill_result fill;           // the filled raster, the codes and counts

    // Percentages of the VOID cells (they sum to 100), and the voids as a
    // percentage of all cells.
    double void_percent   = 0.0;
    double filled_percent = 0.0;           // codes 1, 2, 3, 5
    double left_percent   = 0.0;           // code 4
    double sea_percent    = 0.0;           // code 6

    // LSDTT_NODATA_FILL_METHOD, LSDTT_NODATA_FILL_SECONDARY,
    // LSDTT_NODATA_VOID_PERCENT, LSDTT_NODATA_FILLED_PERCENT,
    // LSDTT_NODATA_LEFT_PERCENT, LSDTT_NODATA_SEA_PERCENT.
    std::vector<std::pair<std::string, std::string>> provenance;

    std::string code_raster_path;          // written, or empty

    // Fetch only (fill_fetched_dem_voids): the secondary could not be fetched.
    bool secondary_fetch_failed = false;
    bool secondary_link_stale   = false;
    std::vector<std::string> secondary_tiles;
    std::string secondary_licence;         // the row's licence/attribution text
};

// -----------------------------------------------------------------------------
// check_void_fill_options
//
// The refusals that need no data, so a CLI can stop before any download:
// an unknown method or scope; a method that needs a secondary when none is
// given (has_secondary false); scope all without a secondary or with an
// algorithmic method. Returns "" when the options are usable, else the reason,
// naming the parameters (nodata_fill_method_choice, nodata_fill_scope_choice).
// secondary_parameter names what supplies the secondary in that CLI.
// -----------------------------------------------------------------------------
std::string check_void_fill_options(const lsdtt_void_fill_options& options,
                                    bool                            has_secondary,
                                    const std::string&              secondary_parameter);

// -----------------------------------------------------------------------------
// Vertical-datum guard
//
// read_vertical_datum_tag: the raster's LSDTT_VERTICAL_DATUM metadata item,
// or "" when it has none, the file cannot be opened, or the value says the
// datum is not recorded ("not recorded ...", as the legacy fetch paths stamp
// for datasets of unknown datum).
//
// check_void_fill_datums: both tags present and different (case-insensitive)
// -> refused (ok false, the reason in message) unless allow_mismatch, which
// turns it into a warning; either tag missing -> a warning naming the
// assumption that both are on the same datum; both present and equal ->
// nothing. The labels name the two sides in the text.
// -----------------------------------------------------------------------------
std::string read_vertical_datum_tag(const std::string& raster_path);

struct lsdtt_void_fill_datum_check
{
    bool ok = true;
    std::string message;                   // the refusal
    std::vector<std::string> warnings;
};

lsdtt_void_fill_datum_check check_void_fill_datums(const std::string& primary_datum,
                                                   const std::string& secondary_datum,
                                                   const std::string& primary_label,
                                                   const std::string& secondary_label,
                                                   bool               allow_mismatch);

// -----------------------------------------------------------------------------
// secondary_on_primary_grid
//
// Warps a secondary raster file (any GDAL raster with a CRS, any cell size)
// onto the primary's grid in memory (warp_raster_to_grid_in_memory, Float32,
// with cells whose resampling kernel touched secondary nodata or ran off the
// secondary set to nodata). The result carries the primary's meta exactly, so
// fill_voids accepts it. Throws std::runtime_error on GDAL failure or when the
// two do not overlap.
// -----------------------------------------------------------------------------
lsdtt_raster_cpu secondary_on_primary_grid(const lsdtt_raster_cpu& primary,
                                           const std::string&      secondary_path,
                                           const std::string&      resampling);

// -----------------------------------------------------------------------------
// sea_and_land_from_vector
// The sea and land masks fill_voids takes, from a vector file on the DEM grid:
// sea = the vector's sea side (lsdtt_sea_mask_cpu), land = every other cell.
// Polygons and lines in one file are refused (std::invalid_argument); a file
// with nothing meeting the DEM gives no sea and all land. What was read and
// the side used are appended to notes; a line leak's fallback band too.
// -----------------------------------------------------------------------------
struct lsdtt_sea_land_masks
{
    lsdtt_array2d<uint8_t> sea;
    lsdtt_array2d<uint8_t> land;
    std::int64_t n_sea = 0;
    bool fell_back = false;
};

lsdtt_sea_land_masks sea_and_land_from_vector(const lsdtt_raster_cpu&   dem,
                                              const std::string&        vector_path,
                                              const std::string&        layer,
                                              const sea_mask_options&   options,
                                              std::vector<std::string>& notes);

// -----------------------------------------------------------------------------
// fill_raster_voids
//
// The in-memory stage (lsdtt-raster-preprocessing): datum guard, secondary
// onto the primary grid (when secondary_path is not empty), fill_voids,
// percentages, provenance and, when options.code_raster_path is set, the code
// raster (uint8, the void_fill_code values, nodata 255). Never throws for
// expected conditions: a refusal, a bad option or a GDAL failure comes back
// with ok false.
//
//   primary_datum      the primary's LSDTT_VERTICAL_DATUM ("" if unknown)
//   secondary_label    what the provenance and messages call the secondary
//                      (a source name and dataset, or a file name)
//   sea_mask, land_mask as fill_voids (nullptr: none)
// -----------------------------------------------------------------------------
lsdtt_void_fill_stage_result fill_raster_voids(
    const lsdtt_raster_cpu&              primary,
    const std::string&                   primary_datum,
    const std::string&                   secondary_path,
    const std::string&                   secondary_label,
    const lsdtt_array2d<uint8_t>*        sea_mask,
    const lsdtt_array2d<uint8_t>*        land_mask,
    const lsdtt_void_fill_stage_options& options);

// -----------------------------------------------------------------------------
// fill_dem_file_voids
//
// fill_raster_voids on a DEM file, written back in place: the DEM at
// dem_path is read, filled and rewritten (GeoTIFF, DEFLATE, tiled) with its
// LSDTT_* metadata items kept and the fill's provenance items added. The
// primary datum is the file's own tag. Nothing is written when the fill is
// refused or fails.
// -----------------------------------------------------------------------------
lsdtt_void_fill_stage_result fill_dem_file_voids(
    const std::string&                   dem_path,
    const std::string&                   secondary_path,
    const std::string&                   secondary_label,
    const lsdtt_void_fill_stage_options& options);

// -----------------------------------------------------------------------------
// fill_fetched_dem_voids
//
// The fill stage of lsdtt-fetch-raster, after a successful fetch of the
// primary to dem_path (the raw fetch, as cached):
//   1. the secondary request: the primary's WGS84 footprint padded by one
//      secondary pixel plus the resampling kernel (pad_metres below), at the
//      secondary's native resolution (size_px 0) in the primary's EPSG; in
//      frame mode, straight into the primary's frame at its cell size, so it
//      lands on the primary grid in one resampling. Limits, timeouts, link
//      diagnosis and the request delay come from primary_options; cache_dir
//      is not used for the secondary. The secondary may have no valid cells
//      (allow_no_valid_cells): nothing is filled from it then.
//   2. it is fetched to a /vsimem path removed on every exit path; a failed
//      or stale fetch returns ok false with secondary_fetch_failed, the
//      message naming the void-fill secondary (a stale link says so in its
//      "You were trying to download" line).
//   3. fill_dem_file_voids with the secondary's own provenance as its label
//      ("<source>, dataset <dataset>").
// secondary_api_key: resolved by the caller through lsdtt_secret for a keyed
// secondary (opentopography); never from a parameter.
// -----------------------------------------------------------------------------
struct lsdtt_fetched_void_fill_options
{
    lsdtt_dem_source secondary_source = lsdtt_dem_source::cop30_aws;
    std::string secondary_api_key;         // NOT a parameter: see lsdtt_raster_fetch.hpp
    lsdtt_void_fill_stage_options stage;
};

lsdtt_void_fill_stage_result fill_fetched_dem_voids(
    const std::string&                     dem_path,
    const lsdtt_fetch_options&             primary_options,
    const lsdtt_fetched_void_fill_options& options);

// The pad around the primary for the secondary request (metres): one
// secondary pixel plus the resampling kernel's width in secondary pixels
// (near 1, bilinear 2, cubic and cubicspline 4, lanczos 6, others 4).
double void_fill_secondary_pad_metres(double secondary_pixel_metres,
                                      const std::string& resampling);

// Test hook. Not thread-safe: set before filling, restore the previous value
// (the return value) afterwards. Every secondary fetch of
// fill_fetched_dem_voids goes through `fetcher` (empty: fetch_dem), so an
// offline test can serve a local raster and see the request.
namespace void_fill_detail {
using secondary_fetcher =
    std::function<lsdtt_fetch_result(const lsdtt_fetch_options&, const std::string&)>;
secondary_fetcher set_secondary_fetcher(secondary_fetcher fetcher);
} // namespace void_fill_detail

} // namespace lsdtt
