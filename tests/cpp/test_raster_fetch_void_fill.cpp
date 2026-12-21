// test_raster_fetch_void_fill.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// The void-fill stage (src/cpu/lsdtt_raster_fetch_void_fill_cpu) of
// lsdtt-fetch-raster and lsdtt-raster-preprocessing.
//
// --offline (default suite): on synthetic GeoTIFFs written to --output-dir. The
//   primary is a 10 m plane in EPSG:32632; the secondary the same plane + 7 m
//   on a 25 m grid with another origin, so every fill goes through the warp
//   onto the primary grid. Cubic reproduces a plane, so delta_surface must
//   give the plane back. Checks: the grid of the rewritten DEM, the codes and
//   counts, the provenance, the datum guard, an all-void primary, the option
//   refusals, the secondary fetch request (through the fetcher hook) and that
//   /vsimem holds no staging file after a success or a failure.
//
// --network (opt-in): one small GEM-15 DTM box over Lake Annecy, filled from
//   cop30_aws with delta_surface. Reports the void, filled, left and sea
//   percentages, the rim delta median and MAD, and the solver iterations; asserts
//   only that it ran, the grid is the primary's, and something was filled.
//   Exit 77 (skip) when the network is unavailable.
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "gdal.h"
#include "cpl_conv.h"
#include "cpl_string.h"
#include "cpl_vsi.h"
#include "ogr_srs_api.h"

#include "../../src/core/lsdtt_gdal_init.hpp"
#include "../../src/core/lsdtt_data_loader.hpp"
#include "../../src/core/lsdtt_raster_fetch.hpp"
#include "../../src/core/lsdtt_raster_fetch_detail.hpp"
#include "../../src/core/lsdtt_raster_warp.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_fetch_void_fill_cpu.hpp"

namespace {

int g_failures = 0;
int g_checks   = 0;

void check(const std::string& what, bool ok, const std::string& detail = "")
{
    ++g_checks;
    if (ok)
    {
        std::cout << "  PASS  " << what << "\n";
        return;
    }
    ++g_failures;
    std::cout << "  FAIL  " << what << (detail.empty() ? "" : "\n        " + detail) << "\n";
}

bool contains(const std::string& text, const std::string& part)
{
    return text.find(part) != std::string::npos;
}

std::string joined(const std::vector<std::string>& items)
{
    std::string out;
    for (const std::string& s : items) out += (out.empty() ? "" : " | ") + s;
    return out;
}

// ---- synthetic rasters -------------------------------------------------------

const int    k_epsg   = 32632;
const double k_x0     = 500000.0;
const double k_y0     = 5000000.0;

double plane(double x, double y)
{
    return 300.0 + 0.02 * (x - k_x0) + 0.01 * (y - k_y0);
}

struct grid_spec
{
    int    n_rows = 0, n_cols = 0;
    double x_min = 0.0, y_max = 0.0, cell = 0.0;
};

// A plane (+ offset) on `g`; cells where `is_void` is true are nodata
// (-9999). `datum` empty: no LSDTT_VERTICAL_DATUM tag.
template <class void_rule>
std::string write_raster(const std::string& path, const grid_spec& g, double offset,
                         const std::string& datum, void_rule is_void)
{
    GDALDriverH gtiff = GDALGetDriverByName("GTiff");
    GDALDatasetH ds = GDALCreate(gtiff, path.c_str(), g.n_cols, g.n_rows, 1, GDT_Float32, nullptr);
    const double gt[6] = {g.x_min, g.cell, 0.0, g.y_max, 0.0, -g.cell};
    GDALSetGeoTransform(ds, const_cast<double*>(gt));
    OGRSpatialReferenceH srs = OSRNewSpatialReference(nullptr);
    OSRImportFromEPSG(srs, k_epsg);
    char* wkt = nullptr;
    OSRExportToWkt(srs, &wkt);
    GDALSetProjection(ds, wkt);
    CPLFree(wkt);
    OSRDestroySpatialReference(srs);
    std::vector<float> z(static_cast<std::size_t>(g.n_rows) * g.n_cols);
    for (int r = 0; r < g.n_rows; ++r)
        for (int c = 0; c < g.n_cols; ++c)
        {
            const double x = g.x_min + (c + 0.5) * g.cell;
            const double y = g.y_max - (r + 0.5) * g.cell;
            z[static_cast<std::size_t>(r) * g.n_cols + c] =
                is_void(r, c) ? -9999.0f : static_cast<float>(plane(x, y) + offset);
        }
    GDALRasterBandH band = GDALGetRasterBand(ds, 1);
    if (GDALRasterIO(band, GF_Write, 0, 0, g.n_cols, g.n_rows, z.data(), g.n_cols, g.n_rows,
                     GDT_Float32, 0, 0) != CE_None)
        std::cout << "  (could not write " << path << ")\n";
    GDALSetRasterNoDataValue(band, -9999.0);
    if (!datum.empty()) GDALSetMetadataItem(ds, "LSDTT_VERTICAL_DATUM", datum.c_str(), nullptr);
    GDALSetMetadataItem(ds, "LSDTT_DEM_SOURCE", "synthetic", nullptr);
    GDALClose(ds);
    return path;
}

// The primary: 40 x 40 at 10 m, an interior void (rows/cols 15-19, 25 cells)
// and a void touching the south edge (rows 35-39, cols 30-33, 20 cells).
const grid_spec k_primary_grid{40, 40, k_x0, k_y0 + 400.0, 10.0};
bool primary_void(int r, int c)
{
    return (r >= 15 && r <= 19 && c >= 15 && c <= 19) ||
           (r >= 35 && r <= 39 && c >= 30 && c <= 33);
}
bool interior_void(int r, int c) { return r >= 15 && r <= 19 && c >= 15 && c <= 19; }

// The secondary: 25 m cells, origin 100 m outside the primary on every side.
const grid_spec k_secondary_grid{24, 24, k_x0 - 100.0, k_y0 + 500.0, 25.0};

std::string write_primary(const std::string& path, const std::string& datum = "EGM2008")
{
    return write_raster(path, k_primary_grid, 0.0, datum, primary_void);
}
std::string write_secondary(const std::string& path, const std::string& datum = "EGM2008")
{
    return write_raster(path, k_secondary_grid, 7.0, datum, [](int, int) { return false; });
}

std::string metadata_item(const std::string& path, const char* key)
{
    GDALDatasetH ds = GDALOpen(path.c_str(), GA_ReadOnly);
    if (!ds) return "";
    const char* v = GDALGetMetadataItem(ds, key, nullptr);
    const std::string out = v ? v : "";
    GDALClose(ds);
    return out;
}

lsdtt::lsdtt_raster_cpu read(const std::string& path)
{
    lsdtt::lsdtt_data_loader loader;
    loader.open_raster(path);
    return lsdtt::lsdtt_raster_cpu(loader);
}

// /vsimem entries whose names start with lsdtt_ (staging of the fetch, the
// fill and the warp).
std::vector<std::string> vsimem_lsdtt_entries()
{
    std::vector<std::string> out;
    char** list = VSIReadDir("/vsimem/");
    for (int i = 0; list != nullptr && list[i] != nullptr; ++i)
    {
        const std::string name = list[i];
        if (name.rfind("lsdtt_", 0) == 0) out.push_back(name);
    }
    CSLDestroy(list);
    return out;
}

// Max |value - plane| over the cells `select` picks (which must be valid), and
// whether they all were.
template <class pick>
double worst_against_plane(const lsdtt::lsdtt_raster_cpu& r, pick select, bool& all_valid)
{
    const lsdtt::lsdtt_raster_meta& m = r.get_meta();
    double worst = 0.0;
    all_valid = true;
    for (int row = 0; row < m.n_rows; ++row)
        for (int col = 0; col < m.n_cols; ++col)
        {
            if (!select(row, col)) continue;
            const std::size_t i = static_cast<std::size_t>(row) * m.n_cols + col;
            if (r.get_mask()[i] == 0u) { all_valid = false; continue; }
            const double x = m.x_min + (col + 0.5) * m.cell_size;
            const double y = m.y_max() - (row + 0.5) * m.cell_size;
            worst = std::max(worst, std::abs(r.get_data()[i] - plane(x, y)));
        }
    return worst;
}

// ---- offline ------------------------------------------------------------------

void test_file_fill(const std::string& dir)
{
    std::cout << "-- fill_dem_file_voids: a local secondary on another grid --\n";
    const std::vector<std::string> before = vsimem_lsdtt_entries();
    const std::string dem = write_primary(dir + "/vf_primary.tif");
    const std::string sec = write_secondary(dir + "/vf_secondary.tif");

    lsdtt::lsdtt_void_fill_stage_options o;
    o.fill.method = "delta_surface";
    o.code_raster_path = dir + "/vf_code.tif";
    const auto r = lsdtt::fill_dem_file_voids(dem, sec, "vf_secondary.tif", o);
    check("file fill: delta_surface ran", r.ok, r.message);
    check("file fill: matching datums (EGM2008 both) give no warning", r.warnings.empty(),
          joined(r.warnings));

    const lsdtt::lsdtt_raster_cpu out = read(dem);
    const lsdtt::lsdtt_raster_meta& m = out.get_meta();
    check("file fill: the rewritten DEM is on the primary grid",
          m.n_rows == 40 && m.n_cols == 40 && m.x_min == k_x0 && m.y_min == k_y0 &&
          m.cell_size == 10.0 && m.no_data_value == -9999.0 &&
          lsdtt::crs_equal_semantically(m.crs_wkt, read(sec).get_meta().crs_wkt));
    bool interior_valid = false;
    const double worst = worst_against_plane(out, interior_void, interior_valid);
    check("file fill: the interior void is the plane again (cubic keeps a plane, delta -7)",
          interior_valid && worst < 1e-3, "max |dz| = " + std::to_string(worst));
    bool untouched_valid = false;
    const double worst_valid = worst_against_plane(
        out, [](int r, int c) { return !primary_void(r, c); }, untouched_valid);
    check("file fill: valid cells unchanged", untouched_valid && worst_valid < 1e-4,
          std::to_string(worst_valid));
    std::size_t n_edge_left = 0;
    for (int row = 35; row <= 39; ++row)
        for (int col = 30; col <= 33; ++col)
            if (out.get_mask()[static_cast<std::size_t>(row) * 40 + col] == 0u) ++n_edge_left;
    check("file fill: scope interior leaves the edge void (20 cells)", n_edge_left == 20);

    const auto& f = r.fill;
    check("file fill: counts (25 secondary + delta, 20 left, no sea)",
          f.n_void == 45 && f.n_secondary_delta == 25 && f.n_left == 20 && f.n_sea == 0,
          f.summary);
    check("file fill: percentages of the voids (55.56 filled, 44.44 left)",
          std::abs(r.filled_percent - 2500.0 / 45.0) < 1e-9 &&
          std::abs(r.left_percent - 2000.0 / 45.0) < 1e-9 && r.sea_percent == 0.0 &&
          std::abs(r.void_percent - 45.0 / 16.0) < 1e-9);
    check("file fill: provenance stamped and the old items kept",
          contains(metadata_item(dem, "LSDTT_NODATA_FILL_METHOD"), "delta_surface") &&
          metadata_item(dem, "LSDTT_NODATA_FILL_SECONDARY") == "vf_secondary.tif" &&
          metadata_item(dem, "LSDTT_NODATA_FILLED_PERCENT") == "55.56" &&
          metadata_item(dem, "LSDTT_NODATA_LEFT_PERCENT") == "44.44" &&
          metadata_item(dem, "LSDTT_NODATA_SEA_PERCENT") == "0.00" &&
          metadata_item(dem, "LSDTT_VERTICAL_DATUM") == "EGM2008" &&
          metadata_item(dem, "LSDTT_DEM_SOURCE") == "synthetic");

    const lsdtt::lsdtt_raster_cpu code = read(o.code_raster_path);
    int n2 = 0, n4 = 0, n0 = 0, other = 0;
    for (float v : code.get_data())
    {
        if (v == 0.0f) ++n0;
        else if (v == 2.0f) ++n2;
        else if (v == 4.0f) ++n4;
        else ++other;
    }
    check("file fill: code raster on the grid, 1555 x 0, 25 x 2, 20 x 4",
          code.get_meta().n_rows == 40 && code.get_meta().n_cols == 40 &&
          n0 == 1555 && n2 == 25 && n4 == 20 && other == 0);

    // scope all: the edge void too.
    write_primary(dem);
    o.fill.scope = "all";
    o.code_raster_path.clear();
    const auto all = lsdtt::fill_dem_file_voids(dem, sec, "vf_secondary.tif", o);
    bool every_valid = false;
    const double worst_all =
        worst_against_plane(read(dem), [](int, int) { return true; }, every_valid);
    check("file fill: scope all fills the edge void too, still the plane",
          all.ok && every_valid && worst_all < 1e-3 && all.fill.n_left == 0 &&
          all.filled_percent == 100.0, all.message + " / " + std::to_string(worst_all));

    check("file fill: /vsimem holds no new lsdtt_ entry after success",
          vsimem_lsdtt_entries() == before, joined(vsimem_lsdtt_entries()));
}

// sea_mask_fname in the fetch stage (Simon, 2026-12-06): the vector decides
// the sea and every other void is land. The secondary is shifted so that the
// edge void reads about 0 m, which the about-0 m rule calls sea.
void test_sea_vector(const std::string& dir)
{
    std::cout << "-- fill_dem_file_voids: sea from a vector --\n";
    const std::string dem = dir + "/vf_sea_primary.tif";
    const std::string sec = write_raster(dir + "/vf_sea_secondary.tif", k_secondary_grid,
                                         -306.6, "EGM2008", [](int, int) { return false; });
    // Sea polygon over cols 30-31 of the edge void (x 300-320 m, y 0-50 m).
    const std::string vec = dir + "/vf_sea.geojson";
    {
        std::ofstream g(vec);
        g.precision(10);
        g << "{\"type\":\"FeatureCollection\",\"crs\":{\"type\":\"name\",\"properties\":"
             "{\"name\":\"urn:ogc:def:crs:EPSG::32632\"}},\"features\":[{\"type\":\"Feature\","
             "\"properties\":{},\"geometry\":{\"type\":\"Polygon\",\"coordinates\":[[["
          << k_x0 + 295 << "," << k_y0 - 10 << "],[" << k_x0 + 320 << "," << k_y0 - 10 << "],["
          << k_x0 + 320 << "," << k_y0 + 52 << "],[" << k_x0 + 295 << "," << k_y0 + 52 << "],["
          << k_x0 + 295 << "," << k_y0 - 10 << "]]]}}]}";
    }
    lsdtt::lsdtt_void_fill_stage_options o;
    o.fill.method = "delta_surface";
    o.fill.scope  = "all";
    o.fill.sea_tolerance_metres = 2.0;

    write_primary(dem);
    const auto band = lsdtt::fill_dem_file_voids(dem, sec, "s", o);
    check("sea vector: without it the about-0 m rule calls the edge void sea (20)",
          band.ok && band.fill.n_sea == 20 && band.fill.n_secondary_delta == 25, band.message);

    write_primary(dem);
    o.sea_vector_path = vec;
    o.sea_vector_options.side = lsdtt::sea_side_choice::sea_inside;
    const auto v = lsdtt::fill_dem_file_voids(dem, sec, "s", o);
    bool split_ok = true;
    for (int r = 35; r <= 39; ++r)
        for (int c = 30; c <= 33; ++c)
        {
            const bool valid = read(dem).get_mask()[static_cast<std::size_t>(r) * 40 + c] != 0u;
            if ((c <= 31) == valid) split_ok = false;
        }
    check("sea vector: cols 30-31 sea (10), cols 32-33 land and filled although about 0 m",
          v.ok && v.fill.n_sea == 10 && v.fill.n_secondary_delta == 35 && split_ok,
          v.message + " / " + joined(v.notes));
    check("sea vector: the log names the file and the side",
          contains(joined(v.notes), "1 polygon and 0 line feature(s)") &&
          contains(joined(v.notes), "sea_inside"), joined(v.notes));
    bool all_valid = false;
    const double worst = worst_against_plane(
        read(dem), [](int r, int c) { return !(r >= 35 && c >= 30 && c <= 31); }, all_valid);
    check("sea vector: the filled land is the plane again", all_valid && worst < 1e-3,
          std::to_string(worst));

    write_primary(dem);
    o.sea_vector_path = dir + "/vf_no_such.geojson";
    const auto missing = lsdtt::fill_dem_file_voids(dem, sec, "s", o);
    check("sea vector: an unreadable file fails the fill, naming sea_mask_fname",
          !missing.ok && contains(missing.message, "sea_mask_fname"), missing.message);
}

void test_datum_guard(const std::string& dir)
{
    std::cout << "-- the vertical-datum guard --\n";
    const std::vector<std::string> before = vsimem_lsdtt_entries();
    const std::string dem = dir + "/vf_datum.tif";
    lsdtt::lsdtt_void_fill_stage_options o;
    o.fill.method = "delta_surface";

    write_primary(dem, "EGM2008");
    const std::string egm96 = write_secondary(dir + "/vf_sec_egm96.tif", "EGM96");
    const auto refused = lsdtt::fill_dem_file_voids(dem, egm96, "egm96", o);
    check("datum: EGM2008 vs EGM96 refused, naming both and the override",
          !refused.ok && contains(refused.message, "EGM2008") && contains(refused.message, "EGM96") &&
          contains(refused.message, "nodata_fill_allow_datum_mismatch: true"), refused.message);
    check("datum: a refused fill leaves the DEM as it was (void still nodata)",
          read(dem).get_mask()[15 * 40 + 15] == 0u &&
          metadata_item(dem, "LSDTT_NODATA_FILL_METHOD").empty());

    o.allow_datum_mismatch = true;
    const auto allowed = lsdtt::fill_dem_file_voids(dem, egm96, "egm96", o);
    check("datum: the override fills, with a warning",
          allowed.ok && allowed.warnings.size() == 1 &&
          contains(allowed.warnings[0], "filling anyway"), joined(allowed.warnings));

    o.allow_datum_mismatch = false;
    write_primary(dem, "EGM2008");
    const std::string untagged = write_secondary(dir + "/vf_sec_untagged.tif", "");
    const auto missing = lsdtt::fill_dem_file_voids(dem, untagged, "untagged", o);
    check("datum: an untagged secondary fills, warning that the datum is assumed",
          missing.ok && missing.warnings.size() == 1 &&
          contains(missing.warnings[0], "is not recorded") &&
          contains(missing.warnings[0], "same vertical datum"), joined(missing.warnings));

    write_primary(dem, "not recorded (depends on the dataset)");
    const std::string tagged = write_secondary(dir + "/vf_sec_tagged.tif", "EGM2008");
    const auto legacy = lsdtt::fill_dem_file_voids(dem, tagged, "tagged", o);
    check("datum: a 'not recorded' primary counts as missing (warned, not refused)",
          legacy.ok && legacy.warnings.size() == 1 &&
          contains(legacy.warnings[0], "the DEM"), joined(legacy.warnings));

    check("datum: case-insensitive match is silent",
          lsdtt::check_void_fill_datums("egm2008", "EGM2008", "a", "b", false).warnings.empty() &&
          lsdtt::check_void_fill_datums("egm2008", "EGM2008", "a", "b", false).ok);
    check("datum: read_vertical_datum_tag of a missing file is empty",
          lsdtt::read_vertical_datum_tag(dir + "/no_such.tif").empty());

    check("datum: /vsimem holds no new lsdtt_ entry after a refusal",
          vsimem_lsdtt_entries() == before, joined(vsimem_lsdtt_entries()));
}

void test_all_void_and_refusals(const std::string& dir)
{
    std::cout << "-- all-void primary and refusals --\n";
    const std::vector<std::string> before = vsimem_lsdtt_entries();
    const std::string dem = dir + "/vf_all_void.tif";
    const std::string sec = write_secondary(dir + "/vf_secondary_b.tif");
    const grid_spec g{20, 20, k_x0, k_y0 + 200.0, 10.0};

    lsdtt::lsdtt_void_fill_stage_options o;
    o.fill.method = "delta_surface";
    o.fill.scope = "interior";
    write_raster(dem, g, 0.0, "EGM2008", [](int, int) { return true; });
    const auto interior = lsdtt::fill_dem_file_voids(dem, sec, "s", o);
    bool hint = false;
    for (const std::string& w : interior.warnings)
        if (contains(w, "no valid cells") && contains(w, "nodata_fill_scope_choice: all")) hint = true;
    check("all void: scope interior fills nothing (400 left, code 4) and says to use all",
          interior.ok && interior.fill.n_left == 400 && hint, joined(interior.warnings));

    o.fill.scope = "all";
    write_raster(dem, g, 0.0, "EGM2008", [](int, int) { return true; });
    const auto all = lsdtt::fill_dem_file_voids(dem, sec, "s", o);
    bool every = false;
    const lsdtt::lsdtt_raster_cpu out = read(dem);
    double worst = 0.0;
    every = true;
    for (int r = 0; r < 20; ++r)
        for (int c = 0; c < 20; ++c)
        {
            const std::size_t i = static_cast<std::size_t>(r) * 20 + c;
            if (out.get_mask()[i] == 0u) { every = false; continue; }
            const double x = k_x0 + (c + 0.5) * 10.0, y = k_y0 + 200.0 - (r + 0.5) * 10.0;
            worst = std::max(worst, std::abs(out.get_data()[i] - (plane(x, y) + 7.0)));
        }
    check("all void: scope all pastes the secondary in (no rim to anchor delta: code 3)",
          all.ok && every && worst < 1e-3 && all.fill.n_secondary_direct == 400 &&
          all.fill.n_secondary_no_anchor == 400, all.message);

    lsdtt::lsdtt_raster_cpu primary = read(write_primary(dir + "/vf_refuse.tif"));
    lsdtt::lsdtt_void_fill_stage_options r;
    r.fill.method = "delta_surface";
    const auto no_secondary =
        lsdtt::fill_raster_voids(primary, "", "", "", nullptr, nullptr, r);
    check("refusal: delta_surface without a secondary",
          !no_secondary.ok && contains(no_secondary.message, "none is given"),
          no_secondary.message);
    check("refusal: the CLI check names the CLI's secondary parameter",
          contains(lsdtt::check_void_fill_options(r.fill, false, "nodata_fill_secondary_raster_fname"),
                   "set nodata_fill_secondary_raster_fname"));
    r.fill.method = "laplacian";
    r.fill.scope = "all";
    check("refusal: scope all with an algorithmic method",
          contains(lsdtt::check_void_fill_options(r.fill, true, "x"), "delta_surface or secondary_direct"));
    r.fill.method = "kriging";
    r.fill.scope = "interior";
    check("refusal: an unknown method names the parameter",
          contains(lsdtt::check_void_fill_options(r.fill, true, "x"), "nodata_fill_method_choice"));
    r.fill.method = "laplacian";
    check("options: laplacian with no secondary is fine",
          lsdtt::check_void_fill_options(r.fill, false, "x").empty());
    r.fill.method = "delta_surface";
    const auto no_file =
        lsdtt::fill_raster_voids(primary, "", dir + "/no_such_secondary.tif", "gone", nullptr,
                                 nullptr, r);
    check("refusal: a secondary that cannot be opened fails, naming it",
          !no_file.ok && contains(no_file.message, "gone"), no_file.message);

    check("refusals: /vsimem holds no new lsdtt_ entry", vsimem_lsdtt_entries() == before,
          joined(vsimem_lsdtt_entries()));
}

// The secondary fetch of fill_fetched_dem_voids, through the fetcher hook: the
// request, the staging and the failure paths.
void test_fetched_fill(const std::string& dir)
{
    std::cout << "-- fill_fetched_dem_voids through the fetcher hook --\n";
    const std::vector<std::string> before = vsimem_lsdtt_entries();
    const std::string dem = write_primary(dir + "/vf_fetched.tif");
    const std::string sec = write_secondary(dir + "/vf_fetched_secondary.tif");

    lsdtt::lsdtt_fetch_options asked;
    std::string staged_at;
    std::string mode = "ok";
    const auto previous = lsdtt::void_fill_detail::set_secondary_fetcher(
        [&](const lsdtt::lsdtt_fetch_options& so, const std::string& path) {
            asked = so;
            staged_at = path;
            lsdtt::lsdtt_fetch_result fr;
            // Stage the local secondary where the fetch would have written.
            GDALDatasetH src = GDALOpen(sec.c_str(), GA_ReadOnly);
            GDALDatasetH copy = GDALCreateCopy(GDALGetDriverByName("GTiff"), path.c_str(), src,
                                               FALSE, nullptr, nullptr, nullptr);
            GDALSetMetadataItem(copy, "LSDTT_DEM_SOURCE", "cop30_aws", nullptr);
            GDALSetMetadataItem(copy, "LSDTT_VERTICAL_DATUM", "EGM2008", nullptr);
            GDALClose(copy);
            GDALClose(src);
            if (mode == "ok")
            {
                fr.ok = true;
                fr.path = path;
                fr.tiles = {"Copernicus_DSM_COG_10_N45_00_E006_00_DEM"};
                fr.provenance = {{"LSDTT_DEM_SOURCE", "cop30_aws"},
                                 {"LSDTT_VERTICAL_DATUM", "EGM2008"}};
                fr.warnings = {"a fetch warning"};
            }
            else if (mode == "stale")
            {
                fr.ok = false;
                fr.link_stale = true;
                fr.message = "the download link for this data product does not appear to be "
                             "working, please check with the provider.\n  You were trying to "
                             "download (as the void-fill secondary): x (cop30_aws)";
            }
            else
            {
                fr.ok = false;
                fr.skipped = true;
                fr.message = "lsdtt::fetch_dem: could not open source tile(s)";
            }
            return fr;
        });

    lsdtt::lsdtt_fetch_options primary_options;
    primary_options.source = lsdtt::lsdtt_dem_source::gem15;
    primary_options.resampling = "cubic";
    primary_options.http_max_retry = 1;
    primary_options.max_download_megabytes = 77.0;
    primary_options.diagnose_link_failures = true;
    primary_options.cache_dir = dir + "/cache_never_used";
    lsdtt::lsdtt_fetched_void_fill_options o;
    o.stage.fill.method = "delta_surface";

    const auto r = lsdtt::fill_fetched_dem_voids(dem, primary_options, o);
    check("fetched fill: ran and filled the interior void", r.ok && r.fill.n_secondary_delta == 25,
          r.message);

    // The primary's WGS84 footprint, for the request check.
    const lsdtt::lsdtt_bounds_from_vector_result fp = lsdtt::bounds_from_vector_file(dem);
    const double pad = lsdtt::void_fill_secondary_pad_metres(30.0, "cubic");
    const double dlat = asked.north - fp.north;
    check("fetched fill: the request covers the footprint, padded by (1 + 4) x 30 m",
          fp.ok && pad == 150.0 && asked.west < fp.west && asked.south < fp.south &&
          asked.east > fp.east && asked.north > fp.north &&
          std::abs(dlat * 111320.0 - 150.0) < 1e-6,
          "north pad " + std::to_string(dlat * 111320.0) + " m");
    check("fetched fill: native resolution, primary EPSG, no crop, no cache, its own role",
          asked.source == lsdtt::lsdtt_dem_source::cop30_aws && asked.grid_spacing == 30.0 &&
          asked.target_epsg == k_epsg && asked.size_px == 0 && asked.cache_dir.empty() &&
          asked.void_fill_secondary && asked.allow_no_valid_cells && !asked.use_frame);
    check("fetched fill: limits, retries and link diagnosis from the primary",
          asked.max_download_megabytes == 77.0 && asked.http_max_retry == 1 &&
          asked.diagnose_link_failures && asked.resampling == "cubic");
    check("fetched fill: staged in /vsimem", staged_at.rfind("/vsimem/lsdtt_void_fill_", 0) == 0,
          staged_at);
    VSIStatBufL st;
    check("fetched fill: the staging file is gone after success",
          VSIStatL(staged_at.c_str(), &st) != 0 && vsimem_lsdtt_entries() == before,
          joined(vsimem_lsdtt_entries()));
    check("fetched fill: label, tiles, licence and the secondary's warnings",
          metadata_item(dem, "LSDTT_NODATA_FILL_SECONDARY") == "cop30_aws" &&
          r.secondary_tiles.size() == 1 && !r.secondary_licence.empty() &&
          r.warnings.size() == 1 && r.warnings[0] == "void-fill secondary: a fetch warning",
          joined(r.warnings));
    check("fetched fill: nothing but the DEM and the inputs in the directory",
          !std::filesystem::exists(dir + "/cache_never_used"));

    // Failures: the DEM is left alone, the staging file removed.
    write_primary(dem);
    mode = "skip";
    const auto skipped = lsdtt::fill_fetched_dem_voids(dem, primary_options, o);
    check("fetched fill: a failed secondary fetch is a failure naming the void-fill secondary",
          !skipped.ok && skipped.secondary_fetch_failed && !skipped.secondary_link_stale &&
          contains(skipped.message, "could not fetch the void-fill secondary, " +
                                        lsdtt::dem_source_info(lsdtt::lsdtt_dem_source::cop30_aws).title +
                                        " (cop30_aws)"),
          skipped.message);
    check("fetched fill: ... the DEM untouched and the staging gone",
          read(dem).get_mask()[15 * 40 + 15] == 0u && VSIStatL(staged_at.c_str(), &st) != 0 &&
          vsimem_lsdtt_entries() == before, joined(vsimem_lsdtt_entries()));
    mode = "stale";
    const auto stale = lsdtt::fill_fetched_dem_voids(dem, primary_options, o);
    check("fetched fill: a stale secondary keeps the stale-link text",
          !stale.ok && stale.secondary_link_stale &&
          contains(stale.message, "(as the void-fill secondary)"), stale.message);

    // A bad option is refused before any request.
    asked = lsdtt::lsdtt_fetch_options();
    staged_at.clear();
    lsdtt::lsdtt_fetched_void_fill_options bad = o;
    bad.stage.fill.scope = "all";
    bad.stage.fill.method = "laplacian";
    const auto refused = lsdtt::fill_fetched_dem_voids(dem, primary_options, bad);
    check("fetched fill: scope all + laplacian refused before any request",
          !refused.ok && staged_at.empty(), refused.message);

    lsdtt::void_fill_detail::set_secondary_fetcher(previous);

    // Without the hook and without HTTP: the real fetch path, failing early.
    const bool was = lsdtt::fetch_detail::set_simulate_no_http(true);
    const auto offline = lsdtt::fill_fetched_dem_voids(dem, primary_options, o);
    lsdtt::fetch_detail::set_simulate_no_http(was);
    check("fetched fill: no HTTP -> the void-fill secondary could not be fetched (skipped)",
          !offline.ok && offline.secondary_fetch_failed &&
          contains(offline.message, "could not fetch the void-fill secondary") &&
          contains(offline.message, "(skipped)"), offline.message);
    check("fetched fill: /vsimem holds no new lsdtt_ entry after the failures",
          vsimem_lsdtt_entries() == before, joined(vsimem_lsdtt_entries()));
}

// ---- network -------------------------------------------------------------------

int run_network(const std::string& dir)
{
    std::cout << "-- network: GEM-15 DTM over Lake Annecy, delta_surface from cop30_aws --\n";
    lsdtt::lsdtt_fetch_options o;
    o.source = lsdtt::lsdtt_dem_source::gem15;
    o.west = 6.17; o.south = 45.82; o.east = 6.21; o.north = 45.85;   // ~3 x 3.3 km
    o.grid_spacing = 15.0;
    o.allow_no_valid_cells = true;
    o.diagnose_link_failures = true;
    const std::string dem = dir + "/vf_network_gem15.tif";
    const lsdtt::lsdtt_fetch_result fetched = lsdtt::fetch_dem(o, dem);
    if (fetched.skipped)
    {
        std::cout << "SKIP: " << fetched.message << "\n";
        return 77;
    }
    check("network: gem15 fetched", fetched.ok, fetched.message);
    if (!fetched.ok) return 1;
    const lsdtt::lsdtt_raster_meta before_meta = read(dem).get_meta();

    const std::vector<std::string> vsimem_before = vsimem_lsdtt_entries();
    lsdtt::lsdtt_fetched_void_fill_options f;
    f.stage.fill.method = "delta_surface";
    f.stage.fill.scope = "interior";
    for (const char* scope : {"interior", "all"})
    {
        if (std::string(scope) == "all")
        {
            const lsdtt::lsdtt_fetch_result again = lsdtt::fetch_dem(o, dem);
            if (!again.ok) { check("network: re-fetch for scope all", false, again.message); return 1; }
        }
        f.stage.fill.scope = scope;
        const auto r = lsdtt::fill_fetched_dem_voids(dem, o, f);
        if (r.secondary_fetch_failed && !r.secondary_link_stale && contains(r.message, "(skipped)"))
        {
            std::cout << "SKIP: " << r.message << "\n";
            return 77;
        }
        check(std::string("network: scope ") + scope + ": filled", r.ok, r.message);
        if (!r.ok) continue;
        const lsdtt::lsdtt_raster_meta m = read(dem).get_meta();
        check(std::string("network: scope ") + scope + ": grid equals the primary's",
              m.n_rows == before_meta.n_rows && m.n_cols == before_meta.n_cols &&
              m.x_min == before_meta.x_min && m.y_min == before_meta.y_min &&
              m.cell_size == before_meta.cell_size &&
              lsdtt::crs_equal_semantically(m.crs_wkt, before_meta.crs_wkt));
        for (const std::string& w : r.warnings) std::cout << "  warning: " << w << "\n";
        std::cout << "  MEASURED scope " << scope << ": " << m.n_cols << " x " << m.n_rows
                  << " cells; voids " << r.void_percent << " % of the cells (" << r.fill.n_void
                  << "); filled " << r.filled_percent << " %, left " << r.left_percent
                  << " %, sea " << r.sea_percent << " % of the voids\n"
                  << "  MEASURED scope " << scope << ": rim cells " << r.fill.n_rim
                  << " (no delta " << r.fill.n_rim_no_delta << ", rejected "
                  << r.fill.n_rim_rejected << "); rim delta (GEM-15 DTM - GLO-30) median "
                  << r.fill.rim_delta_median << " m, MAD " << r.fill.rim_delta_mad
                  << " m; delta solve " << r.fill.solver_iterations << " iterations, residual "
                  << r.fill.solver_residual << "; elevation post-fill "
                  << r.fill.elevation_solver_iterations << " iterations\n"
                  << "  secondary tiles: " << joined(r.secondary_tiles) << "\n"
                  << "  summary: " << r.message << "\n";
        if (std::string(scope) == "all")
            check("network: scope all filled more than nothing", r.filled_percent > 0.0);
    }
    check("network: /vsimem holds no new lsdtt_ entry after the fills",
          vsimem_lsdtt_entries() == vsimem_before, joined(vsimem_lsdtt_entries()));
    return 0;
}

} // namespace

int main(int argc, char** argv)
{
    bool network = false;
    std::string dir = std::filesystem::temp_directory_path().string() + "/lsdtt_void_fill_test";
    for (int i = 1; i < argc; ++i)
    {
        const std::string a = argv[i];
        if (a == "--network") network = true;
        else if (a == "--offline") network = false;
        else if (a.rfind("--output-dir=", 0) == 0) dir = a.substr(13);
    }
    std::filesystem::create_directories(dir);
    lsdtt::gdal_init();

    int rc = 0;
    if (network)
    {
        rc = run_network(dir);
        if (rc == 77) return 77;
    }
    else
    {
        test_file_fill(dir);
        test_sea_vector(dir);
        test_datum_guard(dir);
        test_all_void_and_refusals(dir);
        test_fetched_fill(dir);
    }

    std::cout << "\n" << (g_checks - g_failures) << "/" << g_checks << " checks passed\n";
    if (g_failures > 0 || rc != 0)
    {
        std::cout << "RESULT: FAIL\n";
        return 1;
    }
    std::cout << "RESULT: PASS\n";
    return 0;
}
