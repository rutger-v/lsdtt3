// lsdtt-fetch-raster.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// lsdtt-fetch-raster
//
// Fetch a raster (currently a DEM) for a bounding box and write it as an
// analysis-ready projected GeoTIFF. No Python environment required.
//
// Testing and benchmarking notes: docs/developer_notes/testing_and_benchmarking.md
//
// Workflow:
//   1. Parse parameters and cross-parameter checks
//   2. Resolve the source tiles covering the bounding box
//   3. Windowed read over HTTP range requests
//   4. Reproject to a metric CRS at a fixed grid spacing
//   5. Optional exact centre crop
//
// Source (this release): Copernicus GLO-30 on the AWS Open Data registry.
// Public and keyless -- no account, no API key, nothing to configure.
//
// *** CREDENTIALS ***
// This CLI accepts NO credential parameters, and must never gain one. lsdtt3
// parameter files are routinely committed alongside analyses, and
// print_parameters() echoes every parameter at the end of a successful run, so
// a key held as a parameter would be written to logs and into users'
// repositories. When keyed sources are added, the key must arrive by
// environment variable, a key file named on the command line, or a TTY prompt
// -- never as a parameter and never as a plain argv value.
//
// Usage:
//   lsdtt-fetch-raster <path> <parameter_file>
//   lsdtt-fetch-raster <parameter_file>   (path assumed to be ./)
//   lsdtt-fetch-raster -h                 (print help and exit)
//   lsdtt-fetch-raster -v                 (print version and exit)
//   lsdtt-fetch-raster -c                 (print citation and exit)
// -----------------------------------------------------------------------------

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <limits>


#include "../src/core/lsdtt_gdal_init.hpp"
#include "../src/core/lsdtt_param_parser.hpp"
#include "../src/core/lsdtt_run_record.hpp"
#include "../src/core/lsdtt_common_parameters.hpp"
#include "../src/core/lsdtt_dem_grouping.hpp"
#include "../src/core/lsdtt_outlet_bounds_discovery.hpp"
#include "../src/core/lsdtt_coastal_mask.hpp"
#include "../src/core/lsdtt_oblique_frame.hpp"
#include "../src/core/lsdtt_raster_fetch.hpp"
#include "../src/core/lsdtt_secret.hpp"
#include "../src/core/lsdtt_data_loader.hpp"
#include "../src/cpu/lsdtt_raster_cpu.hpp"
#include "../src/cpu/lsdtt_raster_fetch_void_fill_cpu.hpp"
#include "../src/cpu/lsdtt_flowinfo_cpu.hpp"
#include "../src/cpu/lsdtt_flow_snapping_cpu.hpp"
#include "../src/cpu/lsdtt_basin_cpu.hpp"
#include "../src/cpu/lsdtt_outlet_dem_sizing_cpu.hpp"
#include "../src/utils/lsdtt_raster_geometry.hpp"
#include "../src/utils/lsdtt_string_utils.hpp"

static const std::string k_status    = "stable";
static const std::string k_citation  = lsdtt::lsdtt3_citation_url();
static const std::string k_tool_name = "lsdtt-fetch-raster";

// -----------------------------------------------------------------------------
// print_banner
// -----------------------------------------------------------------------------
static void print_banner()
{
    std::cout
        << "=========================================================\n"
        << "|| Welcome to lsdtt-fetch-raster                        ||\n"
        << "|| Download a DEM for a bounding box, ready to analyse  ||\n"
        << "|| Part of lsdtt3 by Simon M. Mudd                      ||\n"
        << "=========================================================\n"
        << "|| lsdtt3 version : " << lsdtt::lsdtt3_package_version() << "\n"
        << "|| Status         : " << k_status
        << (k_status == "stable" ? "" : " -- not yet fully tested") << "\n"
        << "=========================================================\n"
        << "|| Citation : " << k_citation << "\n"
        << "|| Docs     : " << lsdtt::lsdtt3_cli_documentation_url(k_tool_name) << "\n"
        << "|| -h       : help explaining the parameters\n"
        << "=========================================================\n\n";
}

// -----------------------------------------------------------------------------
// print_ot_catalogue
//
// The OpenTopography global datasets, one block each. Shown by
// `-h ot_dem_type`, where a user is choosing between them and needs the
// resolution and coverage side by side rather than a bare list of identifiers.
// -----------------------------------------------------------------------------
static void print_ot_catalogue()
{
    std::cout << "\nOpenTopography global datasets (ot_dem_type)\n"
              << "--------------------------------------------\n"
              << "Used only when dem_source: opentopography. All of them need "
                 "a free API key.\n\n";

    for (const lsdtt::lsdtt_ot_dataset& d : lsdtt::ot_dataset_catalogue())
    {
        std::cout << "  " << d.demtype << "\n"
                  << "      " << d.name << " -- " << d.resolution
                  << ", " << d.coverage << "\n"
                  << "      Band type: " << d.gdal_type << "\n"
                  << "      " << d.description << "\n"
                  << "      Cite: " << d.citation << "\n\n";
    }

    std::cout << "Reference: "
                 "https://portal.opentopography.org/apidocs/#/Public/getGlobalDem\n"
              << "The citation for whichever dataset you fetch is printed at "
                 "the end of a successful run.\n\n";
}

// -----------------------------------------------------------------------------
// print_dem_source_catalogue
//
// Every dem_source, one block each: what it is (surface or terrain model, in
// words), its grid, datum and coverage. Shown by `-h dem_source`.
// -----------------------------------------------------------------------------
static void print_dem_source_catalogue()
{
    std::cout << "\nDEM sources (dem_source)\n"
              << "------------------------\n";
    for (const lsdtt::lsdtt_dem_source_info& d : lsdtt::dem_source_catalogue())
    {
        std::cout << "  " << d.name << "\n"
                  << "      " << d.title << "\n"
                  << "      " << d.description << "\n"
                  << "      Coverage: " << d.coverage_text << "\n";
        if (!d.native_resolutions_metres.empty())
        {
            std::cout << "      Resolutions (nominal, m):";
            for (double r : d.native_resolutions_metres) std::cout << " " << r;
            std::cout << "  (default " << d.default_resolution_metres << ")\n";
        }
        if (!d.vertical_datum.empty())
            std::cout << "      Vertical datum: " << d.vertical_datum << ", metres\n";
        std::cout << "      Access checked: " << d.accessed << "\n\n";
    }
}

// =============================================================================
// main
// =============================================================================
int main(int argc, char* argv[])
{
    // -------------------------------------------------------------------------
    // Startup and parameter-file loading
    // -------------------------------------------------------------------------
    if (!lsdtt::lsdtt_param_parser::help_json_requested(argc, argv))
        print_banner();

    // Register drivers up front, not just before the fetch: reading bounds from
    // a vector file needs the OGR drivers, and that happens during parameter
    // resolution.
    lsdtt::gdal_init();

    lsdtt::lsdtt_cli_args cli_args = lsdtt::lsdtt_param_parser::parse_args_deferred(
        argc, argv, k_tool_name, k_status, k_citation);

    std::map<std::string, bool>        bool_default_map;
    std::map<std::string, float>       float_default_map;
    std::map<std::string, int>         int_default_map;
    std::map<std::string, std::string> string_default_map;
    lsdtt::lsdtt_help_registry         help_map;

    // -------------------------------------------------------------------------
    // Parameter declarations
    // -------------------------------------------------------------------------

    // --- Bounding box ---
    // Doubles are needed for degrees at 30 m resolution, and the parameter
    // parser carries floats, so the bounds are declared as strings and parsed
    // here. A float would quantise ~1e-7 degrees, which is metres on the
    // ground and enough to shift the fetched window.
    lsdtt::declare_fetch_bbox_parameters(string_default_map, help_map);

    // --- Bounds mode and vector bounds ---
    string_default_map["bounds_mode"] = "manual";
    help_map["bounds_mode"] = {"string","manual",
        "How the fetch area is specified.",
        "manual: existing behavior (west/south/east/north or bounds_fname). "
        "vector: require bounds_fname and forbid explicit edges. "
        "outlets: E1 first-guess outlet mode using radius-based bounds from "
        "outlet points, with status CSV output.",
        "Bounding box", "param", ""};

    lsdtt::declare_fetch_bounds_file_parameters(string_default_map, help_map);

    // --- Linear feature frame ---
    lsdtt::declare_linear_feature_fetch_parameters(
        bool_default_map, float_default_map, string_default_map, help_map);

    string_default_map["outlet_points_fname"] = "";
    help_map["outlet_points_fname"] = {"string","",
        "Outlet point file used when bounds_mode is outlets.",
        "CSV/FGB/GPKG. Required for bounds_mode: outlets.",
        "Bounding box", "param", ""};

    string_default_map["outlet_points_path"] = "";
    help_map["outlet_points_path"] = {"string","",
        "Optional directory for outlet_points_fname.",
        "If empty, read_path is used. Ignored when outlet_points_fname is an "
        "absolute path.",
        "Bounding box", "param", ""};

    // --- Source ---
    string_default_map["dem_source"] = "cop30_aws";
    help_map["dem_source"] = {"string","cop30_aws",
        "Which provider to fetch from.",
        "cop30_aws: Copernicus GLO-30 on AWS Open Data. Public and keyless, "
        "global 30 m coverage -- start here. "
        "cop90_aws: Copernicus GLO-90, the 90 m version, for large areas. "
        "opentopography: the OpenTopography REST API, which offers other "
        "datasets but needs a free API key (see ot_dem_type). "
        "planetary_computer: Microsoft Planetary Computer. Also keyless -- its "
        "asset URLs are signed automatically for you -- and gives access to "
        "many other STAC collections (see pc_collection). "
        "us_3dep: USGS 3DEP seamless, a bare-earth terrain model at nominal "
        "10 m (default) or 30 m, keyless, US coverage only. "
        "arctic_arcticdem / antarctic_rema: the Polar Geospatial Center "
        "ArcticDEM and REMA mosaics, SURFACE models at nominal 10 m (default), "
        "2 m or 32 m, keyless, heights above the WGS84 ellipsoid. "
        "no_dtm (Norway, 1 m), nl_ahn (Netherlands, 0.5 m, dtm or dsm), es_mdt "
        "(Spain, 5 m), pl_nmt (Poland, 1 m): national lidar terrain models from "
        "the mapping agencies' WCS services, keyless, fetched on their native grid. "
        "ca_hrdem (Canada, 1 or 2 m, dtm or dsm, patchy) and ch_swissalti3d "
        "(Switzerland, 2 or 0.5 m): national lidar models from STAC catalogues, keyless. "
        "nz_lidar (New Zealand, 1 m, dtm or dsm; needs a GDAL with LERC, otherwise "
        "OpenTopography has the LINZ lidar with an API key) and "
        "gb_sct_lidar (Scotland, 0.5 or 1 m by survey phase, dtm or dsm, patchy; see "
        "source_collection_choice): lidar tiles "
        "read straight from public buckets, keyless. "
        "jp_gsi (Japan, 10 m national; 5 m and 1 m where lidar exists): GSI "
        "elevation tiles, keyless. "
        "gem15 (near-global 60 S to 84 N except Russia, China, Mongolia, Greenland and "
        "Antarctica; 15 m; dtm, the default, or dsm; EGM2008): Google GEM-15 v1.1, "
        "experimental, keyless; water, salt pans, snow/ice and some dense forest are NoData. "
        "Run -h dem_source for every source with its surface or terrain model, "
        "datum, resolutions and coverage. "
        "Any other value is an error rather than a silent substitution.",
        "Source", "param", ""};

    string_default_map["pc_collection"] = "cop-dem-glo-30";
    help_map["pc_collection"] = {"string","cop-dem-glo-30",
        "Planetary Computer STAC collection (only used when dem_source is planetary_computer).",
        "Examples: cop-dem-glo-30, cop-dem-glo-90, nasadem, alos-dem, "
        "3dep-seamless. Browse the full catalogue at "
        "https://planetarycomputer.microsoft.com/catalog. No account or key is "
        "needed: asset URLs are signed automatically.",
        "Source", "param", ""};

    float_default_map["source_resolution_metres"] = 0.0f;
    help_map["source_resolution_metres"] = {"float","0",
        "Native resolution of the product to fetch (nominal metres).",
        "0 takes the source's default product (us_3dep, arctic_arcticdem, "
        "antarctic_rema, jp_gsi: 10 m; ca_hrdem: 1 m; ch_swissalti3d: 2 m; the WCS sources, "
        "nz_lidar, gb_sct_lidar and gem15 (15 m) offer one resolution each). For "
        "planetary_computer, 0 uses every item the search returns and a value "
        "keeps only items whose STAC gsd equals it (e.g. 10 for 3dep-seamless). "
        "A value the source does not offer is an error listing what it offers. "
        "Not used by cop30_aws, cop90_aws or opentopography.",
        "Source", "param", ""};

    string_default_map["surface_model_choice"] = "source_default";
    help_map["surface_model_choice"] = {"string","source_default",
        "Surface model (dsm: canopy and buildings) or terrain model (dtm: bare earth).",
        "source_default, dtm or dsm. source_default takes the terrain model where "
        "the source has one. Asking for a product the source lacks is an error; "
        "cop30_aws and cop90_aws are surface models only.",
        "Source", "param", ""};

    string_default_map["source_collection_choice"] = "latest";
    help_map["source_collection_choice"] = {"string","latest",
        "Which survey collection to use, for sources published as several (gb_sct_lidar).",
        "latest takes the newest collection with tiles in the area and warns if "
        "older ones also cover it. A collection name uses that one only: for "
        "gb_sct_lidar phase-1, phase-2 (1 m), phase-3, phase-4, phase-5, phase-6 "
        "or national-lidar-programme (0.5 m). Collections are never mixed in one "
        "DEM. Any other value, or a value other than latest for another source, "
        "is an error.",
        "Source", "param", ""};

    string_default_map["pc_asset"] = "data";
    help_map["pc_asset"] = {"string","data",
        "Asset key within each Planetary Computer STAC item.",
        "Most elevation collections expose the raster as 'data'. Change this "
        "only if the collection you are using names it differently.",
        "Source", "param", ""};

    string_default_map["ot_dem_type"] = "COP30";
    help_map["ot_dem_type"] = {"string","COP30",
        "OpenTopography dataset identifier (only used when dem_source is opentopography).",
        "One of: " + lsdtt::ot_dataset_demtype_list() + ". "
        "Run -h ot_dem_type for a table giving data type, grid spacing, "
        "coverage and purpose, or see "
        "https://portal.opentopography.org/apidocs/#/Public/getGlobalDem. "
        "Anything else is rejected before the request is sent. "
        "Every one of these datasets carries a citation requirement; the "
        "citation for the dataset you used is printed at the end of a "
        "successful run. "
        "THE API KEY IS NOT A PARAMETER: set the OT_API_KEY environment "
        "variable, or set OT_API_KEY_FILE to a file containing it. Parameter "
        "files are routinely committed and every parameter is echoed at the "
        "end of a run, so a key must never be written here.",
        "Source", "param", ""};

    // --- Outlet-mode prefetch and fallback policy (E0 validation-only) ---
    string_default_map["prefetch_source"] = "cop30_aws";
    help_map["prefetch_source"] = {"string","cop30_aws",
        "Source for coarse prefetch in bounds_mode: outlets.",
        "Defaults to keyless cop30_aws. Can be cop30_aws, cop90_aws, planetary_computer, "
        "or opentopography. With outlet_box_choice: reported_area the default is cop90_aws.",
        "Source", "param", ""};

    float_default_map["prefetch_grid_spacing"] = 90.0f;
    help_map["prefetch_grid_spacing"] = {"float","90.0",
        "Grid spacing (m) for coarse prefetch in bounds_mode: outlets.",
        "Used for the low-resolution basin-discovery stage.",
        "Output grid", "param", ""};

    float_default_map["prefetch_initial_radius_km"] = 100.0f;
    help_map["prefetch_initial_radius_km"] = {"float","100.0",
        "Initial prefetch radius around each outlet (km).",
        "Expanded iteratively when discovered basins touch edges.",
        "Bounding box", "param", ""};

    bool_default_map["basin_nested_enable"] = true;
    help_map["basin_nested_enable"] = {"bool","true",
        "Enable staged outlet-mode nested fetching.",
        "When true, outlet mode follows the staged coarse->90 m->30 m "
        "workflow (subject to basin_nested_stop_level).",
        "Bounding box", "param", ""};

    string_default_map["basin_nested_stop_level"] = "30m";
    help_map["basin_nested_stop_level"] = {"string","30m",
        "Where outlet-mode nested fetching stops.",
        "One of: coarse, 90m, 30m.",
        "Bounding box", "param", ""};

    string_default_map["coarse_prefetch_demtype"] = "GEBCOIceTopo";
    help_map["coarse_prefetch_demtype"] = {"string","GEBCOIceTopo",
        "OpenTopography demtype used for coarse nested prefetch.",
        "Used in outlet mode when prefetch_source is opentopography and "
        "credentials are available.",
        "Source", "param", ""};

    string_default_map["coastal_mask_mode"] = "clip_bbox_edges";
    help_map["coastal_mask_mode"] = {"string","clip_bbox_edges",
        "How outlet mode applies land/coast masking before fetch.",
        "One of: off, clip_bbox_edges.",
        "Bounding box", "param", ""};

    string_default_map["coastal_mask_dataset"] = "natural_earth_110m_land";
    help_map["coastal_mask_dataset"] = {"string","natural_earth_110m_land",
        "Default built-in/managed land-mask dataset identifier.",
        "Used when coastal_mask_fname is empty.",
        "Bounding box", "param", ""};

    bool_default_map["coastal_mask_auto_download"] = false;
    help_map["coastal_mask_auto_download"] = {"bool","false",
        "Auto-download default Natural Earth land mask when missing.",
        "Only applies to coastal_mask_dataset=natural_earth_110m_land; writes to read_path/coastal_masks/.",
        "Bounding box", "param", ""};

    string_default_map["coastal_mask_fname"] = "";
    help_map["coastal_mask_fname"] = {"string","",
        "Optional land-mask vector file overriding coastal_mask_dataset.",
        "Expected polygonal land areas in WGS84-compatible coordinates.",
        "Bounding box", "param", ""};

    string_default_map["coastal_mask_path"] = "";
    help_map["coastal_mask_path"] = {"string","",
        "Optional directory for coastal_mask_fname.",
        "If empty, read_path is used. Ignored for absolute paths.",
        "Bounding box", "param", ""};

    string_default_map["coastal_mask_layer"] = "";
    help_map["coastal_mask_layer"] = {"string","",
        "Layer name inside coastal_mask_fname.",
        "If empty, the first layer is used.",
        "Bounding box", "param", ""};

    float_default_map["coastal_mask_edge_buffer_km"] = 2.0f;
    help_map["coastal_mask_edge_buffer_km"] = {"float","2.0",
        "Safety margin added after coastal bbox edge contraction (km).",
        "Must be >= 0.",
        "Bounding box", "param", ""};

    bool_default_map["discard_intermediate_rasters"] = true;
    help_map["discard_intermediate_rasters"] = {"bool","true",
        "Delete temporary intermediate rasters from nested outlet stages.",
        "Final outputs and manifests are retained.",
        "Output grid", "param", ""};

    bool_default_map["write_basin_outlines_fgb"] = true;
    help_map["write_basin_outlines_fgb"] = {"bool","true",
        "Write basin outlines as FlatGeobuf outputs in outlet mode.",
        "Applies to retained stages/final outputs.",
        "Output grid", "param", ""};

    bool_default_map["write_fetch_extents_manifest"] = true;
    help_map["write_fetch_extents_manifest"] = {"bool","true",
        "Write manifest of exact fetch extents used in outlet mode.",
        "Includes stage/source/spacing and any bbox contractions.",
        "Output grid", "param", ""};

    float_default_map["prefetch_expand_factor"] = 1.8f;
    help_map["prefetch_expand_factor"] = {"float","1.8",
        "Expansion multiplier for iterative coarse prefetch.",
        "Must be > 1.0.",
        "Bounding box", "param", ""};

    int_default_map["prefetch_max_iters"] = 6;
    help_map["prefetch_max_iters"] = {"int","6",
        "Maximum prefetch expansion iterations per outlet/group.",
        "Must be >= 1.",
        "Bounding box", "param", ""};

    int_default_map["prefetch_edge_buffer_pixels"] = 3;
    help_map["prefetch_edge_buffer_pixels"] = {"int","3",
        "Minimum coarse-stage basin margin from raster edge (pixels).",
        "Must be >= 0.",
        "Bounding box", "param", ""};

    string_default_map["basin_outlet_snapping_method"] = "downstream";
    help_map["basin_outlet_snapping_method"] = {"string","downstream",
        "Snapping method for outlet-mode basin delineation.",
        "One of: none, expanding_square, downstream, largest_area. "
        "largest_area takes the pixel with the most contributing pixels within "
        "basin_outlet_snap_max_search_radius_pixels.",
        "Bounding box", "param", ""};

    int_default_map["basin_outlet_contributing_pixels_threshold"] =
        lsdtt::default_basin_outlet_contributing_pixels_threshold;
    help_map["basin_outlet_contributing_pixels_threshold"] = {"int",
        std::to_string(lsdtt::default_basin_outlet_contributing_pixels_threshold),
        "Contributing-pixel threshold used for outlet snapping.",
        "Higher values snap outlets onto better-defined channels.",
        "Bounding box", "param", ""};

    int_default_map["basin_outlet_snap_min_search_radius_pixels"] = 0;
    help_map["basin_outlet_snap_min_search_radius_pixels"] = {"int","0",
        "Minimum expanding-square snapping radius in pixels.",
        "Used when basin_outlet_snapping_method=expanding_square.",
        "Bounding box", "param", ""};

    int_default_map["basin_outlet_snap_max_search_radius_pixels"] = 25;
    help_map["basin_outlet_snap_max_search_radius_pixels"] = {"int","25",
        "Maximum expanding-square snapping radius in pixels.",
        "Used when basin_outlet_snapping_method=expanding_square or largest_area "
        "(the half-width of the square searched).",
        "Bounding box", "param", ""};

    int_default_map["tight_basin_bbox_buffer_pixels"] = 3;
    help_map["tight_basin_bbox_buffer_pixels"] = {"int","3",
        "Pixel buffer around delineated basin for tight refetch bounds.",
        "A value of 3 gives a 7x7 fetch for a 1-pixel basin.",
        "Bounding box", "param", ""};

    bool_default_map["tight_basin_bbox_refetch"] = true;
    help_map["tight_basin_bbox_refetch"] = {"bool","true",
        "Refetch group DEMs using tight basin bounds after delineation.",
        "Applied in bounds_mode=outlets.",
        "Bounding box", "param", ""};

    bool_default_map["allow_auth_fallback_to_keyless"] = true;
    help_map["allow_auth_fallback_to_keyless"] = {"bool","true",
        "Allow fallback to a keyless source on OpenTopography auth failure.",
        "When true, auth failures in opentopography can fall back to "
        "auth_fallback_source.",
        "Source", "param", ""};

    string_default_map["auth_fallback_source"] = "cop30_aws";
    help_map["auth_fallback_source"] = {"string","cop30_aws",
        "Fallback source used after OpenTopography auth failure.",
        "Must be keyless: cop30_aws or planetary_computer.",
        "Source", "param", ""};

    bool_default_map["write_discovered_bounds"] = false;
    help_map["write_discovered_bounds"] = {"bool","false",
        "Write discovered outlet-mode bounds for QC.",
        "Used in bounds_mode: outlets.",
        "Output grid", "param", ""};

    bool_default_map["write_discovered_basin_polygons"] = false;
    help_map["write_discovered_basin_polygons"] = {"bool","false",
        "Write discovered basin polygons for QC.",
        "Used in bounds_mode: outlets.",
        "Output grid", "param", ""};

    string_default_map["discovered_bounds_fname"] = "";
    help_map["discovered_bounds_fname"] = {"string","",
        "Optional filename override for discovered-bounds output.",
        "Used only when write_discovered_bounds is true.",
        "Output grid", "param", ""};

    // --- Outlet-mode group splitting (E0 validation-only) ---
    bool_default_map["auto_split_disconnected_basins"] = true;
    help_map["auto_split_disconnected_basins"] = {"bool","true",
        "Auto-split distant/disconnected basins into multiple final DEMs.",
        "Used in bounds_mode: outlets.",
        "Bounding box", "param", ""};

    float_default_map["split_cluster_gap_km"] = 25.0f;
    help_map["split_cluster_gap_km"] = {"float","25.0",
        "Distance threshold for basin grouping (km).",
        "Must be > 0 when auto_split_disconnected_basins is true.",
        "Bounding box", "param", ""};

    float_default_map["max_final_dem_area_km2"] = 2500.0f;
    help_map["max_final_dem_area_km2"] = {"float","2500.0",
        "Maximum target area per final DEM group (km^2).",
        "Must be > 0.",
        "Bounding box", "param", ""};

    float_default_map["split_overlap_km"] = 2.0f;
    help_map["split_overlap_km"] = {"float","2.0",
        "Overlap margin between adjacent split groups (km).",
        "Must be >= 0.",
        "Bounding box", "param", ""};

    int_default_map["max_basins_per_dem"] = 0;
    help_map["max_basins_per_dem"] = {"int","0",
        "Operational cap on number of basins per final DEM group.",
        "0 means unlimited. Must be >= 0.",
        "Bounding box", "param", ""};

    // --- Final-resolution safety checks (E0 validation-only) ---
    int_default_map["final_basin_edge_buffer_pixels"] = 3;
    help_map["final_basin_edge_buffer_pixels"] = {"int","3",
        "Required basin margin from raster edges in final DEMs (pixels).",
        "Must be >= 0.",
        "Output grid", "param", ""};

    int_default_map["final_basin_nodata_buffer_pixels"] = 1;
    help_map["final_basin_nodata_buffer_pixels"] = {"int","1",
        "Required basin margin from nodata in final DEMs (pixels).",
        "Must be >= 0.",
        "Output grid", "param", ""};

    bool_default_map["verify_final_resolution_basins"] = true;
    help_map["verify_final_resolution_basins"] = {"bool","true",
        "Recheck basin extraction on final-resolution DEM.",
        "Guards against coarse-routing mismatch from prefetch.",
        "Output grid", "param", ""};

    float_default_map["final_verify_expand_factor"] = 1.25f;
    help_map["final_verify_expand_factor"] = {"float","1.25",
        "Expansion factor for final-stage refetch after failed verification.",
        "Must be > 1.0.",
        "Output grid", "param", ""};

    int_default_map["final_verify_max_iters"] = 3;
    help_map["final_verify_max_iters"] = {"int","3",
        "Maximum final-stage refetch retries after failed verification.",
        "Must be >= 1 when verify_final_resolution_basins is true.",
        "Output grid", "param", ""};

    // --- Outlet-mode DEM size ---
    string_default_map["outlet_box_choice"] = "radius";
    help_map["outlet_box_choice"] = {"string","radius",
        "How bounds_mode: outlets sizes the DEM around each outlet: radius or reported_area.",
        "radius: a square of prefetch_initial_radius_km around every outlet. "
        "reported_area: fit the box to the basin. The outlet's reported drainage area "
        "(sample_points_reported_area_column, km^2) sets a first box; the basin is then "
        "delineated on it, the sides it reaches are moved outwards (prefetch_expand_factor, "
        "prefetch_max_iters) and the box is cropped to the basin. Basins share a DEM when that "
        "costs no extra area (max_final_dem_area_km2), and each is checked again on its final "
        "DEM. A final DEM whose only nodata is in its outermost ring of pixels has that ring "
        "trimmed off. The columns and snapping are the sample_points_* and sample_basin_* parameters of "
        "lsdtt-chi-analysis. Writes <write_fname>_outlet_dem_sizes.csv. The basin_nested_*, "
        "coastal_mask_*, basin_outlet_*, split_* and tight_* parameters are not used.",
        "Bounding box", "param", ""};

    float_default_map["outlet_box_area_factor"] = 1.5f;
    help_map["outlet_box_area_factor"] = {"float","1.5",
        "First box half-width as a multiple of the square root of the reported area.",
        "The snap radius is added. Larger values need fewer widening passes but fetch more. "
        "Must be > 0.",
        "Bounding box", "param", ""};

    float_default_map["outlet_box_min_half_width_km"] = 10.0f;
    help_map["outlet_box_min_half_width_km"] = {"float","10.0",
        "Smallest half-width of the first box (km).",
        "Used with outlet_box_choice: reported_area. Must be > 0.",
        "Bounding box", "param", ""};

    float_default_map["outlet_coarse_locate_min_area_km2"] = 200.0f;
    help_map["outlet_coarse_locate_min_area_km2"] = {"float","200.0",
        "Basins with a larger reported area are first located on a coarse grid (km^2).",
        "0 never uses the coarse grid. Where the coarse grid does not find a basin of the "
        "reported area, the search is repeated on the finer one.",
        "Bounding box", "param", ""};

    float_default_map["outlet_coarse_locate_grid_spacing"] = 450.0f;
    help_map["outlet_coarse_locate_grid_spacing"] = {"float","450.0",
        "Grid spacing (m) of the coarse grid that locates large basins.",
        "Smaller basins are located at grid_spacing, or at 90 m if that is coarser.",
        "Bounding box", "param", ""};

    // The outlet columns and the snapping are the sample basins' parameters,
    // declared once (lsdtt_common_parameters); those this CLI uses are copied.
    {
        std::map<std::string, bool> all_bools;
        std::map<std::string, int> all_ints;
        std::map<std::string, float> all_floats;
        std::map<std::string, std::string> all_strings;
        lsdtt::lsdtt_help_registry all_help;
        lsdtt::declare_sample_points_input_parameters(all_bools, all_strings, all_help);
        lsdtt::declare_sample_basin_parameters(all_ints, all_floats, all_strings, all_help);
        for (const char* key : {"sample_points_layer_name", "sample_points_id_columns",
                                "sample_points_latitude_column", "sample_points_longitude_column",
                                "sample_points_reported_area_column", "sample_basin_snapping_method",
                                "sample_basin_snap_max_search_radius_metres",
                                "sample_basin_area_mismatch_tolerance",
                                "sample_basin_coarse_coordinate_decimals",
                                "sample_basin_coarse_coordinate_snap_max_search_radius_metres"})
        {
            if (all_ints.count(key)) int_default_map[key] = all_ints[key];
            if (all_floats.count(key)) float_default_map[key] = all_floats[key];
            if (all_strings.count(key)) string_default_map[key] = all_strings[key];
            help_map[key] = all_help[key];
            help_map[key].back() = "outlet_points_fname";
        }
    }

    // --- Output grid ---
    int_default_map["target_epsg"] = 0;
    help_map["target_epsg"] = {"int","0",
        "EPSG code of the output projection.",
        "0 derives the UTM zone from the bounding box centre, which is "
        "normally what you want. Set explicitly to pin a projection, for "
        "example when fetching several adjacent areas that must share a grid. "
        "UTM is not defined beyond 84 N and 80 S: there use 3413 (Arctic) or "
        "3031 (Antarctic) polar stereographic.",
        "Output grid", "param", ""};

    float_default_map["grid_spacing"] = 30.0f;
    help_map["grid_spacing"] = {"float","30.0",
        "Output grid spacing in projection units (metres for UTM).",
        "Cells are always square. Copernicus and the other 30 m sources are "
        "nominally 30 m. For cop90_aws and the catalogue sources (e.g. us_3dep) the default, "
        "when grid_spacing is not given, is the source's native resolution. "
        "Coarser values resample down; finer values interpolate and add no "
        "real detail.",
        "Output grid", "param", ""};

    string_default_map["resampling_method"] = "cubic";
    help_map["resampling_method"] = {"string","cubic",
        "GDAL resampling method used when reprojecting.",
        "Cubic is the default because fetched DEM elevations are continuous; it "
        "is not a categorical-raster default. Allowed values follow GDAL warp "
        "methods: near, bilinear, cubic, "
        "cubicspline, lanczos, average, mode, max, min, med, q1, q3.",
        "Output grid", "param", ""};

    int_default_map["size_pixels"] = 0;
    help_map["size_pixels"] = {"int","0",
        "Crop an exact square of this many pixels from the centre.",
        "0 keeps the full reprojected extent. Use a positive value when the "
        "output dimensions must be deterministic, for example for test "
        "fixtures. The bounding box must be large enough to contain the crop.",
        "Output grid", "param", ""};

    float_default_map["no_data_value"] = -9999.0f;
    help_map["no_data_value"] = {"float","-9999.0",
        "NoData value written into the output raster.",
        "Matches the lsdtt3 default. Cells outside the source footprint are "
        "set to this rather than zero, which would otherwise read as sea level "
        "and behave as a large spurious depression in flow routing.",
        "Output grid", "param", ""};

    // --- Size limits ---
    int_default_map["max_output_pixels"] = 250000000;
    help_map["max_output_pixels"] = {"int","250000000",
        "Refuse a fetch whose output grid has more pixels than this.",
        "Checked before anything is downloaded. 250 million Float32 cells is "
        "about 1 GB, a 15.8 km square at 1 m. For the WCS sources (no_dtm, "
        "nl_ahn, es_mdt, pl_nmt) the native cells downloaded are checked too, "
        "since a coarse output still downloads the native grid. 0 disables the check.",
        "Size limits", "param", ""};

    lsdtt::declare_max_download_megabytes_parameter(float_default_map, help_map,
        "Estimated before any request from the area and the source resolution "
        "(Float32 cells, compression ignored, so the estimate errs high). Where "
        "lsdtt3 does the HTTP itself (opentopography) the transfer is also "
        "counted and stopped when it passes the limit; reads of cloud-optimised "
        "GeoTIFFs (cop30_aws, planetary_computer and the catalogue sources) rely "
        "on the estimate.",
        "Size limits");

    lsdtt::declare_fetch_request_limit_parameters(int_default_map, help_map,
                                                  "the DEM source", "Size limits");

    // --- Network ---
    lsdtt::declare_http_request_parameters(int_default_map, help_map);

    string_default_map["cache_dir"] = "";
    help_map["cache_dir"] = {"string","",
        "Optional directory for caching fetched rasters.",
        "Empty (the default) means no caching: the fetch always runs. When "
        "set, a previously fetched raster covering the same request is reused "
        "instead of downloading again.",
        "Network", "param", ""};

    lsdtt::declare_source_link_check_parameter(bool_default_map, help_map,
        "Checks every DEM source, or only dem_source when dem_source is set in the "
        "parameter file.");

    // --- Void filling (run_fetched_nodata_fill) ---
    // delta_surface is the default here: the recommended method once filling
    // is switched on (the switch itself is off by default).
    lsdtt::declare_void_fill_parameters(bool_default_map, int_default_map, float_default_map,
                                        string_default_map, help_map,
                                        lsdtt::void_fill_parameter_context::fetch_raster,
                                        "delta_surface");
    lsdtt::declare_sea_mask_parameters(bool_default_map, float_default_map, string_default_map,
                                       help_map, lsdtt::void_fill_parameter_context::fetch_raster);

    // -------------------------------------------------------------------------
    // Help
    // -------------------------------------------------------------------------
    if (cli_args.help_requested)
    {
        lsdtt::lsdtt_param_parser::print_terminal_help(
            k_tool_name, k_status, k_citation, help_map, cli_args);

        // The help printer word-wraps, so a table cannot live in help_map.
        // Print it here instead: the dataset list is the thing a user actually
        // needs when choosing an OpenTopography product.
        if (cli_args.help_topic == "dem_source")
        {
            print_dem_source_catalogue();
        }
        if (cli_args.help_topic == "ot_dem_type" ||
            cli_args.help_topic == "dem_source")
        {
            print_ot_catalogue();
        }
        return 0;
    }

    // Records the run: closing message, run summary file, failure box.
    lsdtt::lsdtt_run_record run_record(k_tool_name, argc, argv);

    // -------------------------------------------------------------------------
    // Load parameter file
    // -------------------------------------------------------------------------
    lsdtt::lsdtt_param_parser pp;
    try
    {
        pp = lsdtt::lsdtt_param_parser(cli_args.path, cli_args.fname);
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error loading parameter file: " << e.what() << "\n";
        return 1;
    }

    pp.set_deprecated_aliases({
        {"basin_outlet_min_search_radius_pixels",
         "basin_outlet_snap_min_search_radius_pixels"},
        {"basin_outlet_max_search_radius_pixels",
         "basin_outlet_snap_max_search_radius_pixels"} });
    pp.parse_all_parameters(
        float_default_map,
        int_default_map,
        bool_default_map,
        string_default_map
    );

    // -------------------------------------------------------------------------
    // Read parsed parameters and cross-parameter checks
    // -------------------------------------------------------------------------
    std::map<std::string, bool>        bf  = pp.get_bool_parameters();
    std::map<std::string, float>       ff  = pp.get_float_parameters();
    std::map<std::string, int>         ifs = pp.get_int_parameters();
    std::map<std::string, std::string> sf  = pp.get_string_parameters();

    // -------------------------------------------------------------------------
    // run_source_link_check: probe each source's download link and stop. Runs
    // before any bounding-box check: it needs no area and downloads no DEM.
    // -------------------------------------------------------------------------
    if (bf["run_source_link_check"])
    {
        std::vector<lsdtt::lsdtt_dem_source_info> checked;
        if (pp.parameter_supplied("dem_source"))
        {
            lsdtt::lsdtt_dem_source chosen;
            if (!lsdtt::parse_dem_source(sf["dem_source"], chosen))
            {
                std::cerr << "FATAL: unknown dem_source '" << sf["dem_source"]
                          << "'. Supported: " << lsdtt::dem_source_name_list() << ".\n";
                return 1;
            }
            checked.push_back(lsdtt::dem_source_info(chosen));
        }
        else
        {
            checked = lsdtt::dem_source_catalogue();
        }

        std::vector<lsdtt::lsdtt_link_check_entry> entries;
        for (const lsdtt::lsdtt_dem_source_info& info : checked)
            entries.push_back({info.name, lsdtt::dem_source_link_probe(info)});
        const int n_not_fine = lsdtt::print_link_check(entries, std::cout);
        if (n_not_fine > 0) return 1;
        return run_record.succeed();
    }

    lsdtt::lsdtt_fetch_options options;

    auto to_lower_copy = [](std::string s) -> std::string
    {
        s = lsdtt::to_lower_ascii(s);
        return s;
    };

    const std::pair<const char*, double*> bounds[] = {
        {"west",  &options.west},
        {"south", &options.south},
        {"east",  &options.east},
        {"north", &options.north},
    };

    const bool any_edge_given =
        !sf["west"].empty()  || !sf["south"].empty() ||
        !sf["east"].empty()  || !sf["north"].empty();
    const bool bounds_file_given = !sf["bounds_fname"].empty();
    const bool outlet_file_given = !sf["outlet_points_fname"].empty();
    {
        const std::string choice = to_lower_copy(sf["outlet_box_choice"]);
        if (choice != "radius" && choice != "reported_area")
        {
            std::cerr << "FATAL: outlet_box_choice must be radius or reported_area (got '"
                      << sf["outlet_box_choice"] << "').\n";
            return 1;
        }
    }

    const std::string bounds_mode = to_lower_copy(sf["bounds_mode"]);
    if (bounds_mode != "manual" && bounds_mode != "vector" &&
        bounds_mode != "outlets")
    {
        std::cerr << "FATAL: bounds_mode must be one of: manual, vector, outlets.\n";
        return 1;
    }

    if (bounds_mode == "vector")
    {
        if (!bounds_file_given)
        {
            std::cerr << "FATAL: bounds_mode=vector requires bounds_fname.\n";
            return 1;
        }
        if (any_edge_given)
        {
            std::cerr << "FATAL: bounds_mode=vector forbids west/south/east/north.\n";
            return 1;
        }
    }

    if (bounds_mode == "outlets")
    {
        if (!outlet_file_given)
        {
            std::cerr << "FATAL: bounds_mode=outlets requires outlet_points_fname.\n";
            return 1;
        }
        if (any_edge_given || bounds_file_given)
        {
            std::cerr << "FATAL: bounds_mode=outlets forbids west/south/east/north and bounds_fname.\n";
            return 1;
        }
    }
    else if (outlet_file_given)
    {
        std::cerr << "FATAL: outlet_points_fname is only valid when bounds_mode=outlets.\n";
        return 1;
    }

    const auto require_positive = [&](const char* key, float value) -> bool
    {
        if (value <= 0.0f)
        {
            std::cerr << "FATAL: " << key << " must be > 0.\n";
            return false;
        }
        return true;
    };
    const auto require_nonnegative = [&](const char* key, float value) -> bool
    {
        if (value < 0.0f)
        {
            std::cerr << "FATAL: " << key << " must be >= 0.\n";
            return false;
        }
        return true;
    };

    if (!require_positive("prefetch_grid_spacing", ff["prefetch_grid_spacing"])) return 1;
    if (!require_positive("prefetch_initial_radius_km", ff["prefetch_initial_radius_km"])) return 1;
    if (!require_nonnegative("coastal_mask_edge_buffer_km", ff["coastal_mask_edge_buffer_km"])) return 1;

    {
        const std::string stop_level = to_lower_copy(sf["basin_nested_stop_level"]);
        if (stop_level != "coarse" && stop_level != "90m" && stop_level != "30m")
        {
            std::cerr << "FATAL: basin_nested_stop_level must be one of: coarse, 90m, 30m.\n";
            return 1;
        }
    }

    {
        const std::string mask_mode = to_lower_copy(sf["coastal_mask_mode"]);
        if (mask_mode != "off" && mask_mode != "clip_bbox_edges")
        {
            std::cerr << "FATAL: coastal_mask_mode must be one of: off, clip_bbox_edges.\n";
            return 1;
        }
    }

    {
        const std::string snap_method = to_lower_copy(sf["basin_outlet_snapping_method"]);
        if (snap_method != "none" &&
            snap_method != "expanding_square" &&
            snap_method != "downstream" &&
            snap_method != "largest_area")
        {
            std::cerr << "FATAL: basin_outlet_snapping_method must be one of: "
                      << "none, expanding_square, downstream, largest_area.\n";
            return 1;
        }
    }

    if (ifs["basin_outlet_contributing_pixels_threshold"] <= 0)
    {
        std::cerr << "FATAL: basin_outlet_contributing_pixels_threshold must be > 0.\n";
        return 1;
    }
    if (ifs["basin_outlet_snap_min_search_radius_pixels"] < 0)
    {
        std::cerr << "FATAL: basin_outlet_snap_min_search_radius_pixels must be >= 0.\n";
        return 1;
    }
    if (ifs["basin_outlet_snap_max_search_radius_pixels"] <
        ifs["basin_outlet_snap_min_search_radius_pixels"])
    {
        std::cerr << "FATAL: basin_outlet_snap_max_search_radius_pixels must be >= "
                  << "basin_outlet_snap_min_search_radius_pixels.\n";
        return 1;
    }
    if (ifs["tight_basin_bbox_buffer_pixels"] < 0)
    {
        std::cerr << "FATAL: tight_basin_bbox_buffer_pixels must be >= 0.\n";
        return 1;
    }

    if (ff["prefetch_expand_factor"] <= 1.0f)
    {
        std::cerr << "FATAL: prefetch_expand_factor must be > 1.0.\n";
        return 1;
    }
    if (ifs["prefetch_max_iters"] < 1)
    {
        std::cerr << "FATAL: prefetch_max_iters must be >= 1.\n";
        return 1;
    }
    if (ifs["prefetch_edge_buffer_pixels"] < 0)
    {
        std::cerr << "FATAL: prefetch_edge_buffer_pixels must be >= 0.\n";
        return 1;
    }
    if (!require_positive("split_cluster_gap_km", ff["split_cluster_gap_km"])) return 1;
    if (!require_positive("max_final_dem_area_km2", ff["max_final_dem_area_km2"])) return 1;
    if (!require_nonnegative("split_overlap_km", ff["split_overlap_km"])) return 1;
    if (ifs["max_basins_per_dem"] < 0)
    {
        std::cerr << "FATAL: max_basins_per_dem must be >= 0.\n";
        return 1;
    }
    if (ifs["final_basin_edge_buffer_pixels"] < 0)
    {
        std::cerr << "FATAL: final_basin_edge_buffer_pixels must be >= 0.\n";
        return 1;
    }
    if (ifs["final_basin_nodata_buffer_pixels"] < 0)
    {
        std::cerr << "FATAL: final_basin_nodata_buffer_pixels must be >= 0.\n";
        return 1;
    }
    if (ff["final_verify_expand_factor"] <= 1.0f)
    {
        std::cerr << "FATAL: final_verify_expand_factor must be > 1.0.\n";
        return 1;
    }
    if (bf["verify_final_resolution_basins"] && ifs["final_verify_max_iters"] < 1)
    {
        std::cerr << "FATAL: final_verify_max_iters must be >= 1 when verify_final_resolution_basins is true.\n";
        return 1;
    }

    auto parse_source_or_fail = [&](const std::string& value,
                                    const char* key,
                                    lsdtt::lsdtt_dem_source& out) -> bool
    {
        if (!lsdtt::parse_dem_source(value, out))
        {
            std::cerr << "FATAL: unknown " << key << " '" << value
                      << "'. Supported: " << lsdtt::dem_source_name_list() << ".\n";
            return false;
        }
        return true;
    };

    lsdtt::lsdtt_dem_source parsed_source;
    lsdtt::lsdtt_dem_source parsed_prefetch_source;
    lsdtt::lsdtt_dem_source parsed_fallback_source;
    if (!parse_source_or_fail(sf["dem_source"], "dem_source", parsed_source)) return 1;
    if (!parse_source_or_fail(sf["prefetch_source"], "prefetch_source", parsed_prefetch_source)) return 1;
    if (!parse_source_or_fail(sf["auth_fallback_source"], "auth_fallback_source", parsed_fallback_source)) return 1;

    // Catalogue sources (fine national grids) are not used for outlet-mode
    // discovery in this version: basin verification would route the fine
    // grid at its full resolution. Fetch the groups with cop30_aws first.
    auto is_catalogue = [](lsdtt::lsdtt_dem_source s) {
        return !lsdtt::dem_source_info(s).legacy_path;
    };
    if (bounds_mode == "outlets" && is_catalogue(parsed_prefetch_source))
    {
        std::cerr << "FATAL: prefetch_source must be cop30_aws, cop90_aws, planetary_computer or "
                     "opentopography; " << sf["prefetch_source"] << " is not used for "
                     "outlet-mode discovery.\n";
        return 1;
    }
    if (is_catalogue(parsed_fallback_source))
    {
        std::cerr << "FATAL: auth_fallback_source must be cop30_aws or "
                     "planetary_computer, not " << sf["auth_fallback_source"] << ".\n";
        return 1;
    }
    if (bounds_mode == "outlets" && is_catalogue(parsed_source))
    {
        std::cerr << "FATAL: dem_source " << sf["dem_source"] << " cannot be used with "
                     "bounds_mode: outlets in this version. Run outlets mode with "
                     "cop30_aws, then fetch each group with bounds_fname: "
                     "<group>_DEM.tif and dem_source: " << sf["dem_source"] << ".\n";
        return 1;
    }

    // A catalogue source's native resolution is the natural grid: use it when
    // grid_spacing was not given, and record it so the ingested parameters
    // reproduce the run.
    if ((is_catalogue(parsed_source) || parsed_source == lsdtt::lsdtt_dem_source::cop90_aws) &&
        !pp.parameter_supplied("grid_spacing"))
    {
        const lsdtt::lsdtt_dem_source_info& info = lsdtt::dem_source_info(parsed_source);
        const double native = ff["source_resolution_metres"] > 0.0f
                            ? static_cast<double>(ff["source_resolution_metres"])
                            : info.default_resolution_metres;
        ff["grid_spacing"] = static_cast<float>(native);
        std::ostringstream text;
        text << native;
        pp.record_resolved_parameter("grid_spacing", text.str());
        std::cout << "grid_spacing not given: using " << info.name << "'s native "
                  << native << " m.\n";
    }

    if (parsed_fallback_source == lsdtt::lsdtt_dem_source::opentopography)
    {
        std::cerr << "FATAL: auth_fallback_source must be keyless (cop30_aws or planetary_computer), not opentopography.\n";
        return 1;
    }

    if (!bf["allow_auth_fallback_to_keyless"] &&
        (sf["auth_fallback_source"] != "cop30_aws"))
    {
        std::cerr << "WARNING: allow_auth_fallback_to_keyless=false, so auth_fallback_source is ignored.\n";
    }

    const bool allow_auth_fallback_to_keyless =
        bf["allow_auth_fallback_to_keyless"];
    const lsdtt::lsdtt_dem_source auth_fallback_source = parsed_fallback_source;

    // -------------------------------------------------------------------------
    // Linear feature frame: the area comes from the feature, so every other
    // way of giving an area is refused rather than silently ignored.
    // -------------------------------------------------------------------------
    const bool from_feature = bf["fetch_from_linear_feature"];
    const bool rotate_after_fetch = from_feature && bf["rotate_after_fetch"];
    lsdtt::lsdtt_oblique_frame feature_frame;
    std::string feature_file;
    std::string feature_layer;
    if (!from_feature && !sf["fetch_feature_fname"].empty())
    {
        std::cerr << "WARNING: fetch_feature_fname is set but fetch_from_linear_feature "
                     "is false, so it is ignored.\n";
    }
    if (from_feature)
    {
        const char* conflict = nullptr;
        if (any_edge_given) conflict = "west/south/east/north";
        else if (bounds_file_given) conflict = "bounds_fname";
        else if (bounds_mode != "manual") conflict = "bounds_mode vector or outlets";
        else if (ifs["size_pixels"] != 0) conflict = "size_pixels";
        if (conflict)
        {
            std::cerr << "FATAL: fetch_from_linear_feature defines the area itself, so it "
                         "cannot be combined with " << conflict << ".\n";
            return 1;
        }
        if (sf["fetch_feature_fname"].empty())
        {
            std::cerr << "FATAL: fetch_from_linear_feature needs fetch_feature_fname (a "
                         "line, two points or polygon file).\n";
            return 1;
        }
        feature_file = sf["fetch_feature_fname"];
        if (!std::filesystem::path(feature_file).is_absolute())
        {
            const std::string dir = sf["fetch_feature_path"].empty() ? pp.get_read_path()
                                                                     : sf["fetch_feature_path"];
            if (!dir.empty())
                feature_file = (std::filesystem::path(dir) / feature_file).string();
        }

        const lsdtt::lsdtt_frame_from_feature_result fr = lsdtt::frame_from_feature_file(
            feature_file, sf["fetch_feature_layer"],
            static_cast<double>(ff["linear_feature_fetch_width"]),
            static_cast<double>(ff["linear_feature_fetch_end_buffer"]),
            static_cast<double>(ff["grid_spacing"]));
        for (const auto& w : fr.warnings) std::cerr << "WARNING: " << w << "\n";
        if (!fr.ok)
        {
            std::cerr << "FATAL: " << fr.message << "\n";
            return 1;
        }
        feature_frame = fr.frame;
        feature_layer = fr.layer_name;
        std::cout << "--- Frame from linear feature ---\n"
                  << "File    : " << feature_file << "  (layer " << feature_layer << ")\n"
                  << std::setprecision(10)
                  << "Centre  : " << feature_frame.centre.longitude << ", "
                  << feature_frame.centre.latitude << "\n"
                  << "Azimuth : " << feature_frame.azimuth_degrees << " deg\n"
                  << "Size    : " << feature_frame.x_max - feature_frame.x_min << " m x "
                  << feature_frame.y_max - feature_frame.y_min << " m ("
                  << feature_frame.n_cols() << " x " << feature_frame.n_rows() << " cells)\n"
                  << "Rotate  : " << (rotate_after_fetch ? "yes (oblique frame)" : "no")
                  << "\n\n" << std::setprecision(6);

        // The tile request: the frame's WGS84 envelope (fetch_dem pads it by
        // five cells itself in frame mode; it is set here too so it is shown).
        {
            const double pad = rotate_after_fetch ? 5.0 * ff["grid_spacing"] : 0.0;
            try
            {
                lsdtt::fetch_bbox_for_frame(feature_frame, pad, options.west, options.south,
                                            options.east, options.north);
            }
            catch (const std::exception& e)
            {
                std::cerr << "FATAL: " << e.what() << "\n";
                return 1;
            }
        }
    }

    // Accepting both would mean silently picking a winner. Refuse instead, so
    // the user is never left wondering which area was actually fetched.
    if (bounds_file_given && any_edge_given)
    {
        std::cerr << "FATAL: give either bounds_fname or west/south/east/north, "
                     "not both.\n";
        return 1;
    }
    if (bounds_mode != "outlets" && !bounds_file_given && !any_edge_given && !from_feature)
    {
        std::cerr << "FATAL: no area given. Set west, south, east and north "
                     "(WGS84 decimal degrees), or set bounds_fname to a "
                     "polygon or two-point vector file.\n";
        return 1;
    }

    if (bounds_mode != "outlets" && bounds_file_given)
    {
        // Resolve the path the same way the rest of lsdtt3 does: an absolute
        // bounds_fname wins; otherwise bounds_path, falling back to read_path.
        std::string bounds_file = sf["bounds_fname"];
        if (!std::filesystem::path(bounds_file).is_absolute())
        {
            const std::string dir = sf["bounds_path"].empty() ? pp.get_read_path()
                                                              : sf["bounds_path"];
            if (!dir.empty())
            {
                bounds_file = (std::filesystem::path(dir) / bounds_file).string();
            }
        }

        const lsdtt::lsdtt_bounds_from_vector_result bounds_result =
            lsdtt::bounds_from_vector_file(bounds_file, sf["bounds_layer"]);

        if (!bounds_result.warning.empty())
        {
            std::cerr << "WARNING: " << bounds_result.warning << "\n";
        }
        if (!bounds_result.ok)
        {
            std::cerr << "FATAL: " << bounds_result.message << "\n";
            return 1;
        }

        options.west  = bounds_result.west;
        options.south = bounds_result.south;
        options.east  = bounds_result.east;
        options.north = bounds_result.north;

        std::cout << "--- Bounds from vector ---\n"
                  << "File    : " << bounds_file << "\n"
                  << "Layer   : " << bounds_result.layer_name
                  << "  (" << bounds_result.geometry_kind << ", "
                  << bounds_result.n_features << " feature(s))\n"
                  << "Input CRS: " << bounds_result.source_crs << "\n\n";
    }
    else if (bounds_mode != "outlets" && !from_feature)
    {
        // All four edges are required: a missing one must be an error rather
        // than a silent zero, which would quietly fetch the Gulf of Guinea.
        for (const auto& bound : bounds)
        {
            const std::string text = sf[bound.first];
            if (text.empty())
            {
                std::cerr << "FATAL: " << bound.first
                          << " must be set (WGS84 decimal degrees), or use "
                             "bounds_fname instead.\n";
                return 1;
            }
            try
            {
                std::size_t consumed = 0;
                *bound.second = std::stod(text, &consumed);
                if (consumed != text.size())
                {
                    throw std::invalid_argument("trailing characters");
                }
            }
            catch (const std::exception&)
            {
                std::cerr << "FATAL: could not read " << bound.first
                          << " as a number (got '" << text << "').\n";
                return 1;
            }
        }
    }

    options.source = parsed_source;

    options.target_epsg   = ifs["target_epsg"];
    options.grid_spacing  = static_cast<double>(ff["grid_spacing"]);
    options.resampling    = sf["resampling_method"];
    options.size_px       = ifs["size_pixels"];
    options.no_data_value = static_cast<double>(ff["no_data_value"]);
    options.cache_dir     = sf["cache_dir"];

    options.http_timeout_seconds         = ifs["http_timeout_seconds"];
    options.http_connect_timeout_seconds = ifs["http_connect_timeout_seconds"];
    options.http_max_retry               = ifs["http_max_retry"];
    // A failed fetch is diagnosed: a stale download link is an error naming
    // the link, being offline stays "COULD NOT FETCH" (D9: on in the CLIs).
    options.diagnose_link_failures       = true;
    options.ot_dem_type                  = sf["ot_dem_type"];
    options.pc_collection                = sf["pc_collection"];
    options.pc_asset                     = sf["pc_asset"];
    options.source_resolution_metres     = static_cast<double>(ff["source_resolution_metres"]);
    options.surface_model_choice         = to_lower_copy(sf["surface_model_choice"]);
    options.source_collection_choice     = to_lower_copy(sf["source_collection_choice"]);
    options.max_output_pixels            = ifs["max_output_pixels"];
    options.max_download_megabytes       = static_cast<double>(ff["max_download_megabytes"]);
    options.max_tiles                    = ifs["max_tiles"];
    options.request_delay_milliseconds   = ifs["request_delay_milliseconds"];
    if (options.source_resolution_metres > 0.0 &&
        (options.source == lsdtt::lsdtt_dem_source::cop30_aws ||
         options.source == lsdtt::lsdtt_dem_source::cop90_aws ||
         options.source == lsdtt::lsdtt_dem_source::opentopography))
    {
        std::cerr << "WARNING: source_resolution_metres is not used by "
                  << lsdtt::dem_source_name(options.source) << " and is ignored.\n";
    }
    const std::string lerc_warning = lsdtt::lerc_source_warning(options.source);
    if (!lerc_warning.empty()) std::cerr << "WARNING: " << lerc_warning << "\n";

    // -------------------------------------------------------------------------
    // Void filling: checked before any download, so a bad option costs nothing.
    // -------------------------------------------------------------------------
    const bool run_fetched_nodata_fill = bf["run_fetched_nodata_fill"];
    lsdtt::lsdtt_fetched_void_fill_options void_fill_options;
    if (run_fetched_nodata_fill)
    {
        if (bounds_mode == "outlets")
        {
            std::cerr << "FATAL: run_fetched_nodata_fill is not available with bounds_mode: "
                         "outlets (each group DEM is verified by flow routing as it is "
                         "fetched). Fetch the groups first, then fetch each with "
                         "bounds_fname: <group>_DEM.tif and run_fetched_nodata_fill: true.\n";
            return 1;
        }
        if (!parse_source_or_fail(sf["nodata_fill_secondary_source"],
                                  "nodata_fill_secondary_source",
                                  void_fill_options.secondary_source))
            return 1;
        void_fill_options.stage.fill.method = sf["nodata_fill_method_choice"];
        void_fill_options.stage.fill.scope = sf["nodata_fill_scope_choice"];
        void_fill_options.stage.fill.sea_tolerance_metres =
            static_cast<double>(ff["nodata_fill_sea_tolerance_metres"]);
        void_fill_options.stage.fill.max_iter = ifs["nodata_fill_max_iter"];
        // The sea: a vector (sea_mask_fname) decides when given; else
        // nodata_fill_min_elevation when set; else the about-0 m band.
        const float min_z = ff["nodata_fill_min_elevation"];
        const bool min_z_set = min_z != -9999.0f;
        if (!sf["sea_mask_fname"].empty())
        {
            const std::filesystem::path given(sf["sea_mask_fname"]);
            void_fill_options.stage.sea_vector_path =
                (given.is_absolute() || sf["sea_mask_fname"].rfind("/vsi", 0) == 0)
                    ? sf["sea_mask_fname"] : pp.get_read_path() + sf["sea_mask_fname"];
            void_fill_options.stage.sea_vector_layer = sf["sea_mask_layer"];
            try
            {
                void_fill_options.stage.sea_vector_options.side =
                    lsdtt::parse_sea_side_choice(sf["sea_mask_side_choice"], "sea_mask_side_choice");
            }
            catch (const std::exception& e)
            {
                std::cerr << "FATAL: " << e.what() << "\n";
                return 1;
            }
            void_fill_options.stage.sea_vector_options.max_distance_metres =
                ff["sea_mask_max_distance_metres"];
            if (!std::filesystem::exists(void_fill_options.stage.sea_vector_path) &&
                void_fill_options.stage.sea_vector_path.rfind("/vsi", 0) != 0)
            {
                std::cerr << "FATAL: sea_mask_fname " << void_fill_options.stage.sea_vector_path
                          << " does not exist.\n";
                return 1;
            }
            for (const char* key : {"nodata_fill_min_elevation", "nodata_fill_sea_tolerance_metres"})
                if (pp.parameter_supplied(key))
                    std::cerr << "WARNING: " << key << " is ignored: sea_mask_fname decides "
                                 "the sea (every other void is land).\n";
        }
        else if (min_z_set)
        {
            void_fill_options.stage.fill.min_elevation = static_cast<double>(min_z);
            if (pp.parameter_supplied("nodata_fill_sea_tolerance_metres"))
                std::cerr << "WARNING: nodata_fill_sea_tolerance_metres is ignored: "
                             "nodata_fill_min_elevation decides the sea.\n";
        }
        void_fill_options.stage.resampling = sf["resampling_method"];
        void_fill_options.stage.allow_datum_mismatch = bf["nodata_fill_allow_datum_mismatch"];
        if (bf["write_nodata_fill_code_raster"])
            void_fill_options.stage.code_raster_path =
                pp.make_output_path("_nodata_fill_code.tif");
        const std::string fill_error = lsdtt::check_void_fill_options(
            void_fill_options.stage.fill, true, "nodata_fill_secondary_source");
        if (!fill_error.empty())
        {
            std::cerr << "FATAL: " << fill_error << ".\n";
            return 1;
        }
        // An area with no valid cell is kept so it can be filled.
        options.allow_no_valid_cells = true;
    }
    else
    {
        for (const char* key : {"nodata_fill_method_choice", "nodata_fill_secondary_source",
                                "nodata_fill_scope_choice", "nodata_fill_sea_tolerance_metres",
                                "nodata_fill_allow_datum_mismatch",
                                "write_nodata_fill_code_raster", "nodata_fill_max_iter",
                                "nodata_fill_min_elevation", "sea_mask_fname",
                                "sea_mask_layer", "sea_mask_side_choice",
                                "sea_mask_max_distance_metres"})
            if (pp.parameter_supplied(key))
                std::cerr << "WARNING: " << key << " is set but run_fetched_nodata_fill is false, "
                             "so it is ignored.\n";
    }

    // What is done to the elevation range, always said (Simon, 2026-12-06):
    // unlike lsdtt-raster-preprocessing, no valid cell is removed here.
    {
        std::ostringstream w;
        w << "WARNING: elevation thresholds in lsdtt-fetch-raster: none are applied. No valid "
             "cell is removed for being low or high, so land below sea level is kept, and the "
             "sea is left as the source stores it (NoData in GEM-15 and other water-masked "
             "sources; valid cells near 0 m in GLO-30 and most global DEMs). To remove the sea "
             "or an elevation range, run lsdtt-raster-preprocessing on the output "
             "(min_elevation, maximum_elevation, sea_mask_fname).\n";
        if (run_fetched_nodata_fill)
        {
            const auto& st = void_fill_options.stage;
            w << "  The NoData fill leaves as sea (NoData) the voids chosen by ";
            if (!st.sea_vector_path.empty())
                w << "sea_mask_fname " << st.sea_vector_path << ": voids on its sea side. "
                     "Every other void is filled, whatever its elevation.\n";
            else if (std::isfinite(st.fill.min_elevation))
                w << "nodata_fill_min_elevation = " << st.fill.min_elevation << " m: voids "
                     "joined to the DEM edge where the secondary is below it or NoData. Land "
                     "below sea level but above " << st.fill.min_elevation << " m is filled.\n";
            else
                w << "the about-0 m rule: voids joined to the DEM edge where the secondary is "
                     "NoData or within " << st.fill.sea_tolerance_metres << " m of 0 m "
                     "(nodata_fill_sea_tolerance_metres). Land below sea level is filled. Low "
                     "coastal land within that band of 0 m and joined to the sea may be left "
                     "NoData: give the coastline as sea_mask_fname, or set "
                     "nodata_fill_min_elevation, to decide it yourself.\n";
        }
        std::cerr << w.str();
    }

    if (rotate_after_fetch)
    {
        options.use_frame = true;
        options.frame = feature_frame;
        options.frame_file_path = pp.make_output_path("_oblique_DEM_rotation_frame.txt");
        options.frame_provenance.created_by = k_tool_name;
        options.frame_provenance.feature_fname =
            std::filesystem::path(feature_file).filename().string();
        options.frame_provenance.feature_layer = feature_layer;
    }

    lsdtt::lsdtt_outlet_bounds_discovery_result outlet_discovery_result;
    bool have_outlet_discovery = false;
    lsdtt::lsdtt_coastal_mask_resolution outlet_coastal_mask_resolution;
    bool have_outlet_coastal_mask = false;
    lsdtt::lsdtt_dem_source outlet_prefetch_source_selected = parsed_prefetch_source;
    lsdtt::lsdtt_dem_source outlet_prefetch_source_requested = parsed_prefetch_source;
    bool have_outlet_prefetch_plan = false;
    const bool size_to_basins =
        bounds_mode == "outlets" && to_lower_copy(sf["outlet_box_choice"]) == "reported_area";

    if (bounds_mode == "outlets" && !size_to_basins)
    {
        lsdtt::lsdtt_dem_source selected_prefetch_source = parsed_prefetch_source;
        bool prefetch_ot_key_ready = false;
        std::string prefetch_ot_key_source;

        if (bf["basin_nested_enable"] &&
            parsed_prefetch_source == lsdtt::lsdtt_dem_source::opentopography)
        {
            lsdtt::lsdtt_secret_request prefetch_key_request;
            prefetch_key_request.env_var = "OT_API_KEY";
            prefetch_key_request.file_env_var = "OT_API_KEY_FILE";
            prefetch_key_request.prompt = "OpenTopography API key (input hidden): ";
            // Step 4 plumbing only: do not prompt yet before coarse-stage fetch
            // execution is wired in.
            prefetch_key_request.allow_prompt = false;

            const lsdtt::lsdtt_secret_result prefetch_secret =
                lsdtt::resolve_secret(prefetch_key_request);
            if (prefetch_secret.found)
            {
                prefetch_ot_key_ready = true;
                prefetch_ot_key_source = prefetch_secret.source;
                if (!prefetch_secret.warning.empty())
                {
                    std::cerr << "WARNING: " << prefetch_secret.warning << "\n";
                }
            }
            else if (allow_auth_fallback_to_keyless)
            {
                selected_prefetch_source = auth_fallback_source;
                std::cerr << "WARNING: coarse prefetch requested opentopography but no "
                             "credential was resolved; falling back to "
                          << lsdtt::dem_source_name(selected_prefetch_source)
                          << ". Reason: " << prefetch_secret.message << "\n";
            }
            else
            {
                std::cerr << "WARNING: coarse prefetch requested opentopography but no "
                             "credential was resolved and fallback is disabled. "
                             "Nested coarse prefetch may fail when Step 4 fetch "
                             "execution is enabled. Reason: "
                          << prefetch_secret.message << "\n";
            }
        }

        if (bf["basin_nested_enable"])
        {
            have_outlet_prefetch_plan = true;
            outlet_prefetch_source_selected = selected_prefetch_source;
            outlet_prefetch_source_requested = parsed_prefetch_source;

            std::cout << "--- Nested prefetch plan (Step 4 plumbing) ---\n"
                      << "Requested source : "
                      << lsdtt::dem_source_name(parsed_prefetch_source) << "\n"
                      << "Selected source  : "
                      << lsdtt::dem_source_name(selected_prefetch_source) << "\n"
                      << "Coarse demtype   : " << sf["coarse_prefetch_demtype"] << "\n";
            if (prefetch_ot_key_ready)
            {
                std::cout << "OT key source    : " << prefetch_ot_key_source << "\n";
            }
            std::cout << "\n";
        }

        const std::string coastal_mask_mode = to_lower_copy(sf["coastal_mask_mode"]);
        if (coastal_mask_mode == "clip_bbox_edges")
        {
            lsdtt::lsdtt_coastal_mask_request mask_request;
            mask_request.mode       = sf["coastal_mask_mode"];
            mask_request.dataset    = sf["coastal_mask_dataset"];
            mask_request.allow_dataset_download =
                bf["coastal_mask_auto_download"];
            mask_request.mask_fname = sf["coastal_mask_fname"];
            mask_request.mask_path  = sf["coastal_mask_path"];
            mask_request.mask_layer = sf["coastal_mask_layer"];
            mask_request.read_path  = pp.get_read_path();

            outlet_coastal_mask_resolution =
                lsdtt::resolve_coastal_land_mask(mask_request);
            have_outlet_coastal_mask = true;

            if (!outlet_coastal_mask_resolution.warning.empty())
            {
                std::cerr << "WARNING: " << outlet_coastal_mask_resolution.warning << "\n";
            }

            if (outlet_coastal_mask_resolution.available)
            {
                std::cout << "--- Coastal mask resolution ---\n"
                          << "Mode       : " << sf["coastal_mask_mode"] << "\n"
                          << "Dataset    : " << sf["coastal_mask_dataset"] << "\n"
                          << "Mask file  : " << outlet_coastal_mask_resolution.path << "\n"
                          << "Mask layer : " << outlet_coastal_mask_resolution.layer_name << "\n\n";
            }
            else
            {
                std::cerr << "WARNING: coastal pre-download clipping unavailable: "
                          << outlet_coastal_mask_resolution.message << "\n"
                          << "         Falling back to radius-only first-pass bounds.\n";
            }
        }

        std::string outlet_file = sf["outlet_points_fname"];
        if (!std::filesystem::path(outlet_file).is_absolute())
        {
            const std::string dir = sf["outlet_points_path"].empty() ? pp.get_read_path()
                                                                       : sf["outlet_points_path"];
            if (!dir.empty())
            {
                outlet_file = (std::filesystem::path(dir) / outlet_file).string();
            }
        }

        std::vector<lsdtt::lsdtt_outlet_point_wgs84> outlet_points;
        try
        {
            outlet_points = lsdtt::load_outlet_points_wgs84(outlet_file);
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: " << e.what() << "\n";
            return 1;
        }

        lsdtt::lsdtt_outlet_bounds_discovery_options discovery_options;
        discovery_options.initial_radius_km = static_cast<double>(ff["prefetch_initial_radius_km"]);
        discovery_options.expand_factor = static_cast<double>(ff["prefetch_expand_factor"]);
        discovery_options.max_iters = ifs["prefetch_max_iters"];

        lsdtt::lsdtt_outlet_bounds_discovery_result discovery =
            lsdtt::discover_outlet_bounds(outlet_points, discovery_options);
        if (!discovery.ok)
        {
            std::cerr << "FATAL: " << discovery.message << "\n";
            return 1;
        }

        if (have_outlet_coastal_mask && outlet_coastal_mask_resolution.available)
        {
            int n_clipped = 0;
            int n_ok = 0;

            double merged_w = std::numeric_limits<double>::infinity();
            double merged_s = std::numeric_limits<double>::infinity();
            double merged_e = -std::numeric_limits<double>::infinity();
            double merged_n = -std::numeric_limits<double>::infinity();

            for (lsdtt::lsdtt_outlet_bounds_record& rec : discovery.records)
            {
                if (rec.status != "ok") continue;

                lsdtt::lsdtt_wgs84_bbox rec_bbox;
                rec_bbox.west = rec.west;
                rec_bbox.south = rec.south;
                rec_bbox.east = rec.east;
                rec_bbox.north = rec.north;

                const lsdtt::lsdtt_coastal_bbox_clip_result clip =
                    lsdtt::clip_bbox_edges_to_land(
                        outlet_coastal_mask_resolution.path,
                        outlet_coastal_mask_resolution.layer_name,
                        rec_bbox,
                        rec.longitude,
                        rec.latitude,
                        static_cast<double>(ff["coastal_mask_edge_buffer_km"]));

                if (!clip.warning.empty())
                {
                    std::cerr << "WARNING: outlet " << rec.point_id
                              << ": " << clip.warning << "\n";
                }

                if (clip.ok)
                {
                    if (clip.clipped)
                    {
                        ++n_clipped;
                        rec.west = clip.bbox.west;
                        rec.south = clip.bbox.south;
                        rec.east = clip.bbox.east;
                        rec.north = clip.bbox.north;
                    }
                    rec.message += " | coastal_clip: " + clip.message;
                }
                else
                {
                    rec.message += " | coastal_clip_failed: " + clip.message;
                }

                ++n_ok;
                merged_w = std::min(merged_w, rec.west);
                merged_s = std::min(merged_s, rec.south);
                merged_e = std::max(merged_e, rec.east);
                merged_n = std::max(merged_n, rec.north);
            }

            if (n_ok > 0)
            {
                discovery.merged_west = merged_w;
                discovery.merged_south = merged_s;
                discovery.merged_east = merged_e;
                discovery.merged_north = merged_n;

                std::cout << "--- Coastal bbox clipping ---\n"
                          << "Outlets clipped: " << n_clipped << " / " << n_ok << "\n"
                          << "Merged bbox    : " << discovery.merged_west << ", "
                          << discovery.merged_south << " to "
                          << discovery.merged_east << ", "
                          << discovery.merged_north << "\n\n";
            }
        }

        const std::string status_csv = pp.make_output_path("_outlet_bounds_status.csv");
        std::string write_error;
        if (!lsdtt::write_outlet_bounds_status_csv(status_csv, discovery, write_error))
        {
            std::cerr << "FATAL: " << write_error << "\n";
            return 1;
        }

        options.west = discovery.merged_west;
        options.south = discovery.merged_south;
        options.east = discovery.merged_east;
        options.north = discovery.merged_north;
        outlet_discovery_result = discovery;
        have_outlet_discovery = true;

        std::cout << "--- Outlet bounds discovery (E1) ---\n"
                  << "Outlet file : " << outlet_file << "\n"
                  << "Points read : " << outlet_points.size() << "\n"
                  << "Merged bbox : " << options.west << ", " << options.south
                  << " to " << options.east << ", " << options.north << "\n"
                  << "Status CSV  : " << status_csv << "\n"
                  << "NOTE: E1 uses radius-based first guesses; DEM-routed basin checks "
                     "arrive in E2+.\n\n";
    }

    auto is_opentopography_auth_failure = [&](const std::string& message) -> bool
    {
        const std::string lower = to_lower_copy(message);
        return
            lower.find("api key") != std::string::npos ||
            lower.find("credential") != std::string::npos ||
            lower.find("401") != std::string::npos ||
            lower.find("403") != std::string::npos ||
            lower.find("forbidden") != std::string::npos ||
            lower.find("unauthor") != std::string::npos;
    };

    auto fetch_with_auth_fallback =
        [&](const lsdtt::lsdtt_fetch_options& requested_options,
            const std::string& out_path,
            const std::string& stage_label,
            lsdtt::lsdtt_fetch_options& used_options,
            lsdtt::lsdtt_fetch_result& result,
            std::string& safe_message) -> bool
    {
        used_options = requested_options;

        if (used_options.source == lsdtt::lsdtt_dem_source::opentopography)
        {
            lsdtt::lsdtt_secret_request request;
            request.env_var      = "OT_API_KEY";
            request.file_env_var = "OT_API_KEY_FILE";
            request.prompt       = "OpenTopography API key (input hidden): ";

            const lsdtt::lsdtt_secret_result secret = lsdtt::resolve_secret(request);
            if (!secret.found)
            {
                if (allow_auth_fallback_to_keyless)
                {
                    std::cerr
                        << "WARNING: " << stage_label
                        << ": OpenTopography credential not available; "
                        << "falling back from opentopography to "
                        << lsdtt::dem_source_name(auth_fallback_source)
                        << ". Reason: " << secret.message << "\n";
                    used_options.source = auth_fallback_source;
                    used_options.api_key.clear();
                }
                else
                {
                    std::cerr << "FATAL: " << secret.message << "\n";
                    return false;
                }
            }
            else
            {
                if (!secret.warning.empty())
                {
                    std::cerr << "WARNING: " << secret.warning << "\n";
                }
                std::cout << "OpenTopography key resolved from: "
                          << secret.source << "\n";
                used_options.api_key = secret.value;
            }
        }

        result = lsdtt::fetch_dem(used_options, out_path);
        safe_message = lsdtt::mask_secret(result.message, used_options.api_key);

        if ((result.skipped || !result.ok) && !result.link_stale &&
            used_options.source == lsdtt::lsdtt_dem_source::opentopography &&
            allow_auth_fallback_to_keyless &&
            is_opentopography_auth_failure(safe_message))
        {
            std::cerr
                << "WARNING: " << stage_label << ": OpenTopography auth failed; "
                << "falling back from opentopography to "
                << lsdtt::dem_source_name(auth_fallback_source)
                << ". Reason: " << safe_message << "\n"
                << "WARNING: if you meant to use your OpenTopography API key, it did "
                   "not work: the key was rejected, or a proxy or firewall refused the "
                   "request (HTTP 401/403/407/429). The data below come from "
                << lsdtt::dem_source_name(auth_fallback_source)
                << ", not OpenTopography. Check the key, or set "
                   "allow_auth_fallback_to_keyless: false to stop instead.\n";

            lsdtt::lsdtt_fetch_options fallback_options = used_options;
            fallback_options.source = auth_fallback_source;
            fallback_options.api_key.clear();

            std::cout << "Retrying fetch with fallback source: "
                      << lsdtt::dem_source_name(fallback_options.source) << "\n";
            result = lsdtt::fetch_dem(fallback_options, out_path);
            safe_message = lsdtt::mask_secret(result.message, fallback_options.api_key);
            used_options = fallback_options;
        }
        return true;
    };

    // A stale download link (result.link_stale): the provider moved or removed
    // the data. Its message is the standard stale-link text. A stale result
    // has skipped = false, so it is tested before the skipped and !ok
    // branches. The CSV manifests get one line, not the message.
    auto stale_link_summary = [](const lsdtt::lsdtt_fetch_result& result) -> std::string
    {
        return "stale download link: " + result.link_tested_url +
               (result.link_http_status > 0
                    ? " (HTTP " + std::to_string(result.link_http_status) + ")"
                    : std::string());
    };

    auto print_fetch_success = [&](const lsdtt::lsdtt_fetch_options& used_options,
                                   const lsdtt::lsdtt_fetch_result& result)
    {
        for (const std::string& w : result.warnings) std::cerr << "WARNING: " << w << "\n";
        std::cout << "Fetched " << result.n_cols << " x " << result.n_rows
                  << " pixels at " << result.grid_spacing << " m, ";
        if (result.in_frame)
            std::cout << "oblique frame (rotate back to EPSG:" << result.rotate_back_epsg
                      << ")\n";
        else
            std::cout << "EPSG:" << result.epsg << "\n";
        std::cout << "Source tiles: ";
        for (std::size_t i = 0; i < result.tiles.size(); ++i)
        {
            if (i) std::cout << ", ";
            std::cout << result.tiles[i];
        }
        std::cout << "\n";
        if (result.from_cache) std::cout << "(reused from cache)\n";
        std::string surface, datum;
        for (const auto& kv : result.provenance)
        {
            if (kv.first == "LSDTT_SURFACE_MODEL") surface = kv.second;
            if (kv.first == "LSDTT_VERTICAL_DATUM") datum = kv.second;
            lsdtt::lsdtt_run_record::add_provenance(kv.first, kv.second);
        }
        if (!surface.empty()) std::cout << "Surface     : " << surface << "\n";
        if (!datum.empty())   std::cout << "Vertical    : " << datum << ", metres\n";
        std::cout << "Wrote: " << result.path << "\n\n";

        const lsdtt::lsdtt_dem_source_info& info = lsdtt::dem_source_info(used_options.source);
        if (!info.legacy_path)
        {
            std::cout << "--- Please acknowledge this data ---\n"
                      << info.licence_attribution << "\n\n";
        }

        if (used_options.source == lsdtt::lsdtt_dem_source::opentopography)
        {
            const lsdtt::lsdtt_ot_dataset* dataset =
                lsdtt::ot_dataset_info(used_options.ot_dem_type);
            if (dataset != nullptr)
            {
                std::cout << "--- Please cite this data ---\n"
                          << dataset->name << " (" << dataset->demtype << ")\n"
                          << dataset->citation << "\n\n"
                          << "Also acknowledge OpenTopography, which is supported "
                             "by the US National Science\nFoundation "
                             "(NSF awards 2410799, 2410800, 2410801).\n\n";
            }
        }
    };

    // The void fill of a fetched DEM (run_fetched_nodata_fill): fetch the
    // secondary, fill, rewrite the DEM. False (after printing why) when the
    // fill could not be done; the unfilled DEM is then removed, so a workflow
    // never mistakes it for the filled one it asked for.
    auto run_void_fill = [&](const lsdtt::lsdtt_fetch_options& used_options,
                             const std::string& out_path) -> bool
    {
        lsdtt::lsdtt_fetched_void_fill_options fill_options = void_fill_options;
        const lsdtt::lsdtt_dem_source_info& secondary =
            lsdtt::dem_source_info(fill_options.secondary_source);
        std::cout << "--- Void fill ---\n"
                  << "Secondary   : " << secondary.name << " (" << secondary.title << ")\n"
                  << "Method      : " << fill_options.stage.fill.method
                  << " (scope " << fill_options.stage.fill.scope << ")\n";

        const auto remove_unfilled = [&]() -> std::string
        {
            std::error_code ec;
            std::filesystem::remove(out_path, ec);
            if (used_options.use_frame && !used_options.frame_file_path.empty())
                std::filesystem::remove(used_options.frame_file_path, ec);
            return "The unfilled DEM " + out_path + " was removed, because "
                   "run_fetched_nodata_fill: true asked for a filled one" +
                   (used_options.cache_dir.empty()
                        ? std::string()
                        : " (the raw fetch stays in cache_dir)") +
                   ". Set run_fetched_nodata_fill: false to keep the DEM unfilled.";
        };

        if (fill_options.secondary_source == lsdtt::lsdtt_dem_source::opentopography)
        {
            // The same key resolution as dem_source: never a parameter.
            lsdtt::lsdtt_secret_request request;
            request.env_var      = "OT_API_KEY";
            request.file_env_var = "OT_API_KEY_FILE";
            request.prompt       = "OpenTopography API key (input hidden): ";
            const lsdtt::lsdtt_secret_result secret = lsdtt::resolve_secret(request);
            if (!secret.found)
            {
                std::cerr << "FATAL: the void-fill secondary, " << secondary.title << " ("
                          << secondary.name << "), needs an OpenTopography API key: "
                          << secret.message << "\n" << remove_unfilled() << "\n";
                return false;
            }
            if (!secret.warning.empty()) std::cerr << "WARNING: " << secret.warning << "\n";
            fill_options.secondary_api_key = secret.value;
        }

        const lsdtt::lsdtt_void_fill_stage_result vf =
            lsdtt::fill_fetched_dem_voids(out_path, used_options, fill_options);
        for (const std::string& n : vf.notes) std::cout << n << "\n";
        for (const std::string& w : vf.warnings)
            std::cerr << "WARNING: " << lsdtt::mask_secret(w, fill_options.secondary_api_key)
                      << "\n";
        if (!vf.ok)
        {
            const std::string message =
                lsdtt::mask_secret(vf.message, fill_options.secondary_api_key);
            if (vf.secondary_fetch_failed && !vf.secondary_link_stale)
                std::cerr << "FATAL: " << message << "\n"
                          << "No void fill without the secondary.\n";
            else
                std::cerr << "FATAL: " << message << "\n";
            std::cerr << remove_unfilled() << "\n";
            return false;
        }

        std::cout << "Secondary tiles: ";
        for (std::size_t i = 0; i < vf.secondary_tiles.size(); ++i)
            std::cout << (i ? ", " : "") << vf.secondary_tiles[i];
        std::cout << "\n" << vf.message << "\n"
                  << std::fixed << std::setprecision(2)
                  << "Voids       : " << vf.void_percent << " % of the cells ("
                  << vf.fill.n_void << ")\n"
                  << "  filled    : " << vf.filled_percent << " % of the voids\n"
                  << "  left      : " << vf.left_percent << " % (code 4)\n"
                  << "  sea       : " << vf.sea_percent << " % (code 6)\n"
                  << std::defaultfloat << std::setprecision(6);
        if (vf.fill.n_sea > 0 && fill_options.stage.sea_vector_path.empty() &&
            !std::isfinite(fill_options.stage.fill.min_elevation))
            std::cout << "NOTE: the sea was found by the about-0 m rule (edge-connected voids "
                         "where the secondary is within nodata_fill_sea_tolerance_metres of 0 m). "
                         "Low coastal land near 0 m joined to the sea can be called sea by it; "
                         "give the coastline as sea_mask_fname to fill every land void.\n";
        for (const auto& kv : vf.provenance)
            lsdtt::lsdtt_run_record::add_provenance(kv.first, kv.second);
        std::cout << "Rewrote: " << out_path << " (filled)\n";
        if (!vf.code_raster_path.empty())
        {
            std::cout << "Wrote: " << vf.code_raster_path << "\n";
            lsdtt::lsdtt_run_record::add_output(vf.code_raster_path);
        }
        std::cout << "\n--- Please acknowledge the void-fill data ---\n"
                  << vf.secondary_licence << "\n\n";
        return true;
    };

    struct group_verify_result
    {
        bool ok = false;
        double min_edge_margin_px = 0.0;
        double min_nodata_margin_px = 0.0;
        bool tight_bbox_valid = false;
        double tight_west = 0.0;
        double tight_south = 0.0;
        double tight_east = 0.0;
        double tight_north = 0.0;
        std::string message;
    };

    auto verify_group_dem =
        [&](const std::string& dem_path,
            const lsdtt::lsdtt_dem_group& group,
            int required_edge_buffer_px,
            int required_nodata_buffer_px) -> group_verify_result
    {
        group_verify_result out;
        out.min_edge_margin_px = std::numeric_limits<double>::infinity();
        out.min_nodata_margin_px = std::numeric_limits<double>::infinity();

        lsdtt::lsdtt_raster_cpu dem;
        try
        {
            lsdtt::lsdtt_data_loader loader;
            loader.open_raster(dem_path);
            dem = lsdtt::lsdtt_raster_cpu(loader);
        }
        catch (const std::exception& e)
        {
            out.message = std::string("could not load final DEM for verification: ") + e.what();
            return out;
        }

        const lsdtt::lsdtt_raster_meta& meta = dem.get_meta();
        const lsdtt::lsdtt_array2d_u8& mask = dem.get_mask_array();

        lsdtt::lsdtt_flowinfo_options flow_options;
        flow_options.boundary_conditions = "oooo";
        flow_options.interior_nodata_is_outlet = true;
        flow_options.allow_pits_as_outlets = true;

        lsdtt::lsdtt_flowinfo flow;
        try
        {
            flow.create(dem.get_data_array(), mask, meta, flow_options);
        }
        catch (const std::exception& e)
        {
            out.message = std::string("could not build flow routing for verification: ") + e.what();
            return out;
        }

        // lsdtt_coordinate_transform owns the OGR handles and hides them behind
        // a pimpl, so this CLI needs no GDAL header. It throws where the raw
        // OGR calls returned null or false, hence the try/catch here and at
        // each transform below -- the control flow is unchanged.
        if (meta.crs_wkt.empty())
        {
            out.message = "could not parse DEM projection for verification";
            return out;
        }

        lsdtt::lsdtt_coordinate_transform tx;
        lsdtt::lsdtt_coordinate_transform tx_to_wgs84;
        try
        {
            tx = lsdtt::lsdtt_coordinate_transform::from_source_epsg(
                4326, meta.crs_wkt);
            tx_to_wgs84 = lsdtt::lsdtt_coordinate_transform::from_epsg(
                meta.crs_wkt, 4326);
        }
        catch (const std::exception&)
        {
            out.message = "could not create EPSG:4326<->DEM transforms for verification";
            return out;
        }

        const int n_cols = meta.n_cols;
        const int n_rows = meta.n_rows;

        const std::string snap_method = to_lower_copy(sf["basin_outlet_snapping_method"]);
        lsdtt::lsdtt_square_snap_options square_snap_options;
        square_snap_options.contributing_pixels_threshold =
            static_cast<std::uint64_t>(ifs["basin_outlet_contributing_pixels_threshold"]);
        square_snap_options.min_search_radius_pixels =
            ifs["basin_outlet_snap_min_search_radius_pixels"];
        square_snap_options.max_search_radius_pixels =
            ifs["basin_outlet_snap_max_search_radius_pixels"];

        lsdtt::lsdtt_downstream_snap_options downstream_snap_options;
        downstream_snap_options.contributing_pixels_threshold =
            static_cast<std::uint64_t>(ifs["basin_outlet_contributing_pixels_threshold"]);

        bool all_ok = true;
        std::string fail_message;
        bool has_basin_pixels = false;
        int basin_r_min = n_rows;
        int basin_r_max = -1;
        int basin_c_min = n_cols;
        int basin_c_max = -1;

        for (std::size_t rec_idx : group.record_indices)
        {
            const auto& rec = outlet_discovery_result.records[rec_idx];
            double x = rec.longitude;
            double y = rec.latitude;
            try
            {
                tx.transform_in_place(x, y);
            }
            catch (const std::exception&)
            {
                all_ok = false;
                fail_message = "outlet transform failed on final DEM";
                break;
            }

            int col = -1;
            int row = -1;
            try
            {
                col = lsdtt::col_from_x(meta, x);
                row = lsdtt::row_from_y(meta, y);
            }
            catch (const std::exception&)
            {
                all_ok = false;
                fail_message = "outlet lies outside final DEM";
                break;
            }

            if (row < 0 || row >= n_rows || col < 0 || col >= n_cols)
            {
                all_ok = false;
                fail_message = "outlet lies outside final DEM";
                break;
            }

            const lsdtt::lsdtt_snap_result snap = lsdtt::snap_pixel_by_method(
                flow, row, col, snap_method, square_snap_options,
                downstream_snap_options);
            if (snap.status != lsdtt::lsdtt_snap_status::success)
            {
                all_ok = false;
                fail_message = snap_method == "none"
                    ? "outlet pixel is invalid on final DEM"
                    : "could not snap outlet to channel cell (" + snap_method + ")";
                break;
            }
            const std::int64_t snapped_flat = snap.snapped_flat;

            const lsdtt::lsdtt_flat_index_slice basin_pixels =
                flow.upslope_nodes(snapped_flat);

            for (std::int64_t flat : basin_pixels)
            {
                const int br = flow.row_from_flat_unchecked(flat);
                const int bc = flow.col_from_flat_unchecked(flat);
                has_basin_pixels = true;
                basin_r_min = std::min(basin_r_min, br);
                basin_r_max = std::max(basin_r_max, br);
                basin_c_min = std::min(basin_c_min, bc);
                basin_c_max = std::max(basin_c_max, bc);

                const int edge_margin = std::min(
                    std::min(br, n_rows - 1 - br),
                    std::min(bc, n_cols - 1 - bc));
                out.min_edge_margin_px =
                    std::min(out.min_edge_margin_px, static_cast<double>(edge_margin));

                if (edge_margin < required_edge_buffer_px)
                {
                    all_ok = false;
                    fail_message = "basin pixel buffer to raster edge is too small";
                    break;
                }

                int nodata_margin = required_nodata_buffer_px + 1;
                bool found_nodata = false;
                for (int r = std::max(0, br - required_nodata_buffer_px);
                     r <= std::min(n_rows - 1, br + required_nodata_buffer_px) && !found_nodata;
                     ++r)
                {
                    for (int c = std::max(0, bc - required_nodata_buffer_px);
                         c <= std::min(n_cols - 1, bc + required_nodata_buffer_px);
                         ++c)
                    {
                        if (mask(r, c) == 0)
                        {
                            nodata_margin = std::max(std::abs(r - br), std::abs(c - bc));
                            found_nodata = true;
                            break;
                        }
                    }
                }

                if (found_nodata)
                {
                    out.min_nodata_margin_px =
                        std::min(out.min_nodata_margin_px, static_cast<double>(nodata_margin));
                    if (nodata_margin <= required_nodata_buffer_px)
                    {
                        all_ok = false;
                        fail_message = "basin pixel buffer to nodata is too small";
                        break;
                    }
                }
                else
                {
                    out.min_nodata_margin_px =
                        std::min(out.min_nodata_margin_px,
                                 static_cast<double>(required_nodata_buffer_px + 1));
                }
            }

            if (!all_ok)
            {
                break;
            }
        }

        if (has_basin_pixels)
        {
            const int tight_buffer_px = ifs["tight_basin_bbox_buffer_pixels"];
            const int r0 = std::max(0, basin_r_min - tight_buffer_px);
            const int r1 = std::min(n_rows - 1, basin_r_max + tight_buffer_px);
            const int c0 = std::max(0, basin_c_min - tight_buffer_px);
            const int c1 = std::min(n_cols - 1, basin_c_max + tight_buffer_px);

            const double x_min = meta.x_min + static_cast<double>(c0) * meta.cell_size;
            const double x_max = meta.x_min + static_cast<double>(c1 + 1) * meta.cell_size;
            const double y_max = meta.y_max() - static_cast<double>(r0) * meta.cell_size;
            const double y_min = meta.y_max() - static_cast<double>(r1 + 1) * meta.cell_size;

            double x[4] = {x_min, x_min, x_max, x_max};
            double y[4] = {y_min, y_max, y_min, y_max};
            bool corners_ok = true;
            try
            {
                for (int k = 0; k < 4; ++k) tx_to_wgs84.transform_in_place(x[k], y[k]);
            }
            catch (const std::exception&)
            {
                corners_ok = false;
            }
            if (corners_ok)
            {
                out.tight_west = std::min(std::min(x[0], x[1]), std::min(x[2], x[3]));
                out.tight_east = std::max(std::max(x[0], x[1]), std::max(x[2], x[3]));
                out.tight_south = std::min(std::min(y[0], y[1]), std::min(y[2], y[3]));
                out.tight_north = std::max(std::max(y[0], y[1]), std::max(y[2], y[3]));
                out.tight_west = std::max(-180.0, std::min(180.0, out.tight_west));
                out.tight_east = std::max(-180.0, std::min(180.0, out.tight_east));
                out.tight_south = std::max(-90.0, std::min(90.0, out.tight_south));
                out.tight_north = std::max(-90.0, std::min(90.0, out.tight_north));
                out.tight_bbox_valid =
                    out.tight_west < out.tight_east && out.tight_south < out.tight_north;
            }
        }

        if (out.min_edge_margin_px == std::numeric_limits<double>::infinity())
        {
            out.min_edge_margin_px = -1.0;
        }
        if (out.min_nodata_margin_px == std::numeric_limits<double>::infinity())
        {
            out.min_nodata_margin_px = -1.0;
        }

        out.ok = all_ok;
        out.message = all_ok ? "verification passed" : fail_message;
        return out;
    };

    auto expand_bbox_for_retry =
        [&](double factor, double& west, double& south, double& east, double& north)
    {
        const double cx = 0.5 * (west + east);
        const double cy = 0.5 * (south + north);
        const double hx = 0.5 * (east - west) * factor;
        const double hy = 0.5 * (north - south) * factor;
        west = cx - hx;
        east = cx + hx;
        south = cy - hy;
        north = cy + hy;
        if (west < -180.0) west = -180.0;
        if (east > 180.0) east = 180.0;
        if (south < -90.0) south = -90.0;
        if (north > 90.0) north = 90.0;
    };

    auto sanitize_csv_field = [&](std::string s) -> std::string
    {
        std::replace(s.begin(), s.end(), ',', ';');
        std::replace(s.begin(), s.end(), '\n', ' ');
        std::replace(s.begin(), s.end(), '\r', ' ');
        return s;
    };

    auto write_group_basin_outlines_fgb =
        [&](const std::string& dem_path,
            const lsdtt::lsdtt_dem_group& group,
            const std::string& out_fgb_path,
            const std::string& stage_label,
            std::string& error_message) -> bool
    {
        try
        {
            lsdtt::lsdtt_data_loader loader;
            loader.open_raster(dem_path);
            lsdtt::lsdtt_raster_cpu dem(loader);

            const lsdtt::lsdtt_raster_meta& meta = dem.get_meta();
            const lsdtt::lsdtt_array2d_u8& mask = dem.get_mask_array();

            lsdtt::lsdtt_flowinfo_options flow_options;
            flow_options.boundary_conditions = "oooo";
            flow_options.interior_nodata_is_outlet = true;
            flow_options.allow_pits_as_outlets = true;

            lsdtt::lsdtt_flowinfo flow;
            flow.create(dem.get_data_array(), mask, meta, flow_options);

            if (meta.crs_wkt.empty())
            {
                error_message = "could not parse DEM projection for basin outlines";
                return false;
            }

            lsdtt::lsdtt_coordinate_transform tx;
            try
            {
                tx = lsdtt::lsdtt_coordinate_transform::from_source_epsg(
                    4326, meta.crs_wkt);
            }
            catch (const std::exception&)
            {
                error_message = "could not create EPSG:4326->DEM transform for basin outlines";
                return false;
            }

            struct basin_outline_feature
            {
                std::vector<lsdtt::lsdtt_xy> exterior;
                std::int64_t group_id = 0;
                std::int64_t point_id = 0;
            };
            std::vector<basin_outline_feature> features;

            for (std::size_t rec_idx : group.record_indices)
            {
                const auto& rec = outlet_discovery_result.records[rec_idx];

                double x = rec.longitude;
                double y = rec.latitude;
                try { tx.transform_in_place(x, y); }
                catch (const std::exception&) { continue; }

                int col = -1;
                int row = -1;
                try
                {
                    col = lsdtt::col_from_x(meta, x);
                    row = lsdtt::row_from_y(meta, y);
                }
                catch (const std::exception&)
                {
                    continue;
                }

                if (row < 0 || row >= meta.n_rows || col < 0 || col >= meta.n_cols)
                {
                    continue;
                }

                const std::string snap_method =
                    to_lower_copy(sf["basin_outlet_snapping_method"]);

                lsdtt::lsdtt_square_snap_options square_snap_options;
                square_snap_options.contributing_pixels_threshold =
                    static_cast<std::uint64_t>(ifs["basin_outlet_contributing_pixels_threshold"]);
                square_snap_options.min_search_radius_pixels =
                    ifs["basin_outlet_snap_min_search_radius_pixels"];
                square_snap_options.max_search_radius_pixels =
                    ifs["basin_outlet_snap_max_search_radius_pixels"];

                lsdtt::lsdtt_downstream_snap_options downstream_snap_options;
                downstream_snap_options.contributing_pixels_threshold =
                    static_cast<std::uint64_t>(ifs["basin_outlet_contributing_pixels_threshold"]);

                const lsdtt::lsdtt_snap_result snap = lsdtt::snap_pixel_by_method(
                    flow, row, col, snap_method, square_snap_options,
                    downstream_snap_options);
                if (snap.status != lsdtt::lsdtt_snap_status::success) continue;
                const std::int64_t snapped_flat = snap.snapped_flat;

                lsdtt::lsdtt_basin_cpu basin(snapped_flat, flow);
                lsdtt::lsdtt_basin_outline_cpu outline = basin.get_basin_outline();
                const lsdtt::lsdtt_vector_record poly_record =
                    outline.get_outline_as_polygon_record(static_cast<std::int32_t>(rec.point_id));
                if (std::holds_alternative<std::monostate>(poly_record.geometry)) continue;

                const lsdtt::lsdtt_polygon_geom poly =
                    std::get<lsdtt::lsdtt_polygon_geom>(poly_record.geometry);
                if (poly.exterior.size() < 4) continue;

                basin_outline_feature feat;
                feat.exterior = poly.exterior;
                feat.group_id = static_cast<std::int64_t>(group.group_id);
                feat.point_id = static_cast<std::int64_t>(rec.point_id);
                features.push_back(std::move(feat));
            }

            lsdtt::lsdtt_vector_schema schema;
            schema.field_names = {"group_id", "point_id", "stage"};
            schema.field_types = {
                lsdtt::lsdtt_vector_field_type::int64_type,
                lsdtt::lsdtt_vector_field_type::int64_type,
                lsdtt::lsdtt_vector_field_type::string_type
            };

            lsdtt::lsdtt_data_loader out_loader;
            out_loader.begin_vector_write(
                out_fgb_path,
                "basin_outlines",
                schema,
                meta.crs_wkt,
                lsdtt::vector_output_format::flatgeobuf,
                false
            );

            for (const basin_outline_feature& feat : features)
            {
                out_loader.write_polygon(
                    feat.exterior,
                    {
                        feat.group_id,
                        feat.point_id,
                        stage_label
                    }
                );
            }
            out_loader.finish_vector_write();
            return true;
        }
        catch (const std::exception& e)
        {
            error_message = e.what();
            return false;
        }
    };

    if (size_to_basins)
    {
        // ---------------------------------------------------------------------
        // A DEM fitted to each basin: locate, group, fetch, check.
        // ---------------------------------------------------------------------
        if (options.size_px > 0)
        {
            std::cerr << "WARNING: size_pixels is ignored with outlet_box_choice: reported_area.\n";
            options.size_px = 0;
        }

        lsdtt::lsdtt_outlet_dem_sizing_options sizing;
        sizing.area_factor = static_cast<double>(ff["outlet_box_area_factor"]);
        sizing.min_half_width_km = static_cast<double>(ff["outlet_box_min_half_width_km"]);
        sizing.no_area_half_width_km = static_cast<double>(ff["prefetch_initial_radius_km"]);
        sizing.coarse_min_area_km2 = static_cast<double>(ff["outlet_coarse_locate_min_area_km2"]);
        sizing.coarse_grid_spacing_m = static_cast<double>(ff["outlet_coarse_locate_grid_spacing"]);
        sizing.final_grid_spacing_m = std::max(90.0, options.grid_spacing);
        sizing.expand_factor = static_cast<double>(ff["prefetch_expand_factor"]);
        sizing.max_passes = ifs["prefetch_max_iters"];
        sizing.edge_buffer_pixels = ifs["prefetch_edge_buffer_pixels"];
        sizing.snapping.snapping_method = to_lower_copy(sf["sample_basin_snapping_method"]);
        sizing.snapping.snap_max_distance_m =
            static_cast<double>(ff["sample_basin_snap_max_search_radius_metres"]);
        sizing.snapping.area_ratio_tolerance =
            static_cast<double>(ff["sample_basin_area_mismatch_tolerance"]);
        sizing.snapping.coarse_coordinate_decimals = ifs["sample_basin_coarse_coordinate_decimals"];
        sizing.snapping.coarse_snap_max_distance_m =
            static_cast<double>(ff["sample_basin_coarse_coordinate_snap_max_search_radius_metres"]);
        lsdtt::lsdtt_outlet_dem_sizing_options final_check = sizing;
        final_check.edge_buffer_pixels = ifs["final_basin_edge_buffer_pixels"];

        std::string outlet_file = sf["outlet_points_fname"];
        if (!std::filesystem::path(outlet_file).is_absolute())
        {
            const std::string dir = sf["outlet_points_path"].empty() ? pp.get_read_path()
                                                                     : sf["outlet_points_path"];
            if (!dir.empty()) outlet_file = (std::filesystem::path(dir) / outlet_file).string();
        }

        try
        {
            lsdtt::check_outlet_dem_sizing_options(sizing);
            lsdtt::check_outlet_dem_sizing_options(final_check);
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: " << e.what() << "\n";
            return 1;
        }

        lsdtt::lsdtt_sample_points_read_result outlets;
        try
        {
            // The reader puts points on a grid: give it the whole globe in
            // degrees, so the coordinates come back as longitude, latitude.
            lsdtt::lsdtt_raster_meta globe;
            globe.n_cols = 360;
            globe.n_rows = 180;
            globe.cell_size = 1.0;
            globe.x_min = -180.0;
            globe.y_min = -90.0;
            globe.set_crs_from_epsg(4326);
            lsdtt::lsdtt_sample_points_input_options in;
            in.path = outlet_file;
            in.layer_name = sf["sample_points_layer_name"];
            in.id_columns = lsdtt::split_sample_column_list(sf["sample_points_id_columns"]);
            in.latitude_column = sf["sample_points_latitude_column"];
            in.longitude_column = sf["sample_points_longitude_column"];
            in.reported_area_column = sf["sample_points_reported_area_column"];
            outlets = lsdtt::read_sample_points(globe, in);
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: outlet_points_fname: " << e.what() << "\n";
            return 1;
        }
        if (!outlets.has_reported_area)
        {
            std::cerr << "FATAL: outlet_box_choice: reported_area needs the column '"
                      << sf["sample_points_reported_area_column"] << "' in " << outlet_file
                      << " (sample_points_reported_area_column); the columns are: "
                      << lsdtt::join_sample_layer_columns(outlets.columns) << "\n";
            return 1;
        }
        const std::size_t n_outlets = outlets.samples.size();
        if (n_outlets == 0)
        {
            std::cerr << "FATAL: no outlets in " << outlet_file << "\n";
            return 1;
        }

        lsdtt::lsdtt_fetch_options locate_options = options;
        locate_options.source = parsed_prefetch_source;
        if (!pp.parameter_supplied("prefetch_source"))
        {
            locate_options.source = lsdtt::lsdtt_dem_source::cop90_aws;
            pp.record_resolved_parameter("prefetch_source", "cop90_aws");
        }
        locate_options.use_source_overviews = true;

        std::cout << "--- DEMs fitted to the basins (outlet_box_choice: reported_area) ---\n"
                  << "Outlet file : " << outlet_file << "\n"
                  << "Outlets     : " << n_outlets << "\n"
                  << "Locate with : " << lsdtt::dem_source_name(locate_options.source) << ", "
                  << sizing.coarse_grid_spacing_m << " m above " << sizing.coarse_min_area_km2
                  << " km^2, else " << sizing.final_grid_spacing_m << " m\n"
                  << "Final DEMs  : " << lsdtt::dem_source_name(options.source) << ", "
                  << options.grid_spacing << " m\n\n";

        const auto one_line = [](std::string s) -> std::string
        {
            for (char& c : s)
            {
                if (c == ',') c = ';';
                if (c == '\n' || c == '\r') c = ' ';
            }
            return s;
        };
        const auto quoted = [](const std::string& s) -> std::string
        {
            if (s.find_first_of(",\"\n\r") == std::string::npos) return s;
            std::string q = "\"";
            for (const char c : s) q += (c == '"') ? std::string("\"\"") : std::string(1, c);
            return q + "\"";
        };

        std::ofstream extents;
        if (bf["write_fetch_extents_manifest"])
        {
            const std::string path = pp.make_output_path("_fetch_extents_manifest.csv");
            extents.open(path);
            if (!extents)
            {
                std::cerr << "FATAL: could not write fetch extents manifest: " << path << "\n";
                return 1;
            }
            extents << "stage,attempt,group_id,output_path,source_requested,source_used,"
                       "grid_spacing_m,west,south,east,north,area_km2,status,message\n"
                    << std::setprecision(10);
        }

        struct fetched_dem
        {
            lsdtt::lsdtt_fetch_options used;
            lsdtt::lsdtt_fetch_result result;
        };
        // A moved download link stops the run: every later fetch would fail too.
        std::string stale_link_message;
        // Fetches one box, notes it in the extents table and throws on failure.
        const auto fetch_box = [&](lsdtt::lsdtt_fetch_options o, const lsdtt::lsdtt_lonlat_box& box,
                                   const std::string& path, const std::string& stage, int attempt,
                                   int group_id, const std::string& note) -> fetched_dem
        {
            o.west = box.west; o.south = box.south; o.east = box.east; o.north = box.north;
            fetched_dem out;
            std::string message;
            const bool had_key = fetch_with_auth_fallback(o, path, stage, out.used, out.result, message);
            const bool ok = had_key && out.result.ok;
            if (extents.is_open())
                extents << stage << ',' << attempt << ',' << group_id << ',' << path << ','
                        << lsdtt::dem_source_name(o.source) << ','
                        << lsdtt::dem_source_name(out.used.source) << ',' << o.grid_spacing << ','
                        << box.west << ',' << box.south << ',' << box.east << ',' << box.north << ','
                        << lsdtt::approximate_bbox_area_km2(box.west, box.south, box.east, box.north)
                        << ',' << (ok ? "ok" : "failed") << ','
                        << one_line(ok ? note : note + ": " + message) << '\n';
            if (!ok)
            {
                if (out.result.link_stale) stale_link_message = message;
                throw std::runtime_error(had_key ? message : "credential resolution failed");
            }
            return out;
        };
        const auto load_dem = [](const std::string& path)
        {
            lsdtt::lsdtt_data_loader loader;
            loader.open_raster(path);
            return lsdtt::lsdtt_raster_cpu(loader);
        };

        // Step 1: the box of each basin.
        std::vector<lsdtt::lsdtt_sizing_outlet> points(n_outlets);
        std::vector<lsdtt::lsdtt_outlet_dem_size> sizes(n_outlets);
        std::vector<int> group_of(n_outlets, 0);
        std::vector<lsdtt::lsdtt_outlet_bounds_record> boxes(n_outlets);
        const std::string locate_path = pp.make_output_path("_locate_DEM.tif");
        for (std::size_t i = 0; i < n_outlets; ++i)
        {
            const lsdtt::lsdtt_basin_sample& smp = outlets.samples[i];
            points[i].longitude = smp.point.x;
            points[i].latitude = smp.point.y;
            points[i].coordinate_decimals = smp.coordinate_decimals;
            points[i].reported_area_km2 = smp.reported_area_m2 / 1.0e6;
            boxes[i].point_id = smp.input_row;
            boxes[i].longitude = smp.point.x;
            boxes[i].latitude = smp.point.y;
            if (smp.point.status != lsdtt::lsdtt_point_input_status::success)
            {
                sizes[i].status = "invalid_coordinate";
                sizes[i].detail = "the outlet has no usable longitude and latitude";
            }
            else
            {
                const std::string note = "outlet row " + std::to_string(smp.input_row);
                sizes[i] = lsdtt::size_dem_for_outlet(
                    points[i], sizing,
                    [&](const lsdtt::lsdtt_sizing_dem_request& q)
                    {
                        lsdtt::lsdtt_fetch_options o = locate_options;
                        o.grid_spacing = q.grid_spacing_m;
                        (void)fetch_box(o, q.box, locate_path, q.coarse ? "locate_coarse" : "locate",
                                        q.pass, -1, note);
                        return load_dem(locate_path);
                    });
                if (!stale_link_message.empty())
                {
                    std::cerr << "FATAL: " << stale_link_message << "\n";
                    return 1;
                }
            }
            const lsdtt::lsdtt_outlet_dem_size& z = sizes[i];
            boxes[i].status = z.usable() ? "ok" : z.status;
            boxes[i].west = z.box.west; boxes[i].south = z.box.south;
            boxes[i].east = z.box.east; boxes[i].north = z.box.north;
            std::cout << "Outlet row " << smp.input_row << ": " << z.status << ", " << z.n_dems
                      << " DEM(s)" << (z.detail.empty() ? "" : "; " + z.detail) << "\n";
        }
        {
            std::error_code ec;
            if (bf["discard_intermediate_rasters"]) std::filesystem::remove(locate_path, ec);
        }

        // Step 2: which basins share a DEM.
        lsdtt::lsdtt_dem_grouping_options grouping;
        grouping.max_final_dem_area_km2 = static_cast<double>(ff["max_final_dem_area_km2"]);
        grouping.max_basins_per_dem = ifs["max_basins_per_dem"];
        std::vector<lsdtt::lsdtt_dem_group> groups = lsdtt::group_basin_boxes(boxes, grouping);
        std::cout << "\nGroups      : " << groups.size() << "\n\n";

        const std::string groups_path = pp.make_output_path("_dem_groups.csv");
        std::ofstream groups_csv(groups_path);
        if (!groups_csv)
        {
            std::cerr << "FATAL: could not write group manifest: " << groups_path << "\n";
            return 1;
        }
        groups_csv << "group_id,output_path,source_requested,source_used,outlet_count,"
                      "west,south,east,north,area_km2,final_verify_passed,"
                      "final_verify_iters,edge_margin_px_min,nodata_margin_px_min,"
                      "status,message\n" << std::setprecision(10);

        // Step 3: one DEM per group, with every basin checked on it.
        int n_groups_ok = 0;
        for (lsdtt::lsdtt_dem_group& group : groups)
        {
            std::ostringstream suffix;
            suffix << "_group_" << std::setw(4) << std::setfill('0') << group.group_id << "_DEM.tif";
            const std::string path = pp.make_output_path(suffix.str());
            lsdtt::lsdtt_lonlat_box box{group.west, group.south, group.east, group.north};
            const bool verify = bf["verify_final_resolution_basins"];
            const int max_attempts = verify ? ifs["final_verify_max_iters"] : 1;
            fetched_dem fetched;
            std::string failure;
            int n_incomplete = 0, attempt = 1;
            for (;; ++attempt)
            {
                n_incomplete = 0;
                std::vector<lsdtt::lsdtt_outlet_basin_extent> found(group.record_indices.size());
                try
                {
                    fetched = fetch_box(options, box, path, "group_final", attempt, group.group_id,
                                        "group DEM");
                    if (lsdtt::trim_outer_nodata_ring(path, &fetched.result.n_cols, &fetched.result.n_rows))
                        std::cout << "Group " << group.group_id
                                  << ": the outermost ring of pixels held the only nodata and was trimmed.\n";
                    if (verify)
                    {
                        const lsdtt::lsdtt_outlet_basin_dem dem(load_dem(path), box);
                        for (std::size_t k = 0; k < found.size(); ++k)
                            found[k] = dem.measure(points[group.record_indices[k]], final_check);
                    }
                }
                catch (const std::exception& e)
                {
                    failure = e.what();
                    break;
                }
                if (!verify) break;
                bool widened = false;
                for (std::size_t k = 0; k < found.size(); ++k)
                {
                    const std::size_t i = group.record_indices[k];
                    sizes[i].basin = found[k];
                    sizes[i].status = found[k].status;
                    sizes[i].detail = found[k].detail;
                    if (!found[k].reaches_a_side()) continue;
                    ++n_incomplete;
                    if (attempt < max_attempts)
                        widened = lsdtt::widen_reached_sides(
                                      box, found[k], points[i].longitude, points[i].latitude,
                                      static_cast<double>(ff["final_verify_expand_factor"])) || widened;
                }
                if (!widened) break;
                std::cout << "Group " << group.group_id << ": " << n_incomplete
                          << " basin(s) reach the side of the DEM; fetching a wider one.\n";
            }
            if (!stale_link_message.empty())
            {
                std::cerr << "FATAL: " << stale_link_message << "\n";
                return 1;
            }
            for (const std::size_t i : group.record_indices)
            {
                group_of[i] = group.group_id;
                if (failure.empty()) continue;
                sizes[i].status = "fetch_failed";
                sizes[i].detail = failure;
            }
            const bool ok = failure.empty();
            n_groups_ok += ok ? 1 : 0;
            groups_csv << group.group_id << ',' << path << ',' << lsdtt::dem_source_name(options.source)
                       << ',' << lsdtt::dem_source_name(ok ? fetched.used.source : options.source) << ','
                       << group.record_indices.size() << ',' << box.west << ',' << box.south << ','
                       << box.east << ',' << box.north << ','
                       << lsdtt::approximate_bbox_area_km2(box.west, box.south, box.east, box.north) << ','
                       << (ok && verify && n_incomplete == 0 ? 1 : 0) << ',' << (verify ? attempt : 0)
                       << ",-1,-1," << (ok ? "ok" : "failed") << ','
                       << one_line(!ok ? failure
                                       : n_incomplete > 0
                                             ? std::to_string(n_incomplete) + " incomplete basin(s)"
                                             : std::string()) << '\n';
            if (ok)
            {
                print_fetch_success(fetched.used, fetched.result);
                lsdtt::lsdtt_run_record::add_output(path);
            }
            else
            {
                std::cerr << "WARNING: group " << group.group_id << " could not be fetched: "
                          << failure << "\n";
            }
        }

        // One row per outlet, whatever became of it.
        const std::string sizes_path = pp.make_output_path("_outlet_dem_sizes.csv");
        std::ofstream table(sizes_path);
        if (!table)
        {
            std::cerr << "FATAL: could not write " << sizes_path << "\n";
            return 1;
        }
        const auto number = [](double v) -> std::string
        {
            if (!std::isfinite(v)) return "";
            std::ostringstream text;
            text << std::setprecision(10) << v;
            return text.str();
        };
        table << "input_row";
        for (const std::string& c : outlets.id_columns) table << ',' << quoted(c);
        table << ",longitude,latitude,reported_area_km2,status,status_detail,group_id,"
                 "dem_area_km2,area_ratio,snapped_longitude,snapped_latitude,snap_distance_m,"
                 "n_locate_dems,located_grid_spacing_m,first_west,first_south,first_east,first_north,"
                 "west,south,east,north\n";
        std::map<std::string, int> counts;
        for (std::size_t i = 0; i < n_outlets; ++i)
        {
            const lsdtt::lsdtt_basin_sample& smp = outlets.samples[i];
            const lsdtt::lsdtt_outlet_dem_size& z = sizes[i];
            ++counts[z.status];
            table << smp.input_row;
            for (const std::string& v : smp.id_values) table << ',' << quoted(v);
            table << ',' << number(points[i].longitude) << ',' << number(points[i].latitude) << ','
                  << number(points[i].reported_area_km2) << ',' << z.status << ',' << quoted(one_line(z.detail))
                  << ',' << (group_of[i] > 0 ? std::to_string(group_of[i]) : std::string()) << ','
                  << number(z.basin.dem_area_km2) << ',' << number(z.basin.area_ratio) << ','
                  << number(z.basin.snapped_longitude) << ',' << number(z.basin.snapped_latitude) << ','
                  << number(z.basin.snap_distance_m) << ',' << z.n_dems << ','
                  << number(z.located_grid_spacing_m);
            const bool has_box = group_of[i] > 0;
            const double edges[8] = {z.first_box.west, z.first_box.south, z.first_box.east, z.first_box.north,
                                     z.box.west, z.box.south, z.box.east, z.box.north};
            for (int k = 0; k < 8; ++k)
                table << ',' << ((k < 4 ? z.n_dems > 0 : has_box) ? number(edges[k]) : std::string());
            table << '\n';
        }
        std::cout << "--- Outlets ---\n";
        for (const auto& c : counts) std::cout << c.first << ": " << c.second << "\n";
        std::cout << "Wrote: " << sizes_path << "\n" << "Wrote: " << groups_path << "\n\n";
        lsdtt::lsdtt_run_record::add_output(sizes_path);
        lsdtt::lsdtt_run_record::add_output(groups_path);
        if (n_groups_ok == 0)
        {
            std::cerr << "FATAL: no DEM was fetched for any outlet (see " << sizes_path << ").\n";
            return 1;
        }
    }
    else if (bounds_mode == "outlets")
    {
        if (!have_outlet_discovery)
        {
            std::cerr << "FATAL: internal error: outlet discovery result missing.\n";
            return 1;
        }

        if (options.size_px > 0)
        {
            std::cerr << "WARNING: size_pixels is ignored in bounds_mode=outlets; "
                      << "using basin-derived fetch extents instead.\n";
            options.size_px = 0;
        }

        bool coarse_prefetch_ok = false;
        const std::string nested_stop_level = to_lower_copy(sf["basin_nested_stop_level"]);
        const bool nested_enabled = bf["basin_nested_enable"];
        const bool run_90m_stage = nested_enabled &&
                                   (nested_stop_level == "90m" || nested_stop_level == "30m");
        const bool stop_after_90m = nested_enabled && (nested_stop_level == "90m");

        std::ofstream fetch_extents_manifest;
        const bool write_fetch_extents_manifest = bf["write_fetch_extents_manifest"];
        std::string fetch_extents_manifest_path;
        if (write_fetch_extents_manifest)
        {
            fetch_extents_manifest_path = pp.make_output_path("_fetch_extents_manifest.csv");
            fetch_extents_manifest.open(fetch_extents_manifest_path);
            if (!fetch_extents_manifest)
            {
                std::cerr << "FATAL: could not write fetch extents manifest: "
                          << fetch_extents_manifest_path << "\n";
                return 1;
            }
            fetch_extents_manifest
                << "stage,attempt,group_id,output_path,source_requested,source_used,"
                   "grid_spacing_m,west,south,east,north,area_km2,status,message\n";
        }

        auto append_fetch_extent_row =
            [&](const std::string& stage,
                int attempt,
                int group_id,
                const std::string& output_path,
                const lsdtt::lsdtt_fetch_options& requested_opts,
                const lsdtt::lsdtt_fetch_options& used_opts,
                const std::string& status,
                const std::string& message)
        {
            if (!write_fetch_extents_manifest) return;
            fetch_extents_manifest
                << stage << ','
                << attempt << ','
                << group_id << ','
                << output_path << ','
                << lsdtt::dem_source_name(requested_opts.source) << ','
                << lsdtt::dem_source_name(used_opts.source) << ','
                << used_opts.grid_spacing << ','
                << used_opts.west << ',' << used_opts.south << ','
                << used_opts.east << ',' << used_opts.north << ','
                << lsdtt::approximate_bbox_area_km2(
                       used_opts.west, used_opts.south,
                       used_opts.east, used_opts.north)
                << ','
                << status << ','
                << sanitize_csv_field(message) << '\n';
        };

        if (nested_enabled && have_outlet_prefetch_plan)
        {
            lsdtt::lsdtt_fetch_options coarse_options = options;
            coarse_options.source = outlet_prefetch_source_selected;
            coarse_options.grid_spacing = static_cast<double>(ff["prefetch_grid_spacing"]);
            coarse_options.size_px = 0;
            coarse_options.west = outlet_discovery_result.merged_west;
            coarse_options.south = outlet_discovery_result.merged_south;
            coarse_options.east = outlet_discovery_result.merged_east;
            coarse_options.north = outlet_discovery_result.merged_north;
            if (coarse_options.source == lsdtt::lsdtt_dem_source::opentopography)
            {
                coarse_options.ot_dem_type = sf["coarse_prefetch_demtype"];
            }

            const std::string coarse_out_path = pp.make_output_path("_coarse_prefetch_DEM.tif");

            std::cout << "--- Coarse prefetch fetch (Step 4) ---\n"
                      << "Requested source : "
                      << lsdtt::dem_source_name(outlet_prefetch_source_requested) << "\n"
                      << "Selected source  : "
                      << lsdtt::dem_source_name(coarse_options.source) << "\n"
                      << "Bounding box     : " << coarse_options.west << ", "
                      << coarse_options.south << " to "
                      << coarse_options.east << ", "
                      << coarse_options.north << "\n"
                      << "Grid spacing (m) : " << coarse_options.grid_spacing << "\n"
                      << "Writing          : " << coarse_out_path << "\n\n";

            lsdtt::lsdtt_fetch_options coarse_used_options;
            lsdtt::lsdtt_fetch_result coarse_result;
            std::string coarse_safe_message;
            if (fetch_with_auth_fallback(coarse_options,
                                         coarse_out_path,
                                         "coarse_prefetch",
                                         coarse_used_options,
                                         coarse_result,
                                         coarse_safe_message))
            {
                if (coarse_result.ok)
                {
                    coarse_prefetch_ok = true;
                    append_fetch_extent_row("coarse_prefetch",
                                            1,
                                            -1,
                                            coarse_out_path,
                                            coarse_options,
                                            coarse_used_options,
                                            "ok",
                                            coarse_safe_message);
                    print_fetch_success(coarse_used_options, coarse_result);

                    if (nested_stop_level != "coarse" &&
                        bf["discard_intermediate_rasters"])
                    {
                        std::error_code ec;
                        if (std::filesystem::remove(coarse_out_path, ec))
                        {
                            std::cout << "Discarded intermediate coarse raster: "
                                      << coarse_out_path << "\n\n";
                        }
                        else if (ec)
                        {
                            std::cerr << "WARNING: could not remove intermediate coarse raster '"
                                      << coarse_out_path << "': " << ec.message() << "\n";
                        }
                    }
                }
                else
                {
                    append_fetch_extent_row("coarse_prefetch",
                                            1,
                                            -1,
                                            coarse_out_path,
                                            coarse_options,
                                            coarse_used_options,
                                            "failed",
                                            coarse_safe_message);
                    std::cerr << "WARNING: coarse prefetch fetch failed: "
                              << coarse_safe_message << "\n"
                              << "         Continuing with radius-derived outlet bounds.\n\n";
                }
            }
            else
            {
                append_fetch_extent_row("coarse_prefetch",
                                        1,
                                        -1,
                                        coarse_out_path,
                                        coarse_options,
                                        coarse_options,
                                        "failed",
                                        "credential resolution failed");
                std::cerr << "WARNING: coarse prefetch credential resolution failed; "
                          << "continuing with radius-derived outlet bounds.\n\n";
            }

            if (nested_stop_level == "coarse" && coarse_prefetch_ok)
            {
                std::cout << "Stop level 'coarse' reached; skipping 90 m / 30 m stages.\n";
                pp.print_help(
                    help_map,
                    pp.get_write_fname() + "_README",
                    k_status,
                    k_citation
                );
                pp.print_parameters();
                return run_record.succeed();
            }
        }

        lsdtt::lsdtt_dem_grouping_options grouping_options;
        grouping_options.auto_split_disconnected_basins =
            bf["auto_split_disconnected_basins"];
        grouping_options.split_cluster_gap_km =
            static_cast<double>(ff["split_cluster_gap_km"]);
        grouping_options.max_final_dem_area_km2 =
            static_cast<double>(ff["max_final_dem_area_km2"]);
        grouping_options.split_overlap_km =
            static_cast<double>(ff["split_overlap_km"]);
        grouping_options.max_basins_per_dem = ifs["max_basins_per_dem"];

        const std::vector<lsdtt::lsdtt_dem_group> groups =
            lsdtt::group_outlet_bounds(outlet_discovery_result.records,
                                       grouping_options);
        if (groups.empty())
        {
            std::cerr << "FATAL: outlet grouping produced no valid DEM groups.\n";
            return 1;
        }

        const std::string manifest_path = pp.make_output_path("_dem_groups.csv");
        std::ofstream manifest(manifest_path);
        if (!manifest)
        {
            std::cerr << "FATAL: could not write group manifest: "
                      << manifest_path << "\n";
            return 1;
        }
        manifest << "group_id,output_path,source_requested,source_used,outlet_count,"
                    "west,south,east,north,area_km2,final_verify_passed,"
                    "final_verify_iters,edge_margin_px_min,nodata_margin_px_min,"
                    "status,message\n";

        std::cout << "--- DEM grouping (E3) ---\n"
                  << "Groups      : " << groups.size() << "\n"
                  << "Manifest CSV: " << manifest_path << "\n";
        if (write_fetch_extents_manifest)
        {
            std::cout << "Fetch extents: " << fetch_extents_manifest_path << "\n";
        }
        std::cout << "\n";

        if (nested_enabled)
        {
            std::cout << "--- Nested refinement controller (Step 5) ---\n"
                      << "Stop level      : " << nested_stop_level << "\n"
                      << "Run 90 m stage  : " << (run_90m_stage ? "yes" : "no") << "\n"
                      << "Run final stage : " << (stop_after_90m ? "no" : "yes") << "\n\n";
        }

        for (const lsdtt::lsdtt_dem_group& group : groups)
        {
            std::ostringstream suffix;
            suffix << "_group_" << std::setw(4) << std::setfill('0')
                   << group.group_id << "_DEM.tif";
            const std::string group_out_path = pp.make_output_path(suffix.str());

            std::ostringstream stage90_suffix;
            stage90_suffix << "_group_" << std::setw(4) << std::setfill('0')
                           << group.group_id << "_90m_DEM.tif";
            const std::string group_90m_out_path = pp.make_output_path(stage90_suffix.str());

            std::ostringstream outlines_suffix;
            outlines_suffix << "_group_" << std::setw(4) << std::setfill('0')
                            << group.group_id << "_basin_outlines.fgb";
            const std::string group_outlines_path = pp.make_output_path(outlines_suffix.str());

            lsdtt::lsdtt_fetch_options group_options = options;
            group_options.west = group.west;
            group_options.south = group.south;
            group_options.east = group.east;
            group_options.north = group.north;
            const bool allow_tight_refetch =
                bf["tight_basin_bbox_refetch"] && (group_options.size_px <= 0);

            const bool do_verify = bf["verify_final_resolution_basins"];
            const int edge_buffer_px = ifs["final_basin_edge_buffer_pixels"];
            const int nodata_buffer_px = ifs["final_basin_nodata_buffer_pixels"];
            const double verify_expand_factor = static_cast<double>(ff["final_verify_expand_factor"]);
            const int verify_max_iters = ifs["final_verify_max_iters"];

            if (run_90m_stage)
            {
                lsdtt::lsdtt_fetch_options stage90_options = group_options;
                stage90_options.grid_spacing = 90.0;

                const std::string stage90_path = stop_after_90m
                    ? group_out_path
                    : group_90m_out_path;

                std::cout << "--- Fetching group " << group.group_id
                          << " (90 m stage) ---\n"
                          << "Source      : " << lsdtt::dem_source_name(stage90_options.source) << "\n"
                          << "Bounding box: " << stage90_options.west << ", " << stage90_options.south
                          << " to " << stage90_options.east << ", " << stage90_options.north << "\n"
                          << "Writing     : " << stage90_path << "\n\n";

                lsdtt::lsdtt_fetch_options stage90_used_options;
                lsdtt::lsdtt_fetch_result stage90_result;
                std::string stage90_safe_message;
                if (!fetch_with_auth_fallback(stage90_options,
                                              stage90_path,
                                              "stage90_fetch",
                                              stage90_used_options,
                                              stage90_result,
                                              stage90_safe_message))
                {
                    append_fetch_extent_row("group_90m",
                                            1,
                                            group.group_id,
                                            stage90_path,
                                            stage90_options,
                                            stage90_options,
                                            "failed",
                                            "credential resolution failed");
                    manifest << group.group_id << ','
                             << stage90_path << ','
                             << lsdtt::dem_source_name(stage90_options.source) << ','
                             << lsdtt::dem_source_name(stage90_options.source) << ','
                             << group.record_indices.size() << ','
                             << stage90_options.west << ',' << stage90_options.south << ','
                             << stage90_options.east << ',' << stage90_options.north << ','
                             << lsdtt::approximate_bbox_area_km2(
                                    stage90_options.west, stage90_options.south,
                                    stage90_options.east, stage90_options.north)
                             << ",0,0,-1,-1,failed,credential resolution failed at 90m stage\n";
                    return 1;
                }
                if (stage90_result.link_stale)
                {
                    const std::string summary = stale_link_summary(stage90_result);
                    append_fetch_extent_row("group_90m",
                                            1,
                                            group.group_id,
                                            stage90_path,
                                            stage90_options,
                                            stage90_used_options,
                                            "failed",
                                            summary);
                    manifest << group.group_id << ','
                             << stage90_path << ','
                             << lsdtt::dem_source_name(stage90_options.source) << ','
                             << lsdtt::dem_source_name(stage90_used_options.source) << ','
                             << group.record_indices.size() << ','
                             << stage90_options.west << ',' << stage90_options.south << ','
                             << stage90_options.east << ',' << stage90_options.north << ','
                             << lsdtt::approximate_bbox_area_km2(
                                    stage90_options.west, stage90_options.south,
                                    stage90_options.east, stage90_options.north)
                             << ",0,0,-1,-1,failed," << summary << '\n';
                    std::cerr << "FATAL: " << stage90_safe_message << "\n";
                    return 1;
                }
                if (stage90_result.skipped)
                {
                    append_fetch_extent_row("group_90m",
                                            1,
                                            group.group_id,
                                            stage90_path,
                                            stage90_options,
                                            stage90_used_options,
                                            "failed",
                                            stage90_safe_message);
                    manifest << group.group_id << ','
                             << stage90_path << ','
                             << lsdtt::dem_source_name(stage90_options.source) << ','
                             << lsdtt::dem_source_name(stage90_used_options.source) << ','
                             << group.record_indices.size() << ','
                             << stage90_options.west << ',' << stage90_options.south << ','
                             << stage90_options.east << ',' << stage90_options.north << ','
                             << lsdtt::approximate_bbox_area_km2(
                                    stage90_options.west, stage90_options.south,
                                    stage90_options.east, stage90_options.north)
                             << ",0,0,-1,-1,failed," << stage90_safe_message << '\n';
                    std::cerr << "COULD NOT FETCH (90 m stage): " << stage90_safe_message << "\n";
                    return 1;
                }
                if (!stage90_result.ok)
                {
                    append_fetch_extent_row("group_90m",
                                            1,
                                            group.group_id,
                                            stage90_path,
                                            stage90_options,
                                            stage90_used_options,
                                            "failed",
                                            stage90_safe_message);
                    manifest << group.group_id << ','
                             << stage90_path << ','
                             << lsdtt::dem_source_name(stage90_options.source) << ','
                             << lsdtt::dem_source_name(stage90_used_options.source) << ','
                             << group.record_indices.size() << ','
                             << stage90_options.west << ',' << stage90_options.south << ','
                             << stage90_options.east << ',' << stage90_options.north << ','
                             << lsdtt::approximate_bbox_area_km2(
                                    stage90_options.west, stage90_options.south,
                                    stage90_options.east, stage90_options.north)
                             << ",0,0,-1,-1,failed," << stage90_safe_message << '\n';
                    std::cerr << "FATAL: " << stage90_safe_message << "\n";
                    return 1;
                }

                append_fetch_extent_row("group_90m",
                                        1,
                                        group.group_id,
                                        stage90_path,
                                        stage90_options,
                                        stage90_used_options,
                                        "ok",
                                        "90m fetch complete");

                print_fetch_success(stage90_used_options, stage90_result);

                if (allow_tight_refetch)
                {
                    const group_verify_result stage90_characterization =
                        verify_group_dem(stage90_path,
                                         group,
                                         edge_buffer_px,
                                         nodata_buffer_px);
                    if (stage90_characterization.tight_bbox_valid)
                    {
                        group_options.west = stage90_characterization.tight_west;
                        group_options.south = stage90_characterization.tight_south;
                        group_options.east = stage90_characterization.tight_east;
                        group_options.north = stage90_characterization.tight_north;
                        std::cout << "Tight basin bounds from 90 m stage: "
                                  << group_options.west << ", " << group_options.south
                                  << " to " << group_options.east << ", "
                                  << group_options.north << "\n\n";
                    }
                    else
                    {
                        std::cerr << "WARNING: could not derive tight basin bounds from 90 m stage for group "
                                  << group.group_id << "; using group bbox. "
                                  << stage90_characterization.message << "\n";
                    }
                }

                if (stop_after_90m)
                {
                    if (bf["write_basin_outlines_fgb"])
                    {
                        std::string outlines_error;
                        if (write_group_basin_outlines_fgb(stage90_path,
                                                           group,
                                                           group_outlines_path,
                                                           "90m",
                                                           outlines_error))
                        {
                            std::cout << "Wrote basin outlines: "
                                      << group_outlines_path << "\n";
                        }
                        else
                        {
                            std::cerr << "WARNING: could not write basin outlines for group "
                                      << group.group_id << " at 90m stage: "
                                      << outlines_error << "\n";
                        }
                    }

                    manifest << group.group_id << ','
                             << group_out_path << ','
                             << lsdtt::dem_source_name(options.source) << ','
                             << lsdtt::dem_source_name(stage90_used_options.source) << ','
                             << group.record_indices.size() << ','
                             << stage90_options.west << ',' << stage90_options.south << ','
                             << stage90_options.east << ',' << stage90_options.north << ','
                             << lsdtt::approximate_bbox_area_km2(
                                    stage90_options.west, stage90_options.south,
                                    stage90_options.east, stage90_options.north)
                             << ",1,1,-1,-1,ok,stopped at 90m stage\n";
                    continue;
                }
            }

            int verify_iters = 0;
            group_verify_result verify_result;
            bool fetch_success = false;
            bool tight_refetch_done = false;
            std::string safe_message;
            lsdtt::lsdtt_fetch_options used_options;
            lsdtt::lsdtt_fetch_result result;
            const bool request_tight_refetch = allow_tight_refetch;
            const int max_attempts = std::max((do_verify ? verify_max_iters : 1),
                                              request_tight_refetch ? 2 : 1);

            for (int attempt = 1; attempt <= max_attempts; ++attempt)
            {
                std::cout << "--- Fetching group " << group.group_id
                          << " (attempt " << attempt << ") ---\n"
                          << "Source      : " << lsdtt::dem_source_name(group_options.source) << "\n"
                          << "Bounding box: " << group_options.west << ", " << group_options.south
                          << " to " << group_options.east << ", " << group_options.north << "\n"
                          << "Writing     : " << group_out_path << "\n\n";

                if (!fetch_with_auth_fallback(group_options,
                                              group_out_path,
                                              "final_fetch",
                                              used_options,
                                              result,
                                              safe_message))
                {
                    append_fetch_extent_row("group_final",
                                            attempt,
                                            group.group_id,
                                            group_out_path,
                                            group_options,
                                            group_options,
                                            "failed",
                                            "credential resolution failed");
                    manifest << group.group_id << ','
                             << group_out_path << ','
                             << lsdtt::dem_source_name(group_options.source) << ','
                             << lsdtt::dem_source_name(group_options.source) << ','
                             << group.record_indices.size() << ','
                             << group_options.west << ',' << group_options.south << ','
                             << group_options.east << ',' << group_options.north << ','
                             << lsdtt::approximate_bbox_area_km2(
                                    group_options.west, group_options.south,
                                    group_options.east, group_options.north)
                             << ",0," << verify_iters << ",-1,-1,failed,credential resolution failed\n";
                    return 1;
                }

                if (result.link_stale)
                {
                    const std::string summary = stale_link_summary(result);
                    append_fetch_extent_row("group_final",
                                            attempt,
                                            group.group_id,
                                            group_out_path,
                                            group_options,
                                            used_options,
                                            "failed",
                                            summary);
                    manifest << group.group_id << ','
                             << group_out_path << ','
                             << lsdtt::dem_source_name(group_options.source) << ','
                             << lsdtt::dem_source_name(used_options.source) << ','
                             << group.record_indices.size() << ','
                             << group_options.west << ',' << group_options.south << ','
                             << group_options.east << ',' << group_options.north << ','
                             << lsdtt::approximate_bbox_area_km2(
                                    group_options.west, group_options.south,
                                    group_options.east, group_options.north)
                             << ",0," << verify_iters << ",-1,-1,failed," << summary << '\n';
                    std::cerr << "FATAL: " << safe_message << "\n";
                    return 1;
                }
                if (result.skipped)
                {
                    append_fetch_extent_row("group_final",
                                            attempt,
                                            group.group_id,
                                            group_out_path,
                                            group_options,
                                            used_options,
                                            "failed",
                                            safe_message);
                    manifest << group.group_id << ','
                             << group_out_path << ','
                             << lsdtt::dem_source_name(group_options.source) << ','
                             << lsdtt::dem_source_name(used_options.source) << ','
                             << group.record_indices.size() << ','
                             << group_options.west << ',' << group_options.south << ','
                             << group_options.east << ',' << group_options.north << ','
                             << lsdtt::approximate_bbox_area_km2(
                                    group_options.west, group_options.south,
                                    group_options.east, group_options.north)
                             << ",0," << verify_iters << ",-1,-1,failed," << safe_message << '\n';

                    std::cerr << "COULD NOT FETCH: " << safe_message << "\n\n"
                              << "This usually means no network connection, a firewall or "
                              << "proxy blocking\nHTTPS to the data host, or a bounding box "
                              << "outside the source's coverage.\n";
                    return 1;
                }
                if (!result.ok)
                {
                    append_fetch_extent_row("group_final",
                                            attempt,
                                            group.group_id,
                                            group_out_path,
                                            group_options,
                                            used_options,
                                            "failed",
                                            safe_message);
                    manifest << group.group_id << ','
                             << group_out_path << ','
                             << lsdtt::dem_source_name(group_options.source) << ','
                             << lsdtt::dem_source_name(used_options.source) << ','
                             << group.record_indices.size() << ','
                             << group_options.west << ',' << group_options.south << ','
                             << group_options.east << ',' << group_options.north << ','
                             << lsdtt::approximate_bbox_area_km2(
                                    group_options.west, group_options.south,
                                    group_options.east, group_options.north)
                             << ",0," << verify_iters << ",-1,-1,failed," << safe_message << '\n';

                    std::cerr << "FATAL: " << safe_message << "\n";
                    return 1;
                }

                fetch_success = true;
                verify_iters = attempt;
                append_fetch_extent_row("group_final",
                                        attempt,
                                        group.group_id,
                                        group_out_path,
                                        group_options,
                                        used_options,
                                        "ok",
                                        "final-stage fetch complete");

                verify_result = verify_group_dem(group_out_path,
                                                 group,
                                                 edge_buffer_px,
                                                 nodata_buffer_px);

                if (!do_verify)
                {
                    verify_result.ok = true;
                    verify_result.message = "verification disabled";
                }

                if (request_tight_refetch &&
                    verify_result.tight_bbox_valid &&
                    !tight_refetch_done)
                {
                    const double current_area = lsdtt::approximate_bbox_area_km2(
                        group_options.west, group_options.south,
                        group_options.east, group_options.north);
                    const double tight_area = lsdtt::approximate_bbox_area_km2(
                        verify_result.tight_west, verify_result.tight_south,
                        verify_result.tight_east, verify_result.tight_north);
                    if (tight_area < current_area * 0.98)
                    {
                        std::cout << "Refetching group " << group.group_id
                                  << " with tight basin bounds ("
                                  << current_area << " -> " << tight_area
                                  << " km^2).\n";
                        group_options.west = verify_result.tight_west;
                        group_options.south = verify_result.tight_south;
                        group_options.east = verify_result.tight_east;
                        group_options.north = verify_result.tight_north;
                        tight_refetch_done = true;
                        continue;
                    }
                }

                if (verify_result.ok)
                {
                    break;
                }

                if (do_verify && attempt < max_attempts)
                {
                    std::cerr << "WARNING: group " << group.group_id
                              << " verification failed (" << verify_result.message
                              << "), expanding bounds and retrying.\n";
                    expand_bbox_for_retry(verify_expand_factor,
                                          group_options.west,
                                          group_options.south,
                                          group_options.east,
                                          group_options.north);
                }
            }

            if (!fetch_success || !verify_result.ok)
            {
                manifest << group.group_id << ','
                         << group_out_path << ','
                         << lsdtt::dem_source_name(options.source) << ','
                         << lsdtt::dem_source_name(used_options.source) << ','
                         << group.record_indices.size() << ','
                         << group_options.west << ',' << group_options.south << ','
                         << group_options.east << ',' << group_options.north << ','
                         << lsdtt::approximate_bbox_area_km2(
                                group_options.west, group_options.south,
                                group_options.east, group_options.north)
                         << ",0," << verify_iters << ','
                         << verify_result.min_edge_margin_px << ','
                         << verify_result.min_nodata_margin_px << ','
                         << "failed," << verify_result.message << '\n';

                std::cerr << "FATAL: group " << group.group_id
                          << " failed final-resolution verification after "
                          << verify_iters << " attempt(s): "
                          << verify_result.message << "\n";
                return 1;
            }

            manifest << group.group_id << ','
                     << group_out_path << ','
                     << lsdtt::dem_source_name(options.source) << ','
                     << lsdtt::dem_source_name(used_options.source) << ','
                     << group.record_indices.size() << ','
                     << group_options.west << ',' << group_options.south << ','
                     << group_options.east << ',' << group_options.north << ','
                     << lsdtt::approximate_bbox_area_km2(
                            group_options.west, group_options.south,
                            group_options.east, group_options.north)
                     << ",1," << verify_iters << ','
                     << verify_result.min_edge_margin_px << ','
                     << verify_result.min_nodata_margin_px << ','
                     << "ok," << verify_result.message << '\n';

            print_fetch_success(used_options, result);

            if (bf["write_basin_outlines_fgb"])
            {
                std::string outlines_error;
                if (write_group_basin_outlines_fgb(group_out_path,
                                                   group,
                                                   group_outlines_path,
                                                   "final",
                                                   outlines_error))
                {
                    std::cout << "Wrote basin outlines: "
                              << group_outlines_path << "\n";
                }
                else
                {
                    std::cerr << "WARNING: could not write basin outlines for group "
                              << group.group_id << " at final stage: "
                              << outlines_error << "\n";
                }
            }

            if (nested_enabled && run_90m_stage && bf["discard_intermediate_rasters"])
            {
                std::error_code ec;
                if (std::filesystem::remove(group_90m_out_path, ec))
                {
                    std::cout << "Discarded intermediate 90 m raster: "
                              << group_90m_out_path << "\n";
                }
                else if (ec)
                {
                    std::cerr << "WARNING: could not remove intermediate 90 m raster '"
                              << group_90m_out_path << "': " << ec.message() << "\n";
                }
            }
        }
    }
    else
    {
        const std::string out_path =
            pp.make_output_path(rotate_after_fetch ? "_oblique_DEM.tif" : "_DEM.tif");

        std::cout << "--- Fetching ---\n";
        std::cout << "Source      : " << lsdtt::dem_source_name(options.source) << "\n";
        std::cout << "Bounding box: " << options.west  << ", " << options.south
                  << " to "           << options.east  << ", " << options.north << "\n";
        if (rotate_after_fetch)
            std::cout << "Frame file  : " << options.frame_file_path << "\n";
        std::cout << "Writing     : " << out_path << "\n\n";

        lsdtt::lsdtt_fetch_options used_options;
        lsdtt::lsdtt_fetch_result result;
        std::string safe_message;
        if (!fetch_with_auth_fallback(options,
                                      out_path,
                                      "final_fetch",
                                      used_options,
                                      result,
                                      safe_message))
        {
            return 1;
        }

        if (result.link_stale)
        {
            std::cerr << "FATAL: " << safe_message << "\n";
            return 1;
        }
        if (result.skipped)
        {
            std::cerr << "COULD NOT FETCH: " << safe_message << "\n\n"
                      << "This usually means no network connection, a firewall or "
                      << "proxy blocking\nHTTPS to the data host, or a bounding box "
                      << "outside the source's coverage.\n";
            return 1;
        }
        if (!result.ok)
        {
            std::cerr << "FATAL: " << safe_message << "\n";
            return 1;
        }

        print_fetch_success(used_options, result);

        if (run_fetched_nodata_fill && !run_void_fill(used_options, out_path)) return 1;
    }

    // -------------------------------------------------------------------------
    // Write help/parameter echo and exit
    // -------------------------------------------------------------------------
    pp.print_help(
        help_map,
        pp.get_write_fname() + "_README",
        k_status,
        k_citation
    );
    pp.print_parameters();

    return run_record.succeed();
}
