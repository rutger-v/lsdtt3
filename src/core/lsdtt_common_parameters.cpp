// lsdtt_common_parameters.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Shared parameter-group declarations. See the header for why this file
// exists, the prefix rule, the overwrite policy and the provenance of every
// name and default declared here.

#include "lsdtt_common_parameters.hpp"
#include "lsdtt_param_parser.hpp"

#include <algorithm>
#include <cmath>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace lsdtt
{

namespace
{

// The page that compares the snapping methods and explains the sample
// statuses and basin completeness (docs/design_and_algorithms).
std::string points_to_basins_url()
{
    return lsdtt3_documentation_url() + "design_and_algorithms/points_to_basins.html";
}

// Group label for the help entry. Prefixed groups get their own section so a
// CLI declaring the same group twice does not collapse into one heading.
std::string prefixed_group_label(const std::string& prefix,
                                 const std::string& group)
{
    if (prefix.empty())
    {
        return group;
    }
    std::string bare = prefix;
    while (!bare.empty() && bare.back() == '_')
    {
        bare.pop_back();
    }
    if (bare.empty())
    {
        return group;
    }
    return group + " (" + bare + ")";
}

// Shortest text that reads back to the same float, for the default column of
// a help entry ("0.05", not "0.050000").
std::string round_trip_text(float value)
{
    for (int precision = 1; precision <= 9; ++precision)
    {
        std::ostringstream os;
        os.imbue(std::locale::classic());
        os.precision(precision);
        os << value;
        std::istringstream is(os.str());
        is.imbue(std::locale::classic());
        float back = 0.0f;
        is >> back;
        if (back == value) return os.str();
    }
    std::ostringstream os;
    os.imbue(std::locale::classic());
    os.precision(9);
    os << value;
    return os.str();
}

} // namespace

// -----------------------------------------------------------------------------
std::string prefixed_parameter_key(const std::string& prefix,
                                   const std::string& key)
{
    if (prefix.empty())
    {
        return key;
    }
    if (prefix.back() == '_')
    {
        return prefix + key;
    }
    return prefix + "_" + key;
}

// -----------------------------------------------------------------------------
// Flow routing core
// -----------------------------------------------------------------------------
void declare_routing_core_parameters(
    std::map<std::string, int>&         int_default_map,
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Flow routing");
    const std::string k_boundary_conditions =
        prefixed_parameter_key(prefix, "boundary_conditions");
    string_default_map[k_boundary_conditions] = "oooo";
    help_map[k_boundary_conditions] = {"string", "oooo",
        "Boundary conditions for flow routing.",
        "Four-character string for north, east, south, west. "
        "o = open, n = no-flux, p = periodic, b = forced outlet.",
        group, "param", ""};

    const std::string k_n_threads = prefixed_parameter_key(prefix, "n_threads");
    int_default_map[k_n_threads] = 0;
    help_map[k_n_threads] = {"int", "0",
        "Number of OpenMP threads.",
        "0 = use all available hardware threads. A positive value is honoured "
        "verbatim and OVERRIDES OMP_NUM_THREADS, so setting 1 here runs serial "
        "on any machine.",
        group, "io", ""};
}

// -----------------------------------------------------------------------------
// Mandatory-fill assertion
// -----------------------------------------------------------------------------
void declare_raster_is_filled_parameter(
    std::map<std::string, bool>& bool_default_map,
    lsdtt_help_registry&         help_map,
    const std::string&           prefix)
{
    const std::string group = prefixed_group_label(prefix, "Pit filling");
    const std::string key = prefixed_parameter_key(prefix, "raster_is_filled");
    bool_default_map[key] = false;
    help_map[key] = {"bool", "false",
        "Assert that the input raster has ALREADY been pit-filled.",
        "ASKS: has the input already been filled? Filling is REQUIRED for this "
        "analysis, so this switch does not choose whether to fill -- it only "
        "lets the tool skip filling a surface that is filled already. Setting "
        "it true for a DEM that still contains pits gives BAD routing, not "
        "different routing. Do not confuse this with fill_before_routing, "
        "which asks whether to fill at all.",
        group, "switch", ""};
}

// -----------------------------------------------------------------------------
// Optional-fill analytical choice
// -----------------------------------------------------------------------------
void declare_fill_before_routing_parameter(
    std::map<std::string, bool>& bool_default_map,
    lsdtt_help_registry&         help_map,
    const std::string&           prefix)
{
    const std::string group = prefixed_group_label(prefix, "Pit filling");
    const std::string key = prefixed_parameter_key(prefix, "fill_before_routing");
    bool_default_map[key] = true;
    help_map[key] = {"bool", "true",
        "Choose whether to pit-fill the DEM before building the flow network.",
        "ASKS: should the DEM be filled at all? Filling is OPTIONAL here and "
        "this is a genuine analytical choice. True (the default) routes over a "
        "pit-free surface. False builds the flow network on the UNFILLED "
        "surface, so flow paths terminate at sinks instead of being carried "
        "through them. Do not confuse this with raster_is_filled, which is an "
        "assertion that the input is already filled.",
        group, "switch", ""};
}

// -----------------------------------------------------------------------------
void declare_interior_nodata_parameters(
    std::map<std::string, int>&         int_default_map,
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Interior nodata");
    const std::string method_key = prefixed_parameter_key(prefix, "interior_nodata_method");
    string_default_map[method_key] = "sink";
    help_map[method_key] = {"string", "sink",
        "How nodata pixels inside the DEM are treated: sink or fill.",
        "Interior nodata are nodata pixels not connected to the raster edge "
        "through other nodata (isolated voids, moulins, masked lakes). sink (the "
        "default, unchanged behaviour): they are outlets, so flow that reaches "
        "them ends there, as at the DEM edge; use this for real internal "
        "drainage (e.g. moulins on an ice sheet). fill: they are interpolated "
        "with nodata_fill_method_choice before any filling or routing, so flow "
        "passes across them; use this for data voids. Nodata connected to the "
        "edge (e.g. sea removed by min_elevation) is never filled and always "
        "acts as an open boundary.",
        group, "param", ""};

    const std::string choice_key = prefixed_parameter_key(prefix, "nodata_fill_method_choice");
    string_default_map[choice_key] = "laplacian";
    help_map[choice_key] = {"string", "laplacian",
        "Method for filling interior nodata pixels.",
        "laplacian: smooth Dirichlet interpolation (recommended). "
        "iterative_weighted_average: fast, well-suited to thin voids. Used when "
        + method_key + " is fill.",
        group, "param", method_key + "=fill"};

    const std::string iter_key = prefixed_parameter_key(prefix, "nodata_fill_max_iter");
    int_default_map[iter_key] = 10000;
    help_map[iter_key] = {"int", "10000",
        "Maximum iterations for iterative nodata fill methods.",
        "Used when " + method_key + " is fill.",
        group, "param", method_key + "=fill"};
}

// -----------------------------------------------------------------------------
void declare_void_fill_parameters(
    std::map<std::string, bool>&        bool_default_map,
    std::map<std::string, int>&         int_default_map,
    std::map<std::string, float>&       float_default_map,
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    void_fill_parameter_context         context,
    const std::string&                  method_default)
{
    const bool fetch = context == void_fill_parameter_context::fetch_raster;
    const std::string group = "Void filling";
    // What switches the fill on, and what gives the secondary, in this CLI.
    const std::string trigger_text =
        fetch ? "Used when run_fetched_nodata_fill is true."
              : "Used when interior_nodata_method is fill or write_filled_nodata_raster is true.";
    const std::string secondary_key =
        fetch ? "nodata_fill_secondary_source" : "nodata_fill_secondary_raster_fname";
    const std::string parent = fetch ? "run_fetched_nodata_fill" : "";

    if (fetch)
    {
        bool_default_map["run_fetched_nodata_fill"] = false;
        help_map["run_fetched_nodata_fill"] = {"bool", "false",
            "Fill the NoData voids of the fetched DEM from a second DEM source.",
            "After the fetch, nodata_fill_secondary_source is fetched over the same area "
            "(padded by one of its pixels plus the resampling kernel, at its native "
            "resolution, held in memory and discarded), put onto the fetched grid, and "
            "the voids are filled with nodata_fill_method_choice; the DEM is then "
            "rewritten with LSDTT_NODATA_FILL_* provenance. For GEM-15 (gem15), whose "
            "water bodies, salt pans, snow/ice and some dense forest are NoData. The sea "
            "is never filled (nodata_fill_sea_tolerance_metres). A secondary that cannot "
            "be fetched is fatal: no unfilled DEM is left in place of the filled one. An "
            "area with no valid cell is kept rather than refused, so it can be filled "
            "(with nodata_fill_scope_choice: all). Not available with bounds_mode: "
            "outlets. The cache (cache_dir) holds the raw fetch, never the filled one.",
            group, "switch", ""};

        string_default_map["nodata_fill_secondary_source"] = "cop30_aws";
        help_map["nodata_fill_secondary_source"] = {"string", "cop30_aws",
            "The DEM source the voids are filled from (any dem_source).",
            "cop30_aws (the default: Copernicus GLO-30, keyless, global, EGM2008 like "
            "GEM-15 v1.1) covers the GEM-15 voids. GLO-30 is a SURFACE model: filling a "
            "terrain model (the gem15 default) from it carries canopy and buildings at the "
            "void rim, which delta_surface reduces with a robust rim offset. A keyed "
            "source (opentopography) uses the same key as dem_source (OT_API_KEY or "
            "OT_API_KEY_FILE). A failed or stale secondary link names the void-fill "
            "secondary in its message.",
            group, "param", parent};
    }
    else
    {
        string_default_map["nodata_fill_secondary_raster_fname"] = "";
        help_map["nodata_fill_secondary_raster_fname"] = {"string", "",
            "A second DEM to fill the voids from (empty: none).",
            "Relative to read_path unless absolute. Any GDAL raster with a CRS and any cell "
            "size: it is warped onto the DEM grid in memory (resampling_method; cells whose "
            "kernel touches its NoData or edge are not used), so give it a margin beyond "
            "the DEM. Needed by delta_surface and secondary_direct and by "
            "nodata_fill_scope_choice: all; with the other methods it only marks the sea "
            "(nodata_fill_sea_tolerance_metres). Elevations in metres. " + trigger_text,
            group, "param", ""};
    }

    // nodata_fill_method_choice: the same name and the same first two methods
    // as declare_interior_nodata_parameters, plus the secondary methods.
    string_default_map["nodata_fill_method_choice"] = method_default;
    help_map["nodata_fill_method_choice"] = {"string", method_default,
        "Method for filling nodata voids: laplacian, iterative_weighted_average, "
        "delta_surface, secondary_direct or flat_minimum.",
        "laplacian: smooth Dirichlet interpolation from the void rim. "
        "iterative_weighted_average: fast, well-suited to thin voids. Both fill only "
        "voids not touching the raster edge, and turn a river void into a surface at "
        "bank height. delta_surface (needs " + secondary_key + "): the secondary's "
        "shape kept, offset by the primary - secondary difference measured on a "
        "2-pixel ring round each void (median, outliers beyond 3 MADs rejected) and "
        "interpolated across the void; after Grohman, Kroenung & Strebeck (2006), "
        "recommended for rivers and lakes. secondary_direct (needs " + secondary_key +
        "): secondary values pasted in, leaving a step at the rim (for comparison). "
        "flat_minimum: each void set to its lowest rim elevation (closed lakes; wrong "
        "for rivers). With delta_surface and secondary_direct, interior voids the "
        "secondary also misses are filled by laplacian. " + trigger_text,
        fetch ? group : std::string("Interior nodata"), "param", parent};

    // Scope: all in fetch-raster (a secondary is always there, and rivers and
    // lakes nearly always cross a fetched box's edge: C4 filled 0-50 % of the
    // voids with interior); interior in preprocessing (no secondary by default).
    const std::string scope_default = fetch ? "all" : "interior";
    string_default_map["nodata_fill_scope_choice"] = scope_default;
    help_map["nodata_fill_scope_choice"] = {"string", scope_default,
        "Which voids are filled: interior or all.",
        "interior: only voids not connected to the raster edge through NoData. all: "
        "voids touching the edge too (a river or lake leaving the DEM, an all-NoData "
        "area); needs delta_surface or secondary_direct and " + secondary_key +
        ", because extrapolating a membrane off the edge is refused. The sea is never "
        "filled in either case (see sea_mask_fname" +
        std::string(fetch ? ", nodata_fill_min_elevation" : ", min_elevation") +
        " and nodata_fill_sea_tolerance_metres). " + trigger_text,
        group, "param", parent};

    float_default_map["nodata_fill_sea_tolerance_metres"] = 0.5f;
    help_map["nodata_fill_sea_tolerance_metres"] = {"float", "0.5",
        "Band around 0 m (metres, +/-) within which a secondary cell counts as sea.",
        "A void cell is sea, and stays NoData, when a flood from the raster edge through "
        "void cells reaches it and the secondary there is NoData or within this band of "
        "0 m (GLO-30 stores the sea surface at 0 m). Decided per cell, so an estuary "
        "joined to a river void is split. Land below sea level (a salt pan at -80 m, "
        "the Dead Sea) is not within the band and is filled. On a measured coast 99.27 % "
        "of the sea voids were within 0.5 m. Low coastal land near 0 m joined to the "
        "sea void can be called sea: give the coastline as sea_mask_fname to fill every "
        "land void. " +
        std::string(fetch ? "Not used when sea_mask_fname or nodata_fill_min_elevation "
                            "is given."
                          : "Cells removed by sea_mask_fname, and cells removed by "
                            "min_elevation that touch the raster edge, are always sea; "
                            "with sea_mask_fname every other void is land.") +
        " " + trigger_text,
        group, "param", parent};

    if (fetch)
    {
        float_default_map["nodata_fill_min_elevation"] = -9999.0f;
        help_map["nodata_fill_min_elevation"] = {"float", "-9999",
            "Edge-connected voids whose secondary is below this elevation (m) are sea and "
            "stay NoData. -9999 = off.",
            "Replaces the about-0 m rule (nodata_fill_sea_tolerance_metres) when set: a "
            "void cell is sea when a flood from the raster edge through void cells reaches "
            "it and the secondary there is NoData or below this value. Interior voids are "
            "never sea by it. Off by default so that land below sea level is never removed "
            "unasked; set it below the lowest land in the area (e.g. -100 for a coast whose "
            "land dips below 0 m on the geoid). Ignored, with a warning, when sea_mask_fname "
            "is given. " + trigger_text,
            group, "param", parent};
    }

    bool_default_map["nodata_fill_allow_datum_mismatch"] = false;
    help_map["nodata_fill_allow_datum_mismatch"] = {"bool", "false",
        "Fill even when the DEM and the secondary carry different vertical datums.",
        "Each side's LSDTT_VERTICAL_DATUM tag (stamped by lsdtt-fetch-raster) is read. "
        "Both present and different: the fill is refused unless this is true. Either "
        "missing (most rasters not fetched by lsdtt3): a warning names the assumption "
        "that both are on the same datum. " + trigger_text,
        group, "param", parent};

    bool_default_map["write_nodata_fill_code_raster"] = false;
    help_map["write_nodata_fill_code_raster"] = {"bool", "false",
        "Write a raster of what the void fill did per cell (<write_fname>_nodata_fill_code.tif).",
        "uint8: 0 valid in the DEM, 1 filled by an algorithm (laplacian, "
        "iterative_weighted_average), 2 secondary + delta (delta_surface), 3 secondary "
        "pasted in, 4 left NoData, 5 flat_minimum, 6 sea; 255 is NoData. The counts are "
        "printed and recorded in the run summary either way. " + trigger_text,
        group, "switch", parent};

    if (fetch)
    {
        int_default_map["nodata_fill_max_iter"] = 10000;
        help_map["nodata_fill_max_iter"] = {"int", "10000",
            "Maximum iterations for iterative nodata fill methods.",
            trigger_text, group, "param", parent};
    }
}

// -----------------------------------------------------------------------------
void declare_sea_mask_parameters(
    std::map<std::string, bool>&        bool_default_map,
    std::map<std::string, float>&       float_default_map,
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    void_fill_parameter_context         context)
{
    const bool fetch = context == void_fill_parameter_context::fetch_raster;
    const std::string group  = fetch ? "Void filling" : "Sea mask";
    const std::string parent = fetch ? "run_fetched_nodata_fill" : "";
    const std::string what =
        fetch ? "Vector file of sea (or land) polygons, or a coastline: void cells on the sea "
                "side stay NoData and every other void is filled. Empty = off."
              : "Vector file of sea (or land) polygons, or a coastline: the sea becomes nodata. "
                "Empty = off.";
    const std::string why =
        fetch ? "For coastal areas: every land void is filled whatever its elevation (land "
                "below 0 m, the Dead Sea, Death Valley) and the sea never is; valid cells of "
                "the fetched DEM are not changed. Replaces nodata_fill_min_elevation and the "
                "about-0 m rule (nodata_fill_sea_tolerance_metres). "
              : "For DEMs with land below 0 m (a coastal DTM with a large tidal range, "
                "reclaimed land), where min_elevation would remove real land: set "
                "min_elevation to -9999 and give the sea as a vector. ";
    string_default_map["sea_mask_fname"] = "";
    help_map["sea_mask_fname"] = {"string", "", what,
        why +
        "Relative to read_path unless absolute; any OGR format and CRS (reprojected); only features "
        "meeting the DEM are read, so a national file is fine. Polygons: cells whose centre is inside. "
        "Lines (need not be closed): the sea is what a flood from the sea side of the lines reaches "
        "without crossing them; if it reaches the land side (a gap, or lines that do not cross the "
        "DEM) the sea side within sea_mask_max_distance_metres is used instead, and the log says so. " +
        std::string(fetch ? "A file with both polygons and lines is refused."
                          : "The removed sea is always an outlet: interior_nodata_method fill "
                            "never refills it. A file with both polygons and lines is refused."),
        group, "param", parent};
    const std::string sub_parent = "sea_mask_fname";
    string_default_map["sea_mask_layer"] = "";
    help_map["sea_mask_layer"] = {"string", "",
        "Layer of sea_mask_fname to read (empty: the first).", "",
        group, "param", sub_parent};
    string_default_map["sea_mask_side_choice"] = "auto";
    help_map["sea_mask_side_choice"] = {"string", "auto",
        "Which side of the vector is sea: auto, sea_inside, land_inside, sea_left, sea_right.",
        "sea_inside / land_inside for polygons; sea_left / sea_right for lines, looking along the "
        "direction they were digitised (OpenStreetMap coastlines have the land on the left: "
        "sea_right). auto decides from the DEM and logs the evidence: the side whose cells are "
        "already nodata much more often, else the side with the lower median elevation (by at "
        "least 0.5 m); for lines per line part, from the cells within 3 cells of it. auto refuses "
        "when neither tells the sides apart.",
        group, "param", sub_parent};
    float_default_map["sea_mask_max_distance_metres"] = 500.0f;
    help_map["sea_mask_max_distance_metres"] = {"float", "500",
        "Lines only: the fallback after a leak, the sea side within this distance (m) of the lines.",
        "", group, "param", sub_parent};
    if (!fetch)
    {
        bool_default_map["write_sea_mask_raster"] = false;
        help_map["write_sea_mask_raster"] = {"bool", "false",
            "Write the sea mask: 1 = sea, 0 = land (<write_fname>_sea_mask.tif).", "",
            group, "switch", sub_parent};
    }
}

// -----------------------------------------------------------------------------
void declare_max_download_megabytes_parameter(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    const std::string&            how_it_is_checked,
    const std::string&            group)
{
    float_default_map["max_download_megabytes"] = 2048.0f;
    help_map["max_download_megabytes"] = {"float", "2048",
        "Refuse a fetch that would download more than this (megabytes, 10^6 bytes).",
        how_it_is_checked + " 0 disables the check.",
        group, "param", ""};
}

// -----------------------------------------------------------------------------
void declare_source_link_check_parameter(
    std::map<std::string, bool>& bool_default_map,
    lsdtt_help_registry&         help_map,
    const std::string&           what_is_checked)
{
    bool_default_map["run_source_link_check"] = false;
    help_map["run_source_link_check"] = {"bool", "false",
        "Check that each download link this tool uses still works, then stop.",
        "Sends one small keyless request per link (a catalogue or capabilities document, "
        "an API document, or the first kilobytes of one fixed file; no key and nothing "
        "about you) and prints a table: source, the URL checked (query masked), the "
        "outcome, the HTTP status and the time taken. Outcomes: fine (the link serves what "
        "it should); stale (the link fails while other hosts answer: the provider has moved "
        "or removed the data, so the tool needs updating); offline (no host answered: check "
        "your connection); not_judged (HTTP 401, 403, 407 or 429: a key, a proxy or "
        "throttling). " + what_is_checked + " Downloads no data and needs no bounding box. "
        "Exits 0 only if every link checked is fine. Ordinary fetches make the same check "
        "by themselves when a fetch fails, and stop with an error naming the link if it is "
        "stale.",
        "Network", "param", ""};
}

// -----------------------------------------------------------------------------
void declare_fill_min_slope_parameter(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    const std::string&            prefix)
{
    const std::string group = prefixed_group_label(prefix, "Pit filling");
    const std::string key = prefixed_parameter_key(prefix, "fill_min_slope");
    float_default_map[key] = 0.0001f;
    help_map[key] = {"float", "0.0001",
        "Minimum slope (m/m) imposed by pit filling or flat resolution.",
        "inline_gradient (default): imposed during the Priority-Flood fill "
        "across filled depressions and flats, so used only when "
        "raster_is_filled is false. barnes2014b_gradient: the minimum gradient "
        "across flats, also on a raster_is_filled input. "
        "barnes2014b_float_step: ignored.",
        group, "param", ""};
}

// -----------------------------------------------------------------------------
void declare_fill_flat_resolution_parameter(
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  prefix,
    const std::string&                  min_slope_key)
{
    const std::string group = prefixed_group_label(prefix, "Pit filling");
    const std::string key =
        prefixed_parameter_key(prefix, "fill_flat_resolution_choice");
    string_default_map[key] = "inline_gradient";
    help_map[key] = {"string", "inline_gradient",
        "How flats are made drainable: inline_gradient, barnes2014b_gradient or "
        "barnes2014b_float_step.",
        "inline_gradient (default, unchanged): the Priority-Flood fill imposes "
        + min_slope_key + " during the flood. The barnes2014b options make flow "
        "converge across flats (Barnes et al. 2014, "
        "doi:10.1016/j.cageo.2013.01.009). barnes2014b_gradient uses "
        + min_slope_key + " (m/m, must be > 0) as the minimum gradient; flats are "
        "raised about 3-4x more, capped below their rims, and capped flats "
        "are reported. barnes2014b_float_step is equivalent to RichDEM "
        "ResolveFlats on float32 in its first pass: it ignores " + min_slope_key +
        " and its slopes depend on elevation (of order ULP(z) / cell size). With "
        "either barnes2014b option the result is always routable: cells the first "
        "pass leaves without a lower neighbour are refilled and resolved again (up "
        "to 4 rounds), and any still left are raised by a final priority-flood pass "
        "by one float32 step each; the report gives the rounds and the cells "
        "changed after the first pass.",
        group, "param", ""};
}

// -----------------------------------------------------------------------------
void declare_channel_initiation_parameters(
    std::map<std::string, int>& int_default_map,
    lsdtt_help_registry&        help_map,
    const std::string&          prefix)
{
    const std::string group = prefixed_group_label(prefix, "Channel network");
    const std::string key =
        prefixed_parameter_key(prefix, "threshold_contributing_pixels");
    int_default_map[key] = 1000;
    help_map[key] = {"int", "1000",
        "Contributing-pixel threshold defining a channel head.",
        "The total number of upslope contributing pixels from the flow-routing "
        "object, not the number of direct donors to a pixel. Reduce this value "
        "to extract a denser network. This is a PIXEL COUNT and therefore "
        "depends on the grid resolution: the equivalent drainage area is "
        "threshold_contributing_pixels x cell area. Where a genuine area is "
        "wanted instead, the convention is <what>_area_threshold_m2.",
        group, "param", ""};
}

// -----------------------------------------------------------------------------
// Along-channel gradient window
// -----------------------------------------------------------------------------
void declare_min_elevation_parameter(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    float                         default_value,
    const std::string&            group)
{
    float_default_map["min_elevation"] = default_value;
    std::ostringstream d;
    d << default_value;
    help_map["min_elevation"] = {"float", d.str(),
        "Cells at or below this elevation (m) become nodata before any analysis. -9999 disables.",
        "For removing the sea, which many DEMs store as valid cells at about 0 m, and nodata "
        "stored as 0 (a block of zeros beside real terrain is a cliff that captures flow "
        "paths). Removed cells that touch the DEM edge act as an open boundary, so a river "
        "reaching the coast drains off the DEM there. Negative values apply as given: where "
        "land lies below sea level (fens, polders, Death Valley -86 m, the Dead Sea -430 m) "
        "set it just below the lowest land, or below the sea surface of the DEM, so that "
        "flow is still routed over the sub-zero land. -9999 (or lower) disables.",
        group, "param", ""};
}

void declare_channel_slope_window_parameter(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    const std::string&            group,
    const std::string&            parent)
{
    float_default_map["slope_window_half_length_metres"] = 25.0f;
    help_map["slope_window_half_length_metres"] = {"float", "25.0",
        "Half-length of the along-channel slope-fit window [m].",
        "Slope is the least-squares slope of pit-filled elevation against "
        "along-channel distance over +/- this distance (the window spans twice "
        "it), so it has no cross-channel component; the fitted line's value at "
        "the cell is the smoothed elevation. Upstream the window follows the "
        "tributary with the largest drainage area. Must be at least two cell "
        "sizes; use roughly 5-10 channel widths. Near the source or outlet a "
        "one-sided window is accepted only if the valid cells span at least this "
        "distance, otherwise slope_valid is 0.",
        group, "param", parent};
}

// -----------------------------------------------------------------------------
// Flat-ground admission and floodplain bounds
// -----------------------------------------------------------------------------
void declare_relief_window_parameter(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    int                           default_cells,
    const std::string&            parent)
{
    const std::string cells = std::to_string(default_cells);
    float_default_map["relief_window_radius_metres"] = 0.0f;
    help_map["relief_window_radius_metres"] = {"float", "0",
        "Radius (m) of the square window local relief (max - min) is measured "
        "over. 0 = " + cells + " cells.",
        "Converted to the nearest whole number of cells, at least one; the run "
        "log states the radius actually used. A radius r cells is a (2r+1) x "
        "(2r+1) window, so the default is a " +
        std::to_string(2 * default_cells + 1) + " x " +
        std::to_string(2 * default_cells + 1) + " window. Replaces "
        "relief_window_side_pixels (a full side) and "
        "fallback_relief_window_radius_pixels (a radius in cells), which "
        "spelled the same idea two ways.",
        "Admission", "param", parent};
}

void declare_max_relief_parameter(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    float                         default_metres,
    const std::string&            parent)
{
    float_default_map["max_relief_metres"] = default_metres;
    help_map["max_relief_metres"] = {"float", round_trip_text(default_metres),
        "Local relief (m) below which a pixel is admitted as flat.",
        "Read a value off the relief CDF the tool writes. Where the tool has "
        "relief_threshold_algorithm_choice, this is the value used by `fixed`.",
        "Admission", "param", parent};
}

void declare_relief_threshold_algorithm_parameter(
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  default_choice)
{
    string_default_map["relief_threshold_algorithm_choice"] = default_choice;
    help_map["relief_threshold_algorithm_choice"] = {"string", default_choice,
        "How the relief bound is chosen: fixed, cdf_divergence or qq_gaussian.",
        "fixed uses max_relief_metres. cdf_divergence computes the relief CDF, "
        "fits the best of a family of parametric distributions (normal, "
        "exponential, Weibull, Pareto) and takes the relief at which the "
        "empirical CDF most exceeds the fit: flat pixels inflate the empirical "
        "distribution at low relief. qq_gaussian is the Clubb et al. (2017) "
        "rule: the lowest relief at which the quantiles rejoin a Gaussian drawn "
        "through two percentiles of the QQ plot (relief_qq_*) and stay on it. "
        "The table and the chosen value are written out. Replaces the boolean "
        "adaptive_relief_threshold.",
        "Admission", "param", ""};
}

void declare_max_admission_gradient_parameter(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    float                         default_gradient,
    const std::string&            parent)
{
    float_default_map["max_admission_gradient"] = default_gradient;
    help_map["max_admission_gradient"] = {"float",
        round_trip_text(default_gradient),
        "Gradient (m/m) below which a pixel is admitted as flat.",
        "A gradient, not an angle: 0.087 is 5 degrees, 0.176 is 10, 0.268 is "
        "15 (gradient = tan(angle)). Measured from a fitted polynomial surface "
        "rather than a 3x3 difference.",
        "Admission", "param", parent};
}

void declare_max_floodplain_hand_parameter(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    float                         default_metres,
    const std::string&            parent)
{
    float_default_map["max_floodplain_hand_metres"] = default_metres;
    help_map["max_floodplain_hand_metres"] = {"float",
        round_trip_text(default_metres),
        "HAND (m) above which ground is not floodplain.",
        "HAND is height above nearest drainage (Nobre et al. 2011, J. "
        "Hydrology 404:13-29), measured along the flow path to the channel.",
        "Floodplain", "param", parent};
}

void declare_valley_mask_morphology_parameters(
    std::map<std::string, float>& float_default_map,
    std::map<std::string, bool>&  bool_default_map,
    lsdtt_help_registry&          help_map,
    const std::string&            group,
    const std::string&            parent,
    bool                          fill_holes_default)
{
    float_default_map["valley_mask_closing_radius_metres"] = 0.0f;
    help_map["valley_mask_closing_radius_metres"] = {"float","0.0",
        "Seal narrow gaps in the valley mask with a morphological closing [m]. "
        "0 = off.",
        "A dilation followed by an erosion of the same radius. It removes thin "
        "non-valley features that reach into the valley - a road, a riser, a "
        "levee, scroll bars, a field boundary a little above the floor - which "
        "hole filling cannot touch, because a finger open at one end is not an "
        "enclosed hole. Because the erosion undoes the dilation, the outer "
        "extent stays about where it was. Set it to roughly half the width of "
        "the widest intrusion to close; too large and it bridges a genuine "
        "terrace riser. Applied before the opening and the hole filling.",
        group, "param", parent};

    float_default_map["valley_mask_opening_radius_metres"] = 0.0f;
    help_map["valley_mask_opening_radius_metres"] = {"float","0.0",
        "Remove narrow tendrils of the valley mask with a morphological opening "
        "[m]. 0 = off.",
        "An erosion followed by a dilation of the same radius: valley that is "
        "narrower than about twice the radius - a thread running up a gully or "
        "along a ditch - disappears and the rest is restored to its extent. The "
        "converse of the closing, which removes thin NON-valley features. "
        "Applied after the closing and before the hole filling. A reach of real "
        "valley narrower than twice the radius is removed too.",
        group, "param", parent};

    bool_default_map["fill_valley_mask_holes"] = fill_holes_default;
    help_map["fill_valley_mask_holes"] = {"bool",
        fill_holes_default ? "true" : "false",
        "Fill enclosed holes in the valley mask.",
        "A background region not connected to the outside of the valid DEM is a "
        "hole. Applied last, so holes the closing has sealed off are filled too.",
        group, "switch", parent};
}

void declare_relative_elevation_parameters(
    std::map<std::string, std::string>& string_default_map,
    std::map<std::string, float>&       float_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  group,
    const std::string&                  parent)
{
    string_default_map["network_centreline_algorithm_choice"] = "medial_path";
    help_map["network_centreline_algorithm_choice"] = {"string","medial_path",
        "Line each channel segment's valley centreline follows: medial_path or "
        "smoothed_channel.",
        "Not the raw D8 channel: sections cast from a meandering channel swing "
        "with every bend and cross one another, and a baseline tied to its "
        "planform imprints the meanders on the relative elevation. medial_path: "
        "the least-cost walk along the valley's medial axis (cost = largest "
        "distance-to-wall minus distance-to-wall), head to confluence, confined "
        "to the valley mask plus the segment's own channel pixels. "
        "smoothed_channel: the D8 channel smoothed by a Gaussian-smoothed cubic "
        "spline whose sigma scales with the valley width; it may not leave the "
        "valley mask, so where it would, it runs along the mask edge until it "
        "comes back in.",
        group, "param", parent};

    float_default_map["network_centreline_window_margin_multiple"] = 3.0f;
    help_map["network_centreline_window_margin_multiple"] = {"float","3",
        "medial_path: each walk runs in the segment's bounding box padded by "
        "this multiple of its largest distance-to-wall (plus 10 cells).",
        "Bounds the work per segment. The medial axis lies within a valley "
        "width of the channel, so 3 leaves room on both sides.",
        group, "param", "network_centreline_algorithm_choice"};

    float_default_map["network_centreline_smoothing_width_multiple"] = 1.0f;
    help_map["network_centreline_smoothing_width_multiple"] = {"float","1",
        "smoothed_channel: Gaussian sigma (along-channel metres) as a multiple "
        "of the segment's valley width.",
        "Valley width = 2 x the 90th percentile of distance-to-wall over the "
        "segment's channel pixels; sigma is never below two cells. Larger "
        "values remove longer meanders but cut more corners.",
        group, "param", "network_centreline_algorithm_choice"};

    string_default_map["centreline_baseline_algorithm_choice"] = "projected_monotonic";
    help_map["centreline_baseline_algorithm_choice"] = {"string","projected_monotonic",
        "How a centreline's baseline is pinned to its channel: "
        "projected_monotonic or channel_crossings.",
        "projected_monotonic: every channel pixel pins the centreline node "
        "nearest it (the lowest elevation winning on a shared node), then each "
        "pin is lowered to the lowest pin upstream of it and the baseline is "
        "linear between pins - it never rises downstream and is never above the "
        "channel. channel_crossings (LSDTopoTools2): pins only where the channel "
        "crosses the centreline in plan view, at the channel elevation "
        "interpolated at the crossing (and at centreline nodes that are channel "
        "pixels), linear between crossings and flat beyond the first and last, "
        "with no other constraint.",
        group, "param", parent};

    float_default_map["relative_elevation_max_distance_metres"] = 0.0f;
    help_map["relative_elevation_max_distance_metres"] = {"float","0",
        "Farthest a cell may be, along the ground, from the centreline node it "
        "is measured against [m]. 0 = no limit.",
        "Ground distance through the relative-elevation domain, in metres (not "
        "the floor-width-scaled distance that decides which node a cell "
        "belongs to). Cells farther away are left out. Use it to keep a "
        "whole-DEM domain to the valley sides.",
        group, "param", parent};
}

void declare_max_floodplain_gradient_parameter(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    float                         default_gradient,
    const std::string&            parent)
{
    float_default_map["max_floodplain_gradient"] = default_gradient;
    help_map["max_floodplain_gradient"] = {"float",
        round_trip_text(default_gradient),
        "Gradient (m/m) above which ground is not floodplain.",
        "A gradient, not an angle (gradient = tan(angle)).",
        "Floodplain", "param", parent};
}

void declare_ladder_selection_parameters(
    std::map<std::string, int>&         int_default_map,
    std::map<std::string, float>&       float_default_map,
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map)
{
    int_default_map["ladder_max_level_count"] = 12;
    help_map["ladder_max_level_count"] = {"int","12",
        "Ceiling on the level count considered under auto selection.",
        "A ceiling on what one reach can plausibly carry, not a storage limit. "
        "A reach resolving more than a dozen distinct fluvial levels is more "
        "likely over-fitting noise than recording twelve terraces. Raise it "
        "freely for a genuine long Quaternary staircase; there is no numeric "
        "cliff behind it.",
        "Ladder","param",""};

    string_default_map["ladder_break_algorithm_choice"] = "antimode";
    help_map["ladder_break_algorithm_choice"] = {"string","antimode",
        "Break finder: gap, antimode or jenks.",
        "antimode finds dips in a smoothed log10 density. jenks is "
        "Fisher-Jenks on the linear values; it takes the level count directly "
        "and is the source of the reported goodness-of-variance fit. gap "
        "finds empty spans between clusters.",
        "Ladder","param",""};

    float_default_map["vertical_accuracy_metres"] = 0.0f;
    help_map["vertical_accuracy_metres"] = {"float","0.0",
        "Vertical accuracy of the DEM, E_v [m]. 0 disables the floor.",
        "Two levels are only claimed as distinct when their band centres are "
        "at least ladder_resolvability_kappa * E_v apart. This is metadata you "
        "must supply: it cannot be derived from the DEM. 0 disables the check "
        "and every window then reports resolved, carrying no instrument "
        "guarantee at all. Note that a DEM whose vertical units are feet on a "
        "metre grid has an effective E_v 3.28 times larger than you think.",
        "Ladder","param",""};

    float_default_map["ladder_resolvability_kappa"] = 3.0f;
    help_map["ladder_resolvability_kappa"] = {"float","3.0",
        "Multiplier on E_v in the resolvability floor.",
        "Required band-centre gap = kappa * vertical_accuracy_metres.",
        "Ladder","param",""};
}

void declare_floodplain_threshold_algorithm_parameter(
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  default_choice)
{
    string_default_map["floodplain_threshold_algorithm_choice"] = default_choice;
    help_map["floodplain_threshold_algorithm_choice"] = {"string", default_choice,
        "How the floodplain bounds are chosen: fixed, qq_gaussian or "
        "cdf_divergence.",
        "fixed uses max_floodplain_hand_metres and max_floodplain_gradient as "
        "given. qq_gaussian is Clubb et al. (2017): for each quantity, the "
        "lowest value at which the data rejoin a Gaussian drawn through two "
        "percentiles of the quantile-quantile plot (floodplain_qq_*), and stay "
        "on it. cdf_divergence fits a family of distributions and takes the "
        "value at which the empirical CDF most exceeds the best fit. The chosen "
        "values are printed and written to the ingested-parameters file, so a "
        "run can be repeated with fixed.",
        "Floodplain", "param", ""};
}

void declare_qq_threshold_parameters(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    const std::string&            prefix,
    const std::string&            parent)
{
    const std::string lo = prefix + "_qq_lower_percentile";
    const std::string hi = prefix + "_qq_upper_percentile";
    const std::string fr = prefix + "_qq_threshold_fraction";
    float_default_map[lo] = 25.0f;
    help_map[lo] = {"float", "25",
        "Lower percentile of the QQ cloud the Gaussian reference line is drawn "
        "through (qq_gaussian).",
        "25 and 75 (the IQR) are the values Clubb et al. (2017) used.",
        "Threshold selection", "param", parent};
    float_default_map[hi] = 75.0f;
    help_map[hi] = {"float", "75",
        "Upper percentile of the QQ cloud the Gaussian reference line is drawn "
        "through (qq_gaussian).",
        "Must be above the lower percentile.",
        "Threshold selection", "param", parent};
    float_default_map[fr] = 0.01f;
    help_map[fr] = {"float", "0.01",
        "Fraction of the data range within which a quantile counts as on the "
        "Gaussian line (qq_gaussian).",
        "0.01 (1%) is the paper's value. The threshold is the lowest quantile "
        "that is on the line and stays on it for the next 200 quantiles of "
        "10000. Larger values admit more ground.",
        "Threshold selection", "param", parent};
}

threshold_selection_request threshold_request_from_parameters(
    const std::string&                  choice,
    const std::string&                  choice_key,
    double                              fixed_value,
    const std::map<std::string, float>& float_parameters,
    const std::string&                  prefix)
{
    threshold_selection_request r;
    if (choice == "fixed")               r.method = threshold_selection_choice::fixed;
    else if (choice == "qq_gaussian")    r.method = threshold_selection_choice::qq_gaussian;
    else if (choice == "cdf_divergence") r.method = threshold_selection_choice::cdf_divergence;
    else
        throw std::invalid_argument(
            "unknown " + choice_key + " '" + choice +
            "'. Valid: fixed, qq_gaussian, cdf_divergence.");
    r.fixed_value = fixed_value;
    auto get = [&](const std::string& key, double fallback)
    {
        const auto it = float_parameters.find(key);
        return it == float_parameters.end() ? fallback
                                            : static_cast<double>(it->second);
    };
    r.qq_lower_percentile   = get(prefix + "_qq_lower_percentile", 25.0);
    r.qq_upper_percentile   = get(prefix + "_qq_upper_percentile", 75.0);
    r.qq_threshold_fraction = get(prefix + "_qq_threshold_fraction", 0.01);
    return r;
}

int relief_window_radius_pixels(double radius_metres,
                                double cell_size,
                                int    default_cells)
{
    if (!std::isfinite(radius_metres) || radius_metres < 0.0)
        throw std::invalid_argument(
            "relief_window_radius_metres must be a finite value >= 0");
    if (radius_metres == 0.0) return default_cells;
    if (!(cell_size > 0.0))
        throw std::invalid_argument("relief window: cell size must be > 0");
    const long r = std::lround(radius_metres / cell_size);
    return static_cast<int>(std::max(1L, r));
}

double gradient_from_legacy_degrees(const std::string& text,
                                    const std::string& old_key)
{
    std::size_t used = 0;
    double deg = 0.0;
    try { deg = std::stod(text, &used); }
    catch (const std::exception&) { used = 0; }
    if (used == 0 || used != text.size() || !std::isfinite(deg) ||
        deg < 0.0 || deg >= 90.0)
        throw std::invalid_argument(
            "'" + old_key + "' must be an angle in [0, 90) degrees to convert "
            "to a gradient; got '" + text + "'.");
    if (deg == 0.0) return 0.0;
    return std::tan(deg * 3.14159265358979323846 / 180.0);
}

std::string relief_threshold_choice_from_legacy_bool(const std::string& text,
                                                     const std::string& old_key)
{
    for (const char* t : {"true", "True", "TRUE", "t", "T", "1"})
        if (text == t) return "cdf_divergence";
    for (const char* f : {"false", "False", "FALSE", "f", "F", "0"})
        if (text == f) return "fixed";
    throw std::invalid_argument(
        "'" + old_key + "' must be true or false; got '" + text + "'.");
}

// -----------------------------------------------------------------------------
// Output formats
// -----------------------------------------------------------------------------
void declare_raster_output_format_parameter(
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Output");
    const std::string k_write_output_format =
        prefixed_parameter_key(prefix, "write_output_format");
    string_default_map[k_write_output_format] = "cog";
    help_map[k_write_output_format] = {"string", "cog",
        "Raster output format: cog, gtiff, png or same_as_input.",
        "cog is a Cloud Optimised GeoTIFF and is the project default. It falls "
        "back to gtiff for small rasters, where the tiling overhead is not "
        "worth it. There is ONE raster format parameter per CLI: it governs "
        "every raster the tool writes. Vector outputs are governed separately "
        "by write_vector_format.",
        group, "io", ""};
}

void declare_vector_output_format_parameter(
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Output");
    const std::string k_write_vector_format =
        prefixed_parameter_key(prefix, "write_vector_format");
    string_default_map[k_write_vector_format] = "flatgeobuf";
    help_map[k_write_vector_format] = {"string", "flatgeobuf",
        "Vector output format: flatgeobuf or gpkg.",
        "Governs every vector layer this tool writes. FlatGeobuf is preferred: "
        "it is compact, carries its own georeferencing, and does not have "
        "GeoPackage's problems writing across drives (a common WSL2 "
        "situation). CSV is available only through selectors for point/table "
        "outputs. Per-output overrides exist only where a container "
        "genuinely differs. Raster outputs are governed separately by "
        "write_output_format.",
        group, "io", ""};
}

void declare_spatial_index_parameter(
    std::map<std::string, bool>& bool_default_map,
    lsdtt_help_registry&         help_map,
    const std::string&           prefix)
{
    const std::string group = prefixed_group_label(prefix, "Output");
    const std::string k_calculate_spatial_index =
        prefixed_parameter_key(prefix, "calculate_spatial_index");
    bool_default_map[k_calculate_spatial_index] = true;
    help_map[k_calculate_spatial_index] = {"bool", "true",
        "Whether to calculate a spatial index for vector data writes.",
        "A spatial index helps a GIS speed up spatial queries, so it is often "
        "helpful to have one. But calculating it requires the entire vector "
        "layer to sit in memory, preventing feature-by-feature writes and "
        "adding a lot of overhead. For large datasets it may therefore be "
        "preferable to write without an index; one can always be built later "
        "with e.g. gdal.",
        group, "io", ""};
}

std::string resolve_output_format_override(
    const std::string& override_value,
    const std::string& canonical_value)
{
    if (override_value == inherit_write_vector_format ||
        override_value == inherit_write_output_format)
        return canonical_value;
    return override_value;
}

// -----------------------------------------------------------------------------
// Basin outlet input and snapping
// -----------------------------------------------------------------------------
void declare_basin_outlet_parameters(
    std::map<std::string, bool>&        bool_default_map,
    std::map<std::string, int>&         int_default_map,
    std::map<std::string, float>&       float_default_map,
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  prefix)
{
    (void)bool_default_map;
    (void)float_default_map;

    const std::string group = prefixed_group_label(prefix, "Basin outlets");

    const std::string k_basin_outlet_fname =
        prefixed_parameter_key(prefix, "basin_outlet_fname");
    string_default_map[k_basin_outlet_fname] = "NULL";
    help_map[k_basin_outlet_fname] = {"string", "NULL",
        "File of requested basin outlet points (CSV, FlatGeobuf or GeoPackage).",
        "Format is auto-detected from the file extension: *.csv is read as a "
        "text file with latitude and longitude columns (WGS84 / EPSG:4326 "
        "decimal degrees); *.fgb or *.gpkg is read as a point vector layer in "
        "its own CRS, which is then transformed to the raster CRS. For CSV "
        "inputs the file must contain columns named exactly 'latitude' and "
        "'longitude'. For vector inputs all features must be point geometry.",
        group, "param", ""};

    const std::string k_basin_outlet_snapping_method =
        prefixed_parameter_key(prefix, "basin_outlet_snapping_method");
    string_default_map[k_basin_outlet_snapping_method] = "downstream";
    help_map[k_basin_outlet_snapping_method] = {"string", "downstream",
        "How outlet points are snapped onto the channel network.",
        "Allowed values: none, expanding_square, downstream, largest_area. "
        "none: use the mapped raster pixel directly. "
        "expanding_square: search outward ring-by-ring until a pixel reaching "
        "basin_outlet_contributing_pixels_threshold is found. "
        "downstream: follow the D8 receiver chain until a qualifying pixel is "
        "found. "
        "largest_area: take the pixel with the most contributing pixels in the "
        "square of half-width basin_outlet_snap_max_search_radius_pixels, if it "
        "reaches basin_outlet_contributing_pixels_threshold (a large radius can "
        "jump onto a bigger neighbouring river). "
        "Choosing a method, and complete basins: " + points_to_basins_url(),
        group, "param", ""};

    const std::string k_basin_outlet_contributing_pixels_threshold =
        prefixed_parameter_key(prefix,
                               "basin_outlet_contributing_pixels_threshold");
    int_default_map[k_basin_outlet_contributing_pixels_threshold] =
        default_basin_outlet_contributing_pixels_threshold;
    help_map[k_basin_outlet_contributing_pixels_threshold] = {"int",
        std::to_string(default_basin_outlet_contributing_pixels_threshold),
        "Contributing-pixel threshold a pixel must reach (>=) to accept an outlet.",
        "This is the total number of upslope contributing pixels from the "
        "flow-routing object, not the number of direct donors to a pixel. Used "
        "only when basin_outlet_snapping_method is not none. It is a separate "
        "quantity from threshold_contributing_pixels, which sets where the "
        "channel network begins.",
        group, "param", ""};

    const std::string k_basin_outlet_snap_min_search_radius_pixels =
        prefixed_parameter_key(prefix, "basin_outlet_snap_min_search_radius_pixels");
    int_default_map[k_basin_outlet_snap_min_search_radius_pixels] = 0;
    help_map[k_basin_outlet_snap_min_search_radius_pixels] = {"int", "0",
        "Minimum expanding-square snapping search radius in pixels.",
        "Used only when basin_outlet_snapping_method is expanding_square. "
        "0 means the mapped input pixel is tested first.",
        group, "param", ""};

    const std::string k_basin_outlet_snap_max_search_radius_pixels =
        prefixed_parameter_key(prefix, "basin_outlet_snap_max_search_radius_pixels");
    int_default_map[k_basin_outlet_snap_max_search_radius_pixels] = 25;
    help_map[k_basin_outlet_snap_max_search_radius_pixels] = {"int", "25",
        "Maximum expanding-square snapping search radius in pixels.",
        "Used only when basin_outlet_snapping_method is expanding_square or "
        "largest_area. For expanding_square the search stops at the first "
        "radius containing one or more qualifying pixels; for largest_area it "
        "is the half-width of the square searched.",
        group, "param", ""};
}

void declare_sample_basin_keep_incomplete_parameter(
    std::map<std::string, bool>& bool_default_map,
    lsdtt_help_registry&         help_map,
    const std::string&           prefix)
{
    const std::string key = prefixed_parameter_key(prefix, "sample_basin_keep_incomplete");
    bool_default_map[key] = false;
    help_map[key] = {"bool", "false",
        "Keep (and invert) a sample whose basin reaches an open DEM edge or nodata.",
        "By default such a basin is incomplete: part of its catchment is outside the DEM, so "
        "its concentration cannot be compared with the basin the DEM gives, and the sample is "
        "reported as incomplete_basin and not used. Set true only when the DEM is the whole "
        "world of the problem, as for a synthetic landscape whose samples sit at the DEM outlet "
        "on the edge.",
        prefixed_group_label(prefix, "Sample basins"), "param", ""};
}

void declare_basin_outlet_snap_csv_parameter(
    std::map<std::string, bool>& bool_default_map,
    lsdtt_help_registry&         help_map,
    const std::string&           prefix)
{
    const std::string key = prefixed_parameter_key(prefix, "write_basin_outlet_snap_csv");
    bool_default_map[key] = false;
    help_map[key] = {"bool", "false",
        "Write a per-point report of the basin outlet snapping (<write_fname>_basin_outlet_snap.csv).",
        "One row per point read from basin_outlet_fname, in file order: the point as read, "
        "whether it mapped onto the grid, the snapping method and its result (snapped "
        "row/col/x/y, distance moved, search radius or downstream steps, contributing "
        "pixels). outcome is snapped, not_on_grid, snap_failed or not_snapped (method none, "
        "mapped pixel used as it is). It reports snapping only; a snapped outlet the "
        "analysis later leaves out (for example one that is off the channel network) is "
        "reported in the log.",
        prefixed_group_label(prefix, "Basin outlets"), "param", "basin_outlet_fname"};
}

// -----------------------------------------------------------------------------
// Carve before fill
// -----------------------------------------------------------------------------
void declare_breach_before_fill_parameters(
    std::map<std::string, bool>&        bool_default_map,
    std::map<std::string, int>&         int_default_map,
    std::map<std::string, float>&       float_default_map,
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    int                                 default_max_dist)
{
    bool_default_map["breach_before_fill"] = true;
    help_map["breach_before_fill"] = {"bool", "true",
        "Breach (carve) depressions before filling pits.",
        "The carve comes first, then the fill (fill_before_routing) takes only the "
        "pits the carve could not solve, so large filled areas (and their "
        "artificially low slopes) are avoided. SINMAP itself only fills: false "
        "reproduces that.",
        "DEM preparation", "switch", ""};
    string_default_map["breach_algorithm_choice"] = "least_cost";
    help_map["breach_algorithm_choice"] = {"string", "least_cost",
        "Algorithm for depression breaching.",
        "lindsay2016: Lindsay (2016) efficient breaching. "
        "least_cost: Lindsay (2020) pit-centric least-cost breaching.",
        "DEM preparation", "param", "breach_before_fill"};
    int_default_map["breach_lc_max_dist"] = default_max_dist;
    help_map["breach_lc_max_dist"] = {"int", "1000 (outlet) / 100 (whitebox)",
        "Maximum breach path length in cells for least-cost breaching.",
        "Counted in steps from the pit. Pits that need a longer path are left "
        "unbreached (and filled if fill_before_routing is true). 1 to 32767. If "
        "not set, 1000 with breach_lc_edge_policy outlet and 100 with whitebox. "
        "Only used when breach_algorithm_choice is least_cost.",
        "DEM preparation", "param", "breach_before_fill"};
    float_default_map["breach_lc_max_cost"] = std::numeric_limits<float>::max();
    help_map["breach_lc_max_cost"] = {"float", "unlimited",
        "Maximum cost of a least-cost breach path.",
        "The summed depth each cell on the path is lowered (m; m x cells with "
        "breach_lc_minimize_dist). A pit whose cheapest path costs more is left "
        "unbreached. Only used when breach_algorithm_choice is least_cost.",
        "DEM preparation", "param", "breach_before_fill"};
    bool_default_map["breach_lc_minimize_dist"] = false;
    help_map["breach_lc_minimize_dist"] = {"bool", "false",
        "Weight least-cost breach paths by their length.",
        "false: a path costs the total depth lowered (m). true: each step is "
        "weighted by its length in cells. Only used when breach_algorithm_choice "
        "is least_cost.",
        "DEM preparation", "param", "breach_before_fill"};
    string_default_map["breach_lc_edge_policy"] = "outlet";
    help_map["breach_lc_edge_policy"] = {"string", "outlet",
        "Whether a least-cost breach may drain off the raster edge.",
        "outlet: the raster edge is an outlet. whitebox: it is not (as in "
        "WhiteboxTools). Only used when breach_algorithm_choice is least_cost.",
        "DEM preparation", "param", "breach_before_fill"};
    float_default_map["breach_lc_flat_increment"] = 0.0f;
    help_map["breach_lc_flat_increment"] = {"float", "0.0",
        "Elevation drop (m) per cell along a least-cost breach channel.",
        "0 or less selects the automatic value (twice the float32 spacing at the "
        "largest absolute elevation). Only used when breach_algorithm_choice is "
        "least_cost.",
        "DEM preparation", "param", "breach_before_fill"};
}

// -----------------------------------------------------------------------------
// Polynomial surface fitting
// -----------------------------------------------------------------------------
void declare_surface_fitting_parameters(
    std::map<std::string, bool>&        bool_default_map,
    std::map<std::string, int>&         int_default_map,
    std::map<std::string, float>&       float_default_map,
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  prefix)
{
    (void)bool_default_map;
    (void)int_default_map;

    const std::string group =
        prefixed_group_label(prefix, "Polynomial surface fit");

    const std::string k_polyfit_lambda_metres =
        prefixed_parameter_key(prefix, "polyfit_lambda_metres");
    float_default_map[k_polyfit_lambda_metres] = 70.0f;
    help_map[k_polyfit_lambda_metres] = {"float", "70.0",
        "Characteristic lengthscale (metres) of the quadratic polynomial fit.",
        "This is a HALF-WAVELENGTH, not a radius: it is the scale of the "
        "topographic feature the fit is tuned to resolve, and it sets the size "
        "of the moving window. The default (70 m) is tuned for Copernicus 30 m "
        "data; reduce it for lidar (e.g. 10-30 m). Parameters that really are "
        "radii are spelled <stage>_<quantity>_radius_metres.",
        group, "param", ""};

    const std::string k_polyfit_metrics =
        prefixed_parameter_key(prefix, "polyfit_metrics");
    string_default_map[k_polyfit_metrics] = "";
    help_map[k_polyfit_metrics] = {"string", "",
        "Comma-separated list of derived polyfit metrics to write.",
        "Examples: slope,aspect_degrees,plan_curvature,profile_curvature. "
        "Use all to write every supported metric. "
        "Available metrics: fitted_surface, dzdx, dzdy, d2zdx2, d2zdxdy, "
        "d2zdy2, slope, slope_degrees, aspect_radians, aspect_degrees, "
        "laplacian, hessian_determinant, mean_curvature, gaussian_curvature, "
        "maximum_curvature, minimum_curvature, curvedness, shape_index, "
        "profile_curvature, plan_curvature, tangential_curvature, "
        "difference_curvature, horizontal_excess_curvature, "
        "vertical_excess_curvature, accumulation_curvature, ring_curvature, "
        "rotor.",
        group, "param", ""};

    const std::string k_compute_backend =
        prefixed_parameter_key(prefix, "compute_backend");
    string_default_map[k_compute_backend] = "auto";
    help_map[k_compute_backend] = {"string", "auto",
        "Preferred compute backend for kernels that have a GPU port.",
        "auto: use the GPU when a device and GPU kernels are both available, "
        "otherwise CPU (default). cpu: force CPU. gpu: prefer the GPU, falling "
        "back to CPU per-function when no GPU kernel exists or no device is "
        "present. Currently only direct_polyfit has a GPU port; all other "
        "metrics run on the CPU regardless of this setting. Has no effect in a "
        "build without GPU support (-DLSDTT_GPU=OFF).",
        group, "param", ""};
}

// -----------------------------------------------------------------------------
// Synthetic model domain
// -----------------------------------------------------------------------------
void declare_synthetic_dimensions_parameters(
    std::map<std::string, int>&         int_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Synthetic domain");

    const std::string k_n_rows = prefixed_parameter_key(prefix, "n_rows");
    int_default_map[k_n_rows] = 128;
    help_map[k_n_rows] = {"int", "128",
        "Number of rows in the synthetic model domain.",
        "Used only when the domain is generated rather than read from a DEM.",
        group, "param", ""};

    const std::string k_n_cols = prefixed_parameter_key(prefix, "n_cols");
    int_default_map[k_n_cols] = 128;
    help_map[k_n_cols] = {"int", "128",
        "Number of columns in the synthetic model domain.",
        "Used only when the domain is generated rather than read from a DEM.",
        group, "param", ""};
}

void declare_synthetic_cell_size_parameter(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    const std::string&            prefix)
{
    const std::string group = prefixed_group_label(prefix, "Synthetic domain");
    const std::string k_cell_size_metres =
        prefixed_parameter_key(prefix, "cell_size_metres");
    float_default_map[k_cell_size_metres] = 1.0f;
    help_map[k_cell_size_metres] = {"float", "1.0",
        "Cell size of the synthetic model domain in metres.",
        "Sets the map scale of the generated surface. Anything expressed as a "
        "pixel count (for example threshold_contributing_pixels) corresponds to "
        "a different ground area as this changes.",
        group, "param", ""};
}

void declare_synthetic_random_seed_parameter(
    std::map<std::string, int>& int_default_map,
    lsdtt_help_registry&        help_map,
    const std::string&          prefix)
{
    const std::string group = prefixed_group_label(prefix, "Synthetic domain");
    const std::string k_random_seed =
        prefixed_parameter_key(prefix, "random_seed");
    int_default_map[k_random_seed] = 33;
    help_map[k_random_seed] = {"int", "33",
        "Seed for every stochastic generator used to build the domain.",
        "A fixed seed makes a run reproducible. Change it to draw a different "
        "realisation of the same statistical surface.",
        group, "param", ""};
}

void declare_synthetic_crs_wkt_parameter(
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Synthetic domain");
    const std::string k_synthetic_crs_wkt =
        prefixed_parameter_key(prefix, "synthetic_crs_wkt");
    string_default_map[k_synthetic_crs_wkt] = "";
    help_map[k_synthetic_crs_wkt] = {"string", "",
        "Coordinate Reference System WKT for the synthetic surface.",
        "A generated surface has no natural location, but downstream tools "
        "expect a projected CRS in metres. If left empty (the default) the "
        "project's default synthetic georeference is assigned and the "
        "lower-left corner is placed at a fixed easting and northing.",
        group, "param", ""};
}

void declare_synthetic_domain_parameters(
    std::map<std::string, bool>&        bool_default_map,
    std::map<std::string, int>&         int_default_map,
    std::map<std::string, float>&       float_default_map,
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  prefix)
{
    (void)bool_default_map;
    declare_synthetic_dimensions_parameters(int_default_map, help_map, prefix);
    declare_synthetic_cell_size_parameter(float_default_map, help_map, prefix);
    declare_synthetic_random_seed_parameter(int_default_map, help_map, prefix);
    declare_synthetic_crs_wkt_parameter(string_default_map, help_map, prefix);
}

// -----------------------------------------------------------------------------
// Synthetic noise surfaces
// -----------------------------------------------------------------------------
void declare_synthetic_noise_type_parameter(
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Synthetic noise");

    const std::string k_noise_type =
        prefixed_parameter_key(prefix, "noise_type");
    string_default_map[k_noise_type] = "flat";
    help_map[k_noise_type] = {"string", "flat",
        "Type of noise surface to generate: flat, white_noise, red_noise, "
        "diamond_square.",
        "flat = all zeros, i.e. no noise; white_noise = uniform random, equal "
        "power at every wavelength; red_noise = low-frequency dominated; "
        "diamond_square = fractal terrain whose roughness is set by "
        "diamond_square_roughness.",
        group, "param", ""};
}

void declare_synthetic_noise_target_stddev_parameter(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    const std::string&            prefix)
{
    const std::string group = prefixed_group_label(prefix, "Synthetic noise");
    const std::string k_noise_target_stddev_metres =
        prefixed_parameter_key(prefix, "noise_target_stddev_metres");
    float_default_map[k_noise_target_stddev_metres] = 1.0f;
    help_map[k_noise_target_stddev_metres] = {"float", "1.0",
        "Target standard deviation of the generated noise surface (metres).",
        "The raw surface is rescaled to this standard deviation. Used when "
        "noise_type is red_noise or diamond_square.",
        group, "param", ""};
}

void declare_synthetic_noise_relief_parameter(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    const std::string&            prefix)
{
    const std::string group = prefixed_group_label(prefix, "Synthetic noise");
    const std::string k_noise_relief_metres =
        prefixed_parameter_key(prefix, "noise_relief_metres");
    float_default_map[k_noise_relief_metres] = 0.0f;
    help_map[k_noise_relief_metres] = {"float", "0.0",
        "Amplitude (metres) of white noise added on top of the surface. "
        "0 disables it.",
        "Roughens whatever closed depressions survive, so that when they are "
        "filled the result still has a gradient to route on rather than a "
        "flat. Applied everywhere, not only inside depressions. Size it "
        "against the mean fill depth rather than against the total relief.",
        group, "param", ""};
}

void declare_diamond_square_parameters(
    std::map<std::string, float>& float_default_map,
    lsdtt_help_registry&          help_map,
    const std::string&            prefix)
{
    const std::string group = prefixed_group_label(prefix, "Synthetic noise");
    const std::string k_diamond_square_roughness =
        prefixed_parameter_key(prefix, "diamond_square_roughness");
    float_default_map[k_diamond_square_roughness] = 0.55f;
    help_map[k_diamond_square_roughness] = {"float", "0.55",
        "Roughness decay per level for the diamond-square surface (0-1).",
        "0.5 gives Brownian noise; lower values are smoother, higher values "
        "rougher. Used only when noise_type is diamond_square.",
        group, "param", ""};

    const std::string k_diamond_square_initial_scale =
        prefixed_parameter_key(prefix, "diamond_square_initial_scale");
    float_default_map[k_diamond_square_initial_scale] = 1.0f;
    help_map[k_diamond_square_initial_scale] = {"float", "1.0",
        "Initial perturbation amplitude for the diamond-square surface.",
        "Dimensionless: the surface is normalised to noise_target_stddev_metres afterwards, so only the ratio of this to diamond_square_roughness affects the result -- its absolute value is washed out. That is why it carries no unit suffix."
        "subsequent level by diamond_square_roughness. Used only when "
        "noise_type is diamond_square.",
        group, "param", ""};
}

void declare_synthetic_noise_parameters(
    std::map<std::string, bool>&        bool_default_map,
    std::map<std::string, int>&         int_default_map,
    std::map<std::string, float>&       float_default_map,
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map,
    const std::string&                  prefix)
{
    (void)bool_default_map;
    (void)int_default_map;
    declare_synthetic_noise_type_parameter(string_default_map, help_map, prefix);
    declare_synthetic_noise_target_stddev_parameter(float_default_map, help_map, prefix);
    declare_synthetic_noise_relief_parameter(float_default_map, help_map, prefix);
    declare_diamond_square_parameters(float_default_map, help_map, prefix);
}

// -----------------------------------------------------------------------------
// Fetch tools
// -----------------------------------------------------------------------------
void declare_fetch_bbox_parameters(std::map<std::string, std::string>& string_default_map,
                                   lsdtt_help_registry&                help_map)
{
    string_default_map["west"] = "";
    help_map["west"] = {"string","",
        "Western edge of the bounding box, WGS84 decimal degrees.",
        "Required. Must be less than east. Range -180 to 180.",
        "Bounding box", "param", ""};

    string_default_map["east"] = "";
    help_map["east"] = {"string","",
        "Eastern edge of the bounding box, WGS84 decimal degrees.",
        "Required. Must be greater than west. Range -180 to 180.",
        "Bounding box", "param", ""};

    string_default_map["south"] = "";
    help_map["south"] = {"string","",
        "Southern edge of the bounding box, WGS84 decimal degrees.",
        "Required. Must be less than north. Range -90 to 90.",
        "Bounding box", "param", ""};

    string_default_map["north"] = "";
    help_map["north"] = {"string","",
        "Northern edge of the bounding box, WGS84 decimal degrees.",
        "Required. Must be greater than south. Range -90 to 90.",
        "Bounding box", "param", ""};
}

void declare_fetch_bounds_file_parameters(std::map<std::string, std::string>& string_default_map,
                                          lsdtt_help_registry&                help_map)
{
    string_default_map["bounds_fname"] = "";
    help_map["bounds_fname"] = {"string","",
        "Vector file (or raster) defining the area, instead of west/south/east/north.",
        "FlatGeobuf (.fgb), GeoPackage (.gpkg) or any other OGR-readable "
        "format. The layer must contain either one or more polygons (the "
        "envelope of all of them is used), or exactly two points marking "
        "opposite corners. For two points either diagonal works -- "
        "lower-left/upper-right and lower-right/upper-left give the same box, "
        "so the orientation is worked out automatically. If the layer is in a "
        "projected CRS such as UTM it is reprojected to WGS84 for you, so a "
        "box drawn in a GIS can be used directly. A raster with a "
        "georeference (e.g. an existing DEM GeoTIFF) works too: its footprint "
        "is reprojected to WGS84. Set this or the four edge parameters, not "
        "both.",
        "Bounding box", "param", ""};

    string_default_map["bounds_path"] = "";
    help_map["bounds_path"] = {"string","",
        "Optional directory for bounds_fname.",
        "If empty, read_path is used. Ignored when bounds_fname is an "
        "absolute path.",
        "Bounding box", "param", ""};

    string_default_map["bounds_layer"] = "";
    help_map["bounds_layer"] = {"string","",
        "Layer name within bounds_fname.",
        "If empty, the first layer is used (with a warning when the file has "
        "more than one).",
        "Bounding box", "param", ""};
}

void declare_linear_feature_fetch_parameters(
    std::map<std::string, bool>&        bool_default_map,
    std::map<std::string, float>&       float_default_map,
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map)
{
    const std::string group = "Linear feature frame";
    const std::string parent = "fetch_from_linear_feature";

    bool_default_map["fetch_from_linear_feature"] = false;
    help_map["fetch_from_linear_feature"] = {"bool","false",
        "Fetch along a feature (a line, two points or a polygon) in fetch_feature_fname.",
        "The area is a rectangle aligned with the feature: for a line or two "
        "points, the geodesic between the end points (only the end points of a "
        "curved or multipart line are used) lengthened by the end buffer and "
        "linear_feature_fetch_width wide; for polygons, their minimum-area "
        "enclosing rectangle, whose longest side is the axis. With "
        "rotate_after_fetch the DEM is written in an oblique Mercator frame "
        "with the feature along +x. Cannot be combined with west/south/east/"
        "north, bounds_fname, bounds_mode vector or outlets, or size_pixels.",
        group, "switch", ""};

    string_default_map["fetch_feature_fname"] = "";
    help_map["fetch_feature_fname"] = {"string","",
        "Vector file holding the line, two points or polygon(s).",
        "Any OGR-readable format (GeoPackage, FlatGeobuf, shapefile, ...) with a "
        "CRS; it is reprojected to WGS84. Refused before any download: no CRS, "
        "a mix of geometry kinds, one point or more than two, a closed line "
        "(use a polygon), or end points less than three cells apart.",
        group, "io", parent};

    string_default_map["fetch_feature_path"] = "";
    help_map["fetch_feature_path"] = {"string","",
        "Optional directory for fetch_feature_fname.",
        "If empty, read_path is used. Ignored when fetch_feature_fname is an "
        "absolute path.",
        group, "io", parent};

    string_default_map["fetch_feature_layer"] = "";
    help_map["fetch_feature_layer"] = {"string","",
        "Layer name within fetch_feature_fname.",
        "If empty, the first layer is used (with a warning when the file has "
        "more than one).",
        group, "io", parent};

    float_default_map["linear_feature_fetch_width"] = 0.0f;
    help_map["linear_feature_fetch_width"] = {"float","0.0",
        "Full width (m) of the area across a line or two points, centred on it.",
        "Required (> 0) for a line or two points. Ignored, with a warning, for "
        "polygons, whose own short side is the width.",
        group, "param", parent};

    float_default_map["linear_feature_fetch_end_buffer"] = -1.0f;
    help_map["linear_feature_fetch_end_buffer"] = {"float","-1.0",
        "Buffer (m) added beyond each end of the axis.",
        "-1 means 10 grid cells. For polygons it is added on all four sides.",
        group, "param", parent};

    bool_default_map["rotate_after_fetch"] = true;
    help_map["rotate_after_fetch"] = {"bool","true",
        "Write the DEM in the feature's oblique frame (feature along +x).",
        "true: the DEM is warped straight from the source tiles into the frame "
        "(one resampling) and written as <write_fname>_oblique_DEM.tif with "
        "<write_fname>_oblique_DEM_rotation_frame.txt, which records the frame "
        "and the lattice to rotate products back onto; target_epsg (or the "
        "analysis CRS of the frame centre) is that rotate-back target. false: "
        "an ordinary fetch in target_epsg (or UTM) covering the frame's "
        "footprint, with no frame file. Read only when "
        "fetch_from_linear_feature is true.",
        group, "param", parent};
}

void declare_linear_feature_rotation_parameters(
    std::map<std::string, bool>&        bool_default_map,
    std::map<std::string, float>&       float_default_map,
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map)
{
    const std::string group = "Oblique frame rotation";
    const std::string parent = "rotate_to_linear_feature";

    bool_default_map["rotate_to_linear_feature"] = false;
    help_map["rotate_to_linear_feature"] = {"bool","false",
        "Rotate the DEM into the oblique frame of a feature (a line, two points or a polygon).",
        "Replaces the reprojection step: the DEM is warped once, straight from "
        "its own CRS, into an oblique Mercator frame with the feature along +x "
        "(on the DEM's own datum), and every later step runs on the rotated DEM. "
        "The frame is a rectangle aligned with the feature: for a line or two "
        "points, the geodesic between the end points lengthened by the end "
        "buffer and linear_feature_rotation_width wide; for polygons, their "
        "minimum-area enclosing rectangle. Writes <write_fname>_oblique.tif and "
        "<write_fname>_oblique_rotation_frame.txt, which records the frame and "
        "the lattice to rotate products back onto (the DEM's own grid when it "
        "is projected in metres, otherwise the analysis CRS of the frame "
        "centre). Cannot be combined with rotate_to_data_footprint, "
        "force_reproject or run_rotate_back.",
        group, "switch", ""};

    string_default_map["rotation_feature_fname"] = "";
    help_map["rotation_feature_fname"] = {"string","",
        "Vector file holding the line, two points or polygon(s).",
        "Any OGR-readable format with a CRS; it is reprojected to the DEM's own "
        "geographic CRS. Refused before any warp: no CRS, a mix of geometry "
        "kinds, one point or more than two, a closed line (use a polygon), or "
        "end points less than three cells apart.",
        group, "io", parent};

    string_default_map["rotation_feature_path"] = "";
    help_map["rotation_feature_path"] = {"string","",
        "Optional directory for rotation_feature_fname.",
        "If empty, read_path is used. Ignored when rotation_feature_fname is an "
        "absolute path.",
        group, "io", parent};

    string_default_map["rotation_feature_layer"] = "";
    help_map["rotation_feature_layer"] = {"string","",
        "Layer name within rotation_feature_fname.",
        "If empty, the first layer is used (with a warning when the file has "
        "more than one).",
        group, "io", parent};

    float_default_map["linear_feature_rotation_width"] = 0.0f;
    help_map["linear_feature_rotation_width"] = {"float","0.0",
        "Full width (m) of the frame across a line or two points, centred on it.",
        "Required (> 0) for a line or two points. Ignored, with a warning, for "
        "polygons, whose own short side is the width.",
        group, "param", parent};

    float_default_map["linear_feature_rotation_end_buffer"] = -1.0f;
    help_map["linear_feature_rotation_end_buffer"] = {"float","-1.0",
        "Buffer (m) added beyond each end of the frame axis.",
        "-1 means 10 grid cells. For polygons and rotate_to_data_footprint it "
        "is added on all four sides.",
        group, "param", ""};

    bool_default_map["rotate_to_data_footprint"] = false;
    help_map["rotate_to_data_footprint"] = {"bool","false",
        "Rotate the DEM into the frame of its own valid cells.",
        "The frame is the minimum-area rectangle enclosing the DEM's valid "
        "cells (the polygon rule of rotate_to_linear_feature applied to their "
        "convex hull), so an elongated DEM is turned to lie along +x with as "
        "little nodata as possible. Outputs and frame file as "
        "rotate_to_linear_feature. Cannot be combined with "
        "rotate_to_linear_feature, force_reproject or run_rotate_back.",
        group, "switch", ""};
}

void declare_rotate_back_parameters(
    std::map<std::string, bool>&        bool_default_map,
    std::map<std::string, int>&         int_default_map,
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map)
{
    const std::string group = "Rotate back";
    const std::string parent = "run_rotate_back";

    bool_default_map["run_rotate_back"] = false;
    help_map["run_rotate_back"] = {"bool","false",
        "Warp rasters from an oblique frame back onto the frame file's target lattice.",
        "A separate mode: no other preprocessing step runs, and switching one on "
        "in the parameter file is refused. Each raster in rotate_back_file_list "
        "is written to write_path as <its name>_rotated_back.tif. A raster at "
        "the frame's cell size goes to the target cell size, any other keeps its "
        "own; the output lattice is anchored at the target origin, so after "
        "rotate_to_linear_feature or rotate_to_data_footprint on a projected DEM "
        "the products land on the source DEM's own pixels. A raster not in the "
        "frame CRS is refused. Vector outputs need no rotating back: they carry "
        "their CRS.",
        group, "switch", ""};

    string_default_map["rotation_frame_fname"] = "";
    help_map["rotation_frame_fname"] = {"string","",
        "The rotation frame file (<stem>_rotation_frame.txt).",
        "Relative paths are taken from read_path. If empty, the frame is rebuilt "
        "from each raster's own CRS and the target is the analysis CRS of the "
        "frame centre on the lattice anchored at (0, 0), with a warning: a "
        "source DEM origin off that lattice cannot be recovered without the "
        "frame file.",
        group, "io", parent};

    string_default_map["rotate_back_file_list"] = "";
    help_map["rotate_back_file_list"] = {"string","",
        "Text file listing the rasters to rotate back, one per line.",
        "Each line is a raster path, optionally followed by a comma and a "
        "resampling method (path,near); use near for categorical rasters "
        "(basins, junctions, masks, lithology). Blank lines and lines starting "
        "with # are skipped. The list and relative raster paths are taken from "
        "read_path.",
        group, "io", parent};

    string_default_map["rotate_back_resampling_method"] = "bilinear";
    help_map["rotate_back_resampling_method"] = {"string","bilinear",
        "Resampling method for list lines that do not give one.",
        "near, bilinear (default), cubic, cubicspline, lanczos, average, mode, "
        "max, min, med, q1, q3, sum.",
        group, "param", parent};

    int_default_map["rotate_back_epsg"] = 0;
    help_map["rotate_back_epsg"] = {"int","0",
        "EPSG code overriding the frame file's target CRS (0: the frame file's).",
        "A CRS other than the frame file's target is gridded on the lattice "
        "anchored at (0, 0), with a warning.",
        group, "param", parent};
}

void declare_true_north_bearing_parameters(
    std::map<std::string, bool>& bool_default_map,
    lsdtt_help_registry&         help_map)
{
    bool_default_map["bearings_relative_to_true_north"] = false;
    help_map["bearings_relative_to_true_north"] = {"bool","false",
        "Write bearings, aspects and orientations clockwise from true north.",
        "Off (default): they are clockwise from grid north (grid up), so in an "
        "oblique frame with the feature along +x, 90 degrees means along the "
        "feature. On: each value is converted with the grid convergence at its "
        "own location (each cell of a raster, each row of a table), which also "
        "removes the up to about 3 degree difference between UTM grid north and "
        "true north. Angles between two directions (junction angles, "
        "deflections, contrasts) are unchanged, and hillshade illumination "
        "always stays relative to grid up. Needs a raster with a CRS.",
        "Orientations", "param", ""};
}

void declare_holder_exponent_parameters(std::map<std::string, int>&         int_default_map,
                                        std::map<std::string, float>&       float_default_map,
                                        std::map<std::string, std::string>& string_default_map,
                                        lsdtt_help_registry&                help_map)
{
    int_default_map["holder_min_window_radius_pixels"] = 1;
    help_map["holder_min_window_radius_pixels"] = {"int","1",
        "Smallest window half-width delta_1 (pixels).",
        "The window is the (2 delta + 1) x (2 delta + 1) square centred on the "
        "cell. Must be >= 1. Must stay at its default when the radii are given "
        "in metres (holder_min_window_radius_metres).",
        "Holder exponent", "param", ""};

    int_default_map["holder_max_window_radius_pixels"] = 16;
    help_map["holder_max_window_radius_pixels"] = {"int","16",
        "Largest window half-width delta_K (pixels).",
        "Must exceed holder_min_window_radius_pixels by at least "
        "holder_n_window_scales - 1. Cells closer than this to a non-periodic "
        "edge lose the largest scales. Must stay at its default when the radii "
        "are given in metres (holder_max_window_radius_metres).",
        "Holder exponent", "param", ""};

    // 0 (the default) = unset. An explicit 0 is the same as unset: parameter
    // files written from a run carry every default, so a re-run from one
    // supplies both keys, and the parser cannot tell a request from the default.
    float_default_map["holder_min_window_radius_metres"] = 0.0f;
    help_map["holder_min_window_radius_metres"] = {"float","0",
        "Smallest window half-width delta_1 in metres; unset (0) = use the pixel radii.",
        "Set together with holder_max_window_radius_metres to give the window "
        "radii in metres, so DEMs of different resolution are compared over the "
        "same physical scales. The holder_n_window_scales radii are spaced "
        "geometrically in metres from the minimum to the maximum, each "
        "converted to pixels with round(radius / dx), where dx is the DEM's x "
        "cell size (the x and y cell sizes must agree to 1e-4 relative), then "
        "forced to distinct increasing integers with the last equal to "
        "round(maximum / dx), as for the pixel radii; so 30 to 480 m on a 30 m "
        "DEM gives the pixel defaults 1, 2, 3, 4, 5, 7, 11, 16. 0 (the default) "
        "means unset; both 0 = the pixel options apply. Otherwise both must be "
        "set, finite and > 0, with the minimum less than the maximum, and "
        "holder_min_window_radius_pixels and holder_max_window_radius_pixels "
        "must stay at their defaults; one set and the other 0 is refused. Once "
        "the DEM is read, a range that rounds to a minimum below 1 pixel, or to "
        "fewer than holder_n_window_scales distinct pixel radii, is refused.",
        "Holder exponent", "param", ""};

    float_default_map["holder_max_window_radius_metres"] = 0.0f;
    help_map["holder_max_window_radius_metres"] = {"float","0",
        "Largest window half-width delta_K in metres; unset (0) = use the pixel radii.",
        "See holder_min_window_radius_metres. 0 (the default) means unset; when "
        "set, must be finite, > 0 and greater than the minimum.",
        "Holder exponent", "param", ""};

    int_default_map["holder_n_window_scales"] = 8;
    help_map["holder_n_window_scales"] = {"int","8",
        "Number of window scales K, spaced geometrically (2 to 16).",
        "Radii are round(delta_1 r^(k-1)) with r = (delta_K/delta_1)^(1/(K-1)), "
        "forced to distinct increasing integers, the last equal to delta_K "
        "(in pixels, or in metres converted to pixels; see "
        "holder_min_window_radius_metres). The defaults give 1, 2, 3, 4, 5, 7, "
        "11, 16. The radii used are printed and recorded in the run summary.",
        "Holder exponent", "param", ""};

    int_default_map["holder_min_valid_scales"] = 4;
    help_map["holder_min_valid_scales"] = {"int","4",
        "Fewest usable scales for a cell to get an alpha (3 to holder_n_window_scales).",
        "Two scales always fit a line exactly, so 3 is the floor.",
        "Holder exponent", "param", ""};

    float_default_map["holder_min_oscillation_metres"] = 1.0e-6f;
    help_map["holder_min_oscillation_metres"] = {"float","1e-06",
        "Oscillation O, or second difference D (metres), at or below which a scale is unusable at a cell.",
        "The floor of both estimators. Flat windows have O = 0 and planes have "
        "D = 0, with no logarithm. The default is a fixed "
        "1e-6 m because the DEM's vertical resolution cannot be read from the "
        "raster; set it to the vertical resolution (e.g. 0.01 for centimetre "
        "DEMs) to keep quantisation steps out of the fit.",
        "Holder exponent", "param", ""};

    string_default_map["holder_estimator_algorithm_choice"] = "oscillation";
    help_map["holder_estimator_algorithm_choice"] = {"string","oscillation",
        "Holder estimator. Allowed values: oscillation, second_difference.",
        "oscillation: O = max z - min z over the square window of each radius "
        "delta, and alpha is the slope of log O against log delta (Kolwankar "
        "and Levy Vehel 2002; Keylock et al.). "
        "second_difference: at each radius delta, D = the largest of "
        "|z(x + delta e) - 2 z(x) + z(x - delta e)| along the row and the "
        "column and half of it along the two diagonals (whose points are "
        "sqrt(2) delta away), and alpha is the slope of log D against log "
        "delta. A linear trend cancels, so curved smooth surfaces give alpha "
        "near 2 wherever they are curved, not only at stationary points, and "
        "planes give D = 0: no usable scale, alpha nodata (counted as cells "
        "below the floor). A scale is skipped when any of its "
        "9 points is nodata or beyond a non-periodic edge, or D <= "
        "holder_min_oscillation_metres. Not in Keylock et al.; noisier than "
        "the oscillation (one lag per direction, not a window extreme).",
        "Holder exponent", "param", ""};
}

void declare_arcmap_d8_flowdirection_input_parameter(
    std::map<std::string, std::string>& string_default_map,
    lsdtt_help_registry&                help_map)
{
    string_default_map["arcmap_d8_flowdirection_fname"] = "";
    help_map["arcmap_d8_flowdirection_fname"] = {"string","",
        "Route on this D8 flow-direction raster instead of steepest descent on the DEM.",
        "ArcMap D8 codes: E=1, SE=2, S=4, SW=8, W=16, NW=32, N=64, NE=128, and 0 for an "
        "outlet (what lsdtt-channel-extraction's write_arcmap_d8_flowdirection_raster and "
        "lsdtt-synthetic-networks' write_arcmap_d8_flowdirection_raster write). Relative "
        "to read_path. It must be on the DEM's grid, and every DEM cell with data needs a "
        "code. The DEM then supplies only the valid cells and the elevations; it is not "
        "filled, because routing no longer depends on it. A step off the grid through an "
        "'o' or 'b' boundary, or into nodata, ends at an outlet; through an 'n' boundary it "
        "is an error; through a 'p' boundary it wraps. A cycle is an error. Empty "
        "(default): steepest-descent routing on the DEM.",
        "Flow routing", "param", ""};
}

void declare_holder_hypsometry_parameters(std::map<std::string, int>&         int_default_map,
                                          std::map<std::string, float>&       float_default_map,
                                          std::map<std::string, std::string>& string_default_map,
                                          lsdtt_help_registry&                help_map)
{
    string_default_map["holder_hypsometry_normalisation_choice"] = "percentile";
    help_map["holder_hypsometry_normalisation_choice"] = {"string","percentile",
        "How z and alpha are normalised to [0, 1]. Allowed values: percentile, min_max.",
        "percentile: (v - lo) / (hi - lo) clamped to [0, 1], with lo and hi the "
        "holder_hypsometry_normalisation_min_percentile and _max_percentile "
        "percentiles of the used cells; resists extreme alpha at edges, flats "
        "and single-cell spikes. min_max: lo and hi are the minimum and maximum "
        "(Keylock et al. 2020, eqs 1-2).",
        "Holder hypsometry", "param", ""};

    float_default_map["holder_hypsometry_normalisation_min_percentile"] = 1.0f;
    help_map["holder_hypsometry_normalisation_min_percentile"] = {"float","1",
        "Lower percentile bound of the percentile normalisation.",
        "Percentiles interpolate linearly between sorted values. Must satisfy 0 <= "
        "min < max <= 100 (checked under either normalisation; ignored by min_max).",
        "Holder hypsometry", "param", ""};

    float_default_map["holder_hypsometry_normalisation_max_percentile"] = 99.0f;
    help_map["holder_hypsometry_normalisation_max_percentile"] = {"float","99",
        "Upper percentile bound of the percentile normalisation.",
        "Must satisfy 0 <= min < max <= 100 (checked under either normalisation; "
        "ignored by min_max).",
        "Holder hypsometry", "param", ""};

    int_default_map["holder_hypsometry_n_bands"] = 0;
    help_map["holder_hypsometry_n_bands"] = {"int","0",
        "Number of equal-count bands of alpha* and of z*; 0 = automatic.",
        "Automatic: N / 8000 (integer division) clamped to 20..500, and at most N, "
        "for N usable cells, so a band holds about 8000 cells (Keylock et al. "
        "used 500 bands on a 2048 x 2048 DEM). A value above N is an error.",
        "Holder hypsometry", "param", ""};
}

void declare_http_request_parameters(std::map<std::string, int>& int_default_map,
                                     lsdtt_help_registry&        help_map)
{
    int_default_map["http_timeout_seconds"] = 60;
    help_map["http_timeout_seconds"] = {"int","60",
        "Maximum seconds for an individual HTTP request.",
        "Bounds how long an unresponsive server can stall the fetch.",
        "Network", "param", ""};

    int_default_map["http_connect_timeout_seconds"] = 15;
    help_map["http_connect_timeout_seconds"] = {"int","15",
        "Maximum seconds to establish a connection.",
        "Keep this short so an offline machine fails promptly.",
        "Network", "param", ""};

    int_default_map["http_max_retry"] = 3;
    help_map["http_max_retry"] = {"int","3",
        "Number of retries on a transient HTTP failure.",
        "Cloud storage occasionally returns 5xx responses; retrying absorbs "
        "those without failing the run.",
        "Network", "param", ""};
}

void declare_fetch_request_limit_parameters(std::map<std::string, int>& int_default_map,
                                            lsdtt_help_registry&        help_map,
                                            const std::string&          service,
                                            const std::string&          group,
                                            bool                        with_max_tiles)
{
    if (with_max_tiles)
    {
        int_default_map["max_tiles"] = 256;
        help_map["max_tiles"] = {"int","256",
            "Refuse a request needing more tiles, source files or service requests than this.",
            "A guard against an accidental continental request, checked before "
            "anything is downloaded. Raise it deliberately for large areas.",
            group, "param", ""};
    }

    int_default_map["request_delay_milliseconds"] = 200;
    help_map["request_delay_milliseconds"] = {"int","200",
        "Pause after every request to " + service + ".",
        "Keeps a large fetch polite to a service that publishes no rate limit.",
        group, "param", ""};
}

void declare_lithology_map_parameters(std::map<std::string, std::string>& string_default_map,
                                      lsdtt_help_registry&                help_map,
                                      const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Lithology input");
    const std::string k_fname = prefixed_parameter_key(prefix, "lithology_fname");

    string_default_map[k_fname] = "";
    help_map[k_fname] = {"string","",
        "Lithology map (in read_path): a polygon vector file or a categorical code raster.",
        "Vectors: any OGR polygon layer (GeoPackage, FlatGeobuf, GeoJSON, Shapefile), e.g. "
        "lsdtt-fetch-lithology output; it is reprojected to the DEM's CRS. Rasters: integer "
        "lithology codes, warped onto the DEM grid with nearest neighbour if not on it already.",
        group, "param", ""};

    const std::string k_source = prefixed_parameter_key(prefix, "lithology_source");
    string_default_map[k_source] = "auto";
    help_map[k_source] = {"string","auto",
        "auto, vector_map or code_raster.",
        "auto decides from the file extension (.tif, .tiff, .asc, .bil, .img, .vrt, .flt, .nc "
        "are rasters).",
        group, "param", ""};

    const std::string k_layer = prefixed_parameter_key(prefix, "lithology_layer_name");
    string_default_map[k_layer] = "";
    help_map[k_layer] = {"string","",
        "Vector layer to read. Empty (default) = the first layer.", "",
        group, "param", "lithology_fname"};

    const std::string k_field = prefixed_parameter_key(prefix, "lithology_field_name");
    string_default_map[k_field] = "lith_primary";
    help_map[k_field] = {"string","lith_primary",
        "Attribute of the vector layer that holds the lithology.",
        "Each distinct value is a lithologic unit unless lithology_crosswalk_fname groups them. "
        "lith_primary is the first lithology of each unit in lsdtt-fetch-lithology output; "
        "name (the map unit) or lith_class group more finely or more coarsely. Units are "
        "numbered within a run; compare runs by unit name.",
        group, "param", "lithology_fname"};

    const std::string k_cw = prefixed_parameter_key(prefix, "lithology_crosswalk_fname");
    string_default_map[k_cw] = "";
    help_map[k_cw] = {"string","",
        "Optional CSV (in read_path) with columns value,code[,name] mapping map values to units.",
        "When given, every map value present must be in it. Use it to group many map values "
        "into a few units; the optional name column names each code (else the values joined "
        "with '; ').",
        group, "param", "lithology_fname"};
}

void declare_write_lithology_code_raster_parameter(std::map<std::string, bool>& bool_default_map,
                                                   lsdtt_help_registry&         help_map,
                                                   const std::string&           prefix)
{
    const std::string group = prefixed_group_label(prefix, "Output");
    const std::string k = prefixed_parameter_key(prefix, "write_lithology_code_raster");
    bool_default_map[k] = true;
    help_map[k] = {"bool","true",
        "Write the lithologic unit code of every pixel.",
        "Output: <write_fname>_lithology_code.tif.", group, "switch", ""};
}

void declare_channel_region_parameters(std::map<std::string, std::string>& string_default_map,
                                       lsdtt_help_registry&                help_map,
                                       const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Channel region input");
    const std::string k_fname = prefixed_parameter_key(prefix, "channel_region_fname");

    string_default_map[k_fname] = "";
    help_map[k_fname] = {"string","",
        "Region map (in read_path): a polygon vector file or an integer code raster.",
        "User-drawn regions such as physiographic provinces, used to group channel statistics "
        "by region. Vectors: any OGR polygon layer, reprojected to the DEM's CRS. Rasters: "
        "integer region codes, warped onto the DEM grid with nearest neighbour if not on it "
        "already. Empty (default) = no region grouping.",
        group, "param", ""};

    const std::string k_source = prefixed_parameter_key(prefix, "channel_region_source");
    string_default_map[k_source] = "auto";
    help_map[k_source] = {"string","auto",
        "auto, vector_map or code_raster.",
        "auto decides from the file extension (.tif, .tiff, .asc, .bil, .img, .vrt, .flt, .nc "
        "are rasters).",
        group, "param", "channel_region_fname"};

    const std::string k_layer = prefixed_parameter_key(prefix, "channel_region_layer_name");
    string_default_map[k_layer] = "";
    help_map[k_layer] = {"string","",
        "Vector layer to read. Empty (default) = the first layer.", "",
        group, "param", "channel_region_fname"};

    const std::string k_field = prefixed_parameter_key(prefix, "channel_region_field_name");
    string_default_map[k_field] = "";
    help_map[k_field] = {"string","",
        "Attribute of the vector layer whose values name the regions.",
        "Required for a vector map; each distinct value is one region. Ignored for a code "
        "raster.",
        group, "param", "channel_region_fname"};
}

void declare_lithology_ksn_summary_parameters(std::map<std::string, float>&       float_default_map,
                                              std::map<std::string, int>&         int_default_map,
                                              std::map<std::string, std::string>& string_default_map,
                                              lsdtt_help_registry&                help_map,
                                              const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Lithology summaries");

    const std::string k_buffer = prefixed_parameter_key(prefix, "lithology_contact_buffer_metres");
    float_default_map[k_buffer] = 0.0f;
    help_map[k_buffer] = {"float","0.0",
        "Exclude channel nodes closer than this to a mapped lithologic contact from the "
        "per-unit k_sn statistics.",
        "Excluded nodes are still written, flagged near_contact = 1. 0 keeps every node. "
        "Mapped contacts carry a positional error of about 0.5 mm at map scale (about 125 m "
        "at 1:250,000).",
        group, "param", "lithology_fname"};

    const std::string k_min_reach = prefixed_parameter_key(prefix, "lithology_min_reach_pixels");
    int_default_map[k_min_reach] = 10;
    help_map[k_min_reach] = {"int","10",
        "Minimum number of channel nodes for a lithologic reach to enter the per-unit "
        "statistics.",
        "A lithologic reach is a run of channel nodes in one unit on one branch. It must also "
        "span a chi interval greater than 0.",
        group, "param", "lithology_fname"};

    const std::string k_cluster = prefixed_parameter_key(prefix, "lithology_bootstrap_cluster");
    string_default_map[k_cluster] = "reach";
    help_map[k_cluster] = {"string","reach",
        "Resampling unit of the bootstrap interval of the per-unit median k_sn: reach or basin.",
        "reach resamples lithologic reaches within a unit; basin resamples whole basins. "
        "Reaches on one trunk channel are correlated, so the reach interval is a lower bound "
        "on the uncertainty.",
        group, "param", "lithology_fname"};
}

void declare_lithology_network_summary_parameters(std::map<std::string, float>& float_default_map,
                                                  lsdtt_help_registry&          help_map,
                                                  const std::string&            prefix)
{
    const std::string group = prefixed_group_label(prefix, "Lithology summaries");
    const std::string k = prefixed_parameter_key(prefix, "lithology_min_majority_fraction");
    float_default_map[k] = 0.8f;
    help_map[k] = {"float","0.8",
        "Minimum fraction of a channel link or junction arm in its majority lithologic unit "
        "for it to count as that unit.",
        "The fraction is length-weighted over the sampled nodes. No record is dropped: links "
        "below it form the group 'mixed (<x% one unit)' and junctions whose arms fall short "
        "the group 'arms disagree'; both are summarised but left out of every comparison "
        "(never compared, never part of 'rest'). Every record keeps its majority unit and "
        "fraction in the per-record columns.",
        group, "param", "lithology_fname"};
}

void declare_lithology_bootstrap_parameters(std::map<std::string, int>& int_default_map,
                                            lsdtt_help_registry&        help_map,
                                            const std::string&          prefix)
{
    const std::string group = prefixed_group_label(prefix, "Lithology summaries");

    const std::string k_reps = prefixed_parameter_key(prefix, "lithology_bootstrap_replicates");
    int_default_map[k_reps] = 1000;
    help_map[k_reps] = {"int","1000",
        "Number of bootstrap replicates for the per-unit confidence intervals.",
        "0 = no bootstrap; the interval columns are written as NaN.",
        group, "param", "lithology_fname"};

    const std::string k_seed = prefixed_parameter_key(prefix, "lithology_bootstrap_random_seed");
    int_default_map[k_seed] = 5489;
    help_map[k_seed] = {"int","5489",
        "Random seed for the per-unit bootstrap.",
        "lsdtt-chi-analysis: each m/n gets its own std::mt19937_64 from "
        "seed_seq{seed, round(m/n * 10000)}, so an interval does not depend on the other m/n "
        "values in the list. lsdtt-channel-network-analysis: one std::mt19937_64 per run. A "
        "fixed seed reproduces the intervals. Same default as bootstrap_random_seed.",
        group, "param", "lithology_fname"};
}

void declare_stream_power_n_values_parameter(std::map<std::string, std::string>& string_default_map,
                                             lsdtt_help_registry&                help_map,
                                             const std::string&                  prefix)
{
    const std::string k = prefixed_parameter_key(prefix, "stream_power_n_values");
    string_default_map[k] = "1";
    help_map[k] = {"string", "1",
        "Slope exponent(s) n of the stream power law E = K A^m S^n, a comma list (e.g. 1,2).",
        "Used by write_relative_erodibility and the erodibility calibration (erosion_rate_fname): "
        "each n gives its own rows, with m = (m/n) n for the m/n of the chi run. Every value must "
        "be > 0. Replaces relative_erodibility_n_values (still accepted, with a warning).",
        prefixed_group_label(prefix, "Stream power"), "param", ""};
}

void declare_erosion_rate_input_parameters(std::map<std::string, float>&       float_default_map,
                                           std::map<std::string, std::string>& string_default_map,
                                           lsdtt_help_registry&                help_map,
                                           const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Erosion-rate samples");
    const std::string dep = "erosion_rate_fname";
    auto str = [&](const char* key, const char* def, const char* text, const char* guidance,
                   const char* depends) {
        const std::string k = prefixed_parameter_key(prefix, key);
        string_default_map[k] = def;
        help_map[k] = {"string", def, text, guidance, group, "param", depends};
    };

    str("erosion_rate_fname", "",
        "Basin-averaged erosion-rate samples: a CSV with latitude/longitude (EPSG:4326) or an "
        "OGR point layer in any CRS. Empty = off.",
        "One row per sample: the basin outlet, the erosion rate and its 1-sigma uncertainty, "
        "optionally the reported drainage area. lsdtt-fetch-erosion-rates writes this format "
        "from OCTOPUS.",
        "");
    str("erosion_rate_layer_name", "", "Layer of a vector erosion-rate file.",
        "Empty takes the only (or first) layer. Not used for CSV.", dep.c_str());
    str("erosion_rate_sample_id_column", "sample_id", "Column holding the sample identifier.",
        "When the column is missing or a value is blank the sample is called row_<n> (n counts "
        "data rows from 1).", dep.c_str());
    str("erosion_rate_latitude_column", "latitude", "CSV column holding the outlet latitude.",
        "WGS84 decimal degrees. Not used for vector input.", dep.c_str());
    str("erosion_rate_longitude_column", "longitude", "CSV column holding the outlet longitude.",
        "WGS84 decimal degrees. Not used for vector input.", dep.c_str());
    str("erosion_rate_column", "erosion_rate", "Column holding the basin-averaged erosion rate.",
        "In the units of erosion_rate_units. A missing column is an error.", dep.c_str());
    str("erosion_rate_uncertainty_column", "erosion_rate_uncertainty",
        "Column holding the 1-sigma uncertainty of the erosion rate.",
        "Same units as the rate. A missing column is an error; a blank or non-positive value "
        "marks that sample missing_uncertainty.", dep.c_str());
    str("erosion_rate_units", "",
        "Units of the erosion rate and its uncertainty (required, no default): mm_per_kyr, "
        "m_per_myr, cm_per_kyr, mm_per_yr or m_per_yr.",
        "mm_per_kyr equals m_per_myr (1e-6 m/yr). Mass fluxes (g cm^-2 yr^-1) are refused: "
        "divide by the rock density first. When the file has an erosion_rate_units column every "
        "row must agree with this parameter.", dep.c_str());
    str("erosion_rate_reported_area_column", "reported_area_km2",
        "Column holding each sample's reported drainage area in km^2.",
        "Used for area-matched snapping and the DEM-vs-reported area check. Empty, or a column "
        "not in the file, skips both.", dep.c_str());
    (void)float_default_map;   // the float keys moved to declare_sample_basin_parameters
}

void declare_erodibility_calibration_parameters(std::map<std::string, bool>&        bool_default_map,
                                                std::map<std::string, int>&         int_default_map,
                                                std::map<std::string, float>&       float_default_map,
                                                std::map<std::string, std::string>& string_default_map,
                                                lsdtt_help_registry&                help_map,
                                                const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Erodibility calibration");
    const std::string dep = "erosion_rate_fname";
    auto str = [&](const char* key, const char* def, const char* text, const char* guidance) {
        const std::string k = prefixed_parameter_key(prefix, key);
        string_default_map[k] = def;
        help_map[k] = {"string", def, text, guidance, group, "param", dep};
    };
    auto integer = [&](const char* key, int def, const char* text, const char* guidance) {
        const std::string k = prefixed_parameter_key(prefix, key);
        int_default_map[k] = def;
        help_map[k] = {"int", std::to_string(def), text, guidance, group, "param", dep};
    };
    auto flt = [&](const char* key, float def, const char* def_text, const char* text,
                   const char* guidance) {
        const std::string k = prefixed_parameter_key(prefix, key);
        float_default_map[k] = def;
        help_map[k] = {"float", def_text, text, guidance, group, "param", dep};
    };
    auto flag = [&](const char* key, bool def, const char* text, const char* guidance) {
        const std::string k = prefixed_parameter_key(prefix, key);
        bool_default_map[k] = def;
        help_map[k] = {"bool", def ? "true" : "false", text, guidance, group, "param", dep};
    };

    str("erosion_rate_ksn_statistic", "reach_median",
        "Basin k_sn that drives the calibration: reach_median, chi_z_slope or segment_median.",
        "reach_median is the median k_sn of the basin's qualifying reaches (split at "
        "confluences only), with a bootstrap interval. The others are written as diagnostics "
        "either way.");
    integer("erosion_rate_min_reaches_per_basin", 5,
            "Minimum qualifying reaches for a basin to enter the calibration.",
            "Basins with fewer are written with status too_few_reaches and enter no fit.");
    flag("erosion_rate_fit_n", true, "Fit n and K together (York regression of ln E on ln k_sn).",
         "Attempted only with enough independent basin groups and a wide enough k_sn range; "
         "K at each fixed n is always written.");
    integer("erosion_rate_min_groups_for_n_fit", 8,
            "Minimum independent basin groups for fitting n.",
            "Nested basins form one group. Below this only K at fixed n is reported.");
    flt("erosion_rate_min_ksn_range_ratio", 2.0f, "2.0",
        "Minimum max/min k_sn ratio over the used basins for fitting n.", "");
    flt("erosion_rate_mono_lithology_min_area_fraction", 0.8f, "0.8",
        "Minimum area fraction of a basin's dominant unit for the basin to count as "
        "mono-lithologic.", "Needs lithology_fname.");
    integer("erosion_rate_min_unit_reaches_per_basin", 3,
            "Minimum qualifying lithologic reaches of a unit in a basin for the unit-in-basin "
            "estimate.", "Needs lithology_fname.");
    str("erosion_rate_unit_k_methods", "mono,unit_in_basin",
        "Per-unit K estimators, comma separated: mono, unit_in_basin.", "Needs lithology_fname.");
    str("erosion_rate_property_table_method", "unit_in_basin",
        "Per-unit estimator written to the draft lithology property table.",
        "Needs lithology_fname.");
    flt("erosion_rate_systematic_relative_uncertainty", 0.0f, "0",
        "Relative systematic uncertainty of every erosion rate (e.g. the production-rate "
        "term), added to the K interval in quadrature.", "0 adds nothing.");
    integer("erosion_rate_bootstrap_replicates", 1000,
            "Bootstrap replicates of the calibration intervals.", "0 = no intervals.");
    integer("erosion_rate_bootstrap_random_seed", 5489,
            "Seed of the calibration bootstrap.",
            "One stream per m/n, separate from the k_sn summary and relative-erodibility "
            "streams.");
    flag("write_erodibility_calibration_basin_polygons", true,
         "Write the sample basins as polygons (write_vector_format).",
         "For checking the snapping against the published basins in a GIS.");
    flag("write_erodibility_calibration_property_table", true,
         "Write a draft lithology property table from the per-unit K.",
         "Needs lithology_fname.");
}


void declare_sample_basin_snap_parameters(std::map<std::string, float>&       float_default_map,
                                          std::map<std::string, std::string>& string_default_map,
                                          lsdtt_help_registry&                help_map,
                                          const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Sample basins");
    const std::string k_method = prefixed_parameter_key(prefix, "sample_basin_snapping_method");
    string_default_map[k_method] = "reported_area";
    help_map[k_method] = {"string", "reported_area",
        "How a sample point is snapped to the channel network: reported_area, expanding_square, "
        "downstream, largest_area or none.",
        "The search starts at the sample's own pixel. reported_area takes the nearest channel cell "
        "whose drainage area is within sample_basin_area_mismatch_tolerance of the sample's "
        "reported area, else the cell closest in area; without a reported area (always the case "
        "for cosmogenic samples) it is expanding_square, the nearest channel cell. largest_area "
        "takes the cell with the most contributing pixels within the search radius. In "
        "lsdtt-chi-analysis it replaces erosion_rate_snapping_method (still accepted, with a "
        "warning). Choosing a method, the sample statuses, and complete basins: "
            + points_to_basins_url(),
        group, "param", ""};
    const std::string k_radius = prefixed_parameter_key(prefix, "sample_basin_snap_max_search_radius_metres");
    float_default_map[k_radius] = 300.0f;
    help_map[k_radius] = {"float", "300",
        "Search radius for snapping a sample, in metres.",
        "Converted to pixels with the cell size and rounded up, so a parameter file stays valid "
        "across resolutions. In lsdtt-chi-analysis it replaces erosion_rate_snap_max_distance_metres "
        "(still accepted, with a warning).",
        group, "param", ""};
}

void declare_sample_snap_pixels_parameter(std::map<std::string, int>& int_default_map,
                                          lsdtt_help_registry&        help_map,
                                          const std::string&          prefix)
{
    const std::string k = prefixed_parameter_key(prefix, "sample_snap_max_search_radius_pixels");
    int_default_map[k] = -1;
    help_map[k] = {"int", "-1",
        "Deprecated: use sample_basin_snap_max_search_radius_metres. The sample snap radius in "
        "pixels; -1 = not set.",
        "When set (>= 0) it is used as it is in place of the radius in metres, with a warning. "
        "Kept so existing parameter files give the same snaps.",
        prefixed_group_label(prefix, "Sample basins"), "param", ""};
}

void declare_sample_basin_parameters(std::map<std::string, int>&         int_default_map,
                                     std::map<std::string, float>&       float_default_map,
                                     std::map<std::string, std::string>& string_default_map,
                                     lsdtt_help_registry&                help_map,
                                     const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Sample basins");
    auto str = [&](const char* key, const char* def, const char* text, const char* guidance) {
        const std::string k = prefixed_parameter_key(prefix, key);
        string_default_map[k] = def;
        help_map[k] = {"string", def, text, guidance, group, "param", ""};
    };
    auto integer = [&](const char* key, int def, const char* text, const char* guidance) {
        const std::string k = prefixed_parameter_key(prefix, key);
        int_default_map[k] = def;
        help_map[k] = {"int", std::to_string(def), text, guidance, group, "param", ""};
    };
    auto flt = [&](const char* key, float def, const char* def_text, const char* text,
                   const char* guidance) {
        const std::string k = prefixed_parameter_key(prefix, key);
        float_default_map[k] = def;
        help_map[k] = {"float", def_text, text, guidance, group, "param", ""};
    };

    declare_sample_basin_snap_parameters(float_default_map, string_default_map, help_map, prefix);
    flt("sample_basin_area_mismatch_tolerance", 1.25f, "1.25",
        "Ratio tolerance (> 1) between the DEM drainage area and the reported area.",
        "A basin with A_dem / A_reported outside [1/tol, tol] has area_check mismatch. Also the "
        "matching tolerance of reported_area snapping. Replaces "
        "erosion_rate_area_mismatch_tolerance (still accepted, with a warning).");
    str("sample_basin_area_mismatch_action", "exclude",
        "What a basin with an area mismatch does: exclude (status area_mismatch, kept out of the "
        "nesting and of every fit) or flag (kept, area_check mismatch).",
        "Replaces erosion_rate_area_mismatch_action (still accepted, with a warning).");
    str("sample_basin_nesting_policy", "keep",
        "Nested sample basins: keep, outermost or innermost.",
        "keep uses all basins (nesting groups are recorded, and are the bootstrap clusters of the "
        "erodibility calibration); outermost keeps only basins nested in no other sample; "
        "innermost only basins containing no other sample. Replaces erosion_rate_nested_basins "
        "(still accepted, with a warning).");
    integer("sample_basin_coarse_coordinate_decimals", -1,
            "Snap samples with coarse coordinates within a wider radius: a sample whose latitude "
            "or longitude, as written in a CSV, has at most this many decimal places. -1 = off.",
            "Such a sample is snapped within "
            "sample_basin_coarse_coordinate_snap_max_search_radius_metres, every other one within "
            "sample_basin_snap_max_search_radius_metres; area matching applies either way. The "
            "precision of a vector layer's coordinates is unknown, so its samples always use the "
            "normal radius.");
    flt("sample_basin_coarse_coordinate_snap_max_search_radius_metres", 2000.0f, "2000",
        "Search radius in metres for samples with coarse coordinates.",
        "Used only when sample_basin_coarse_coordinate_decimals >= 0. Converted to pixels with "
        "the cell size and rounded up.");
    integer("sample_basin_min_reach_pixels", 10,
            "Minimum channel nodes for a basin reach to qualify for the basin k_sn.",
            "Reaches run between confluences, sources and the outlet. Replaces "
            "erosion_rate_min_reach_pixels (still accepted, with a warning).");
}

void declare_sample_points_input_parameters(std::map<std::string, bool>&        bool_default_map,
                                            std::map<std::string, std::string>& string_default_map,
                                            lsdtt_help_registry&                help_map,
                                            const std::string&                  prefix)
{
    const std::string group = prefixed_group_label(prefix, "Sample points");
    const std::string dep = "sample_points_fname";
    auto str = [&](const char* key, const char* def, const char* text, const char* guidance,
                   const char* depends) {
        const std::string k = prefixed_parameter_key(prefix, key);
        string_default_map[k] = def;
        help_map[k] = {"string", def, text, guidance, group, "param", depends};
    };
    auto flag = [&](const char* key, bool def, const char* text, const char* guidance) {
        const std::string k = prefixed_parameter_key(prefix, key);
        bool_default_map[k] = def;
        help_map[k] = {"bool", def ? "true" : "false", text, guidance, group, "param", dep};
    };

    str("sample_points_fname", "",
        "Sample points (e.g. gauges) for the sample-basin table: a CSV with latitude/longitude "
        "(EPSG:4326) or an OGR point layer in any CRS. Empty = off.",
        "One row per sample: an outlet and optionally its reported drainage area; no erosion "
        "rate. Each sample is snapped, its basin delineated and checked against the reported "
        "area, and the samples are nested (sample_basin_* parameters).",
        "");
    str("sample_points_layer_name", "", "Layer of a vector sample-points file.",
        "Empty takes the only (or first) layer. Not used for CSV.", dep.c_str());
    str("sample_points_id_columns", "sample_id",
        "Comma list of the columns that identify a sample (e.g. dataset,gauge_id).",
        "Each is read as text and written verbatim as its own output column, so leading zeros "
        "survive. A column not in the file is an error.", dep.c_str());
    str("sample_points_latitude_column", "latitude", "CSV column holding the sample latitude.",
        "WGS84 decimal degrees. Not used for vector input.", dep.c_str());
    str("sample_points_longitude_column", "longitude", "CSV column holding the sample longitude.",
        "WGS84 decimal degrees. Not used for vector input.", dep.c_str());
    str("sample_points_reported_area_column", "reported_area_km2",
        "Column holding each sample's reported drainage area in km^2.",
        "Used for area-matched snapping, the DEM-vs-reported area check and too_small_for_dem "
        "(a reported area below threshold_contributing_pixels pixels is not snapped). Empty, or "
        "a column not in the file, skips all three.", dep.c_str());
    str("sample_points_passthrough_columns", "",
        "Comma list of columns copied verbatim to <write_fname>_sample_basins.csv.",
        "A column not in the file is an error.", dep.c_str());
    flag("write_sample_basin_ksn_tables", true,
         "Write the basin k_sn of every ok sample per m/n (<write_fname>_sample_basins_ksn_mn_*.csv).",
         "Each sample outlet gets its own chi network and fit, as in the erodibility calibration; "
         "fit_chi_networks is not needed. Reaches qualify with sample_basin_min_reach_pixels.");
    flag("write_sample_basin_polygons", true,
         "Write the complete sample basins as polygons (write_vector_format).",
         "<write_fname>_sample_basins.<fgb|gpkg>, for checking the snapping in a GIS.");
}


void declare_dams_input_parameters(std::map<std::string, float>&       float_default_map,
                                   std::map<std::string, std::string>& string_default_map,
                                   lsdtt_help_registry&                help_map)
{
    const std::string group = "Dams";
    auto str = [&](const char* key, const char* def, const char* text, const char* guidance, const char* depends) {
        string_default_map[key] = def;
        help_map[key] = {"string", def, text, guidance, group, "param", depends};
    };
    str("dams_fname", "",
        "Dam points, to measure the dams upstream of each sample (sample_points_fname). Empty = off.",
        "Built for the barriers layer of the Global Dam Watch database v1.0 "
        "(doi:10.6084/m9.figshare.25988293), whose column names are the defaults; any point layer "
        "or CSV (EPSG:4326) with a catchment area and a capacity will do. Dams marked planned, "
        "under construction, removed, destroyed, replaced or subsumed (TIMELINE) are left out. "
        "Adds to <write_fname>_sample_basins.csv the number of dams, their storage as a depth over "
        "the basin, the largest dam and the part of the basin that drains through a dam, and writes "
        "<write_fname>_sample_basins_dams.csv, one row per dam per basin. No basin is excluded.",
        "sample_points_fname");
    str("dams_layer_name", "", "Layer of a vector dams file.",
        "Empty takes the only (or first) layer. Not used for CSV.", "dams_fname");
    str("dams_id_column", "GDW_ID", "Column that identifies a dam.", "", "dams_fname");
    str("dams_catchment_area_column", "CATCH_SKM", "Column holding the catchment area of each dam in km^2.",
        "Used to move the dam onto the right channel. A value <= 0 is missing.", "dams_fname");
    str("dams_capacity_column", "CAP_MCM", "Column holding the storage capacity of each dam in million m^3.",
        "A value <= 0 is missing: the dam is counted in n_dams_unknown_capacity and adds no storage.",
        "dams_fname");
    str("dams_latitude_column", "latitude", "CSV column holding the dam latitude.",
        "WGS84 decimal degrees. Not used for vector input.", "dams_fname");
    str("dams_longitude_column", "longitude", "CSV column holding the dam longitude.",
        "WGS84 decimal degrees. Not used for vector input.", "dams_fname");
    float_default_map["dams_snap_max_search_radius_metres"] = 1000.0f;
    help_map["dams_snap_max_search_radius_metres"] = {"float", "1000.0",
        "How far (m) a dam may be moved to the channel with its catchment area.",
        "Global Dam Watch points are on a grid of about 460 m. A dam with no such channel in reach "
        "stays where its point is and is counted in n_dams_unmatched.",
        group, "param", "dams_fname"};
    float_default_map["dams_area_mismatch_tolerance"] = 1.5f;
    help_map["dams_area_mismatch_tolerance"] = {"float", "1.5",
        "Largest ratio between a dam's catchment area and the DEM drainage area of its channel pixel.",
        "Must be > 1.", group, "param", "dams_fname"};
}


void declare_water_line_gap_bridging_parameters(std::map<std::string, float>& float_default_map,
                                                std::map<std::string, bool>&  bool_default_map,
                                                lsdtt_help_registry&          help_map,
                                                const std::string&            group,
                                                const std::string&            parent)
{
    float_default_map["max_gap_length_metres"] = 25.0f;
    help_map["max_gap_length_metres"] = {"float","25.0",
        "Maximum ROAD-crossing bridge length (m); longer road gaps are rejected.",
        "Roads are narrow, but raise for wide / dual-carriageway crossings or "
        "wide verges where a true crossing gap exceeds the default.",
        group, "param", parent};

    float_default_map["max_nonroad_gap_metres"] = 30.0f;
    help_map["max_nonroad_gap_metres"] = {"float","30.0",
        "Maximum bridge length (m) for gaps NOT associated with a road.",
        "Fills digitising breaks regardless of roads. The STRICT facing/heading "
        "gates still apply, so genuine headwaters and parallel streams are not "
        "joined. Set 0 to disable non-road bridging.",
        group, "param", parent};

    float_default_map["max_facing_angle_degrees"] = 45.0f;
    help_map["max_facing_angle_degrees"] = {"float","45.0",
        "Strict tier: max angle (deg) EACH tip's tangent may deviate from the "
        "line to its partner. Used for non-road gaps.",
        "Both tips must point toward each other across the gap.",
        group, "param", parent};

    float_default_map["max_heading_misalignment_degrees"] = 50.0f;
    help_map["max_heading_misalignment_degrees"] = {"float","50.0",
        "Strict tier: max deviation from anti-parallel (deg) between the two "
        "tips' tangents. Used for non-road gaps.",
        "A true continuation has the two outward tangents ~opposite (180 deg). "
        "Suppresses bridges between parallel unrelated streams.",
        group, "param", parent};

    float_default_map["road_max_facing_angle_degrees"] = 60.0f;
    help_map["road_max_facing_angle_degrees"] = {"float","60.0",
        "Road tier: a road-associated bridge only needs AT LEAST ONE tip to "
        "face within this angle (no heading constraint).",
        "The channel kinks at a road crossing so the dangling tip's own tangent "
        "is often unreliable; the partner across the road faces well.",
        group, "param", parent};

    float_default_map["tangent_fit_length_metres"] = 15.0f;
    help_map["tangent_fit_length_metres"] = {"float","15.0",
        "Inward arc length (m) used to estimate each tip's outward tangent.",
        "Longer values smooth over digitising wiggle near the tip.",
        group, "param", parent};

    float_default_map["road_intersection_tolerance_metres"] = 10.0f;
    help_map["road_intersection_tolerance_metres"] = {"float","10.0",
        "Road-association distance (m): a bridge is 'road-associated' if its "
        "connector comes within this distance of a road centreline.",
        "Covers staggered severances where the stub ends sit a few metres off "
        "the road. Uses segment-to-segment distance, not just a midpoint test.",
        group, "param", parent};

    bool_default_map["require_mutual_best"] = true;
    help_map["require_mutual_best"] = {"bool","true",
        "Require each tip to be the other's best partner before bridging.",
        "Strongly suppresses spurious bridges; disable only to be more inclusive.",
        group, "param", parent};
}

} // namespace lsdtt
