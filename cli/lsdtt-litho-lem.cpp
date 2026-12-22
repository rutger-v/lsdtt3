// lsdtt-litho-lem.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Rutger Vervoordeldonk
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// lsdtt-litho-lem
//
// A small transient landscape-evolution model over 3D lithology. It combines
// D8 or D-infinity fluvial incision, linear ADI hillslope diffusion and uniform
// uplift (as lsdtt-advection-diffusion), with an erodibility K and a hillslope
// diffusivity D that come from the rock exposed at the surface. The ADI faces
// between pixels take the harmonic mean of the two pixels' D.
//
// The geology is a stratigraphic potential field phi(x, y, z) at t = 0, built
// from a structure CSV (flat layers deformed by planar and folded steps), cut
// into units by a units CSV (contact levels, K and D per unit). See
// lsdtt_potential_lithology_cpu.hpp and lsdtt_potential_stratigraphy_cpu.hpp.
//
// The run tracks the cumulative rock uplift Uc of every pixel. The rock at the
// surface zeta sat at zeta - Uc at t = 0, which is where the geology is queried.
//
// Workflow:
//   1. Parse and validate the parameter file
//   2. Read the geology (units and structure CSVs)
//   3. Generate the red-noise initial surface, load a grid, or resume
//   4. Fill the initial surface and apply baselevel boundaries
//   5. Enter the fixed-timestep loop
//      a. K and D from the rock at the surface (phi at zeta - Uc)
//      b. Uplift, flow routing, fluvial incision, ADI hillslope diffusion and
//         baselevel restoration (run_lem_step)
//      c. Add the step's uplift to the cumulative uplift
//      d. Write scheduled outputs
//   6. Write final elevation, geology rasters and statistics
// -----------------------------------------------------------------------------

#include <algorithm>
#include <iomanip>
#include <fstream>
#include <cstdio>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <filesystem>
#include <regex>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../src/core/lsdtt_common_parameters.hpp"
#include "../src/core/lsdtt_data_loader.hpp"
#include "../src/core/lsdtt_param_parser.hpp"
#include "../src/core/lsdtt_run_record.hpp"
#include "../src/cpu/lsdtt_lem_cpu.hpp"
#include "../src/cpu/lsdtt_flowgraph_cpu.hpp"
#include "../src/cpu/lsdtt_flowinfo_cpu.hpp"
#include "../src/cpu/lsdtt_potential_lithology_cpu.hpp"
#include "../src/cpu/lsdtt_potential_stratigraphy_cpu.hpp"
#include "../src/cpu/lsdtt_raster_cpu.hpp"
#include "../src/cpu/lsdtt_raster_flow_preprocessing_cpu.hpp"
#include "../src/cpu/lsdtt_raster_synthetic_surfaces_cpu.hpp"
#include "../src/cpu/lsdtt_raster_surface_metrics_cpu.hpp"

namespace
{
// -----------------------------------------------------------------------------
// Helper functions
// -----------------------------------------------------------------------------
const std::string k_status  = "experimental";
const std::string k_citation = lsdtt::lsdtt3_citation_url();
const std::string k_tool_name = "lsdtt-litho-lem";

void print_banner()
{
    std::cout
        << "============================================================\n"
        << "|| Welcome to lsdtt-litho-lem                             ||\n"
        << "|| A transient landscape-evolution model over 3D          ||\n"
        << "|| lithology: planar and folded strata set K and D        ||\n"
        << "|| Part of lsdtt3                                         ||\n"
        << "============================================================\n"
        << "|| -v or --version    : full lsdtt3 release version       ||\n"
        << "|| -h                  : help explaining the parameters    ||\n"
        << "|| -c                  : citation                         ||\n"
        << "============================================================\n"
        << "|| Docs : " << lsdtt::lsdtt3_cli_documentation_url(k_tool_name) << "\n"
        << "============================================================\n\n";
}

void require(bool condition, const std::string& message)
{
    if (!condition) throw std::runtime_error(message);
}

std::pair<std::string, int> find_latest_intermediate(
    const std::string& directory, const std::string& prefix)
{
    namespace fs = std::filesystem;
    const std::regex pattern(
        "^" + prefix + "_model_iteration_([0-9]+)\\.tif$");
    int latest = -1;
    std::string latest_path;
    std::error_code error;
    if (!fs::is_directory(directory, error)) return {latest_path, latest};
    for (const auto& entry : fs::directory_iterator(directory, error))
    {
        if (error || !entry.is_regular_file()) continue;
        std::smatch match;
        const std::string filename = entry.path().filename().string();
        if (std::regex_match(filename, match, pattern))
        {
            const int iteration = std::stoi(match[1].str());
            if (iteration > latest)
            {
                latest = iteration;
                latest_path = entry.path().string();
            }
        }
    }
    return {latest_path, latest};
}

class stdout_silencer
{
public:
    stdout_silencer() : previous_(std::cout.rdbuf(sink_.rdbuf())) {}
    ~stdout_silencer() { std::cout.rdbuf(previous_); }

private:
    std::streambuf* previous_;
    std::ostringstream sink_;
};

// A list of coordinates: numbers separated by commas. Empty
// gives an empty list.
std::vector<double> parse_coordinate_list(const std::string& text, const std::string& name)
{
    std::vector<double> out;
    std::string token;
    std::istringstream in(text);
    while (std::getline(in, token, ','))
    {
        std::istringstream words(token);
        std::string word;
        while (words >> word)
        {
            std::size_t used = 0;
            double v = 0.0;
            try { v = std::stod(word, &used); } catch (const std::exception&) { used = 0; }
            require(used == word.size() && std::isfinite(v),
                    name + ": '" + word + "' is not a number (give a comma-separated list such as 250,500,750)");
            out.push_back(v);
        }
    }
    return out;
}

// Shortest decimal form of a coordinate for a file name (505, 10.5, 713455).
std::string coordinate_label(double v)
{
    std::ostringstream o;
    o << std::setprecision(12) << v;
    return o.str();
}

std::string xml_escape(const std::string& s)
{
    std::string out;
    for (char c : s)
    {
        switch (c)
        {
            case '&':  out += "&amp;";  break;
            case '<':  out += "&lt;";   break;
            case '>':  out += "&gt;";   break;
            case '"':  out += "&quot;"; break;
            case '\'': out += "&apos;"; break;
            default:   out += c;
        }
    }
    return out;
}

std::string csv_quote(const std::string& s)
{
    std::string out = "\"";
    for (char c : s) out += (c == '"') ? std::string("\"\"") : std::string(1, c);
    return out + "\"";
}

// A distinct colour per unit code (cycles after twelve units).
std::string unit_colour(std::size_t code)
{
    static const char* palette[] = {
        "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b",
        "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#aec7e8", "#ffbb78"};
    return palette[code % (sizeof(palette) / sizeof(palette[0]))];
}

// A QGIS style file for a unit code raster: a paletted renderer whose labels are
// the unit names. QGIS loads <raster>.qml automatically when the raster is
// opened, so the raster displays as a map of unit names.
void write_unit_qml(const std::string& raster_path, const std::vector<std::string>& names)
{
    const std::size_t dot = raster_path.find_last_of('.');
    const std::string path = raster_path.substr(0, dot) + ".qml";
    std::ofstream qml(path);
    if (!qml) throw std::runtime_error("cannot write " + path);
    qml << "<!DOCTYPE qgis PUBLIC 'http://mrcc.com/qgis.dtd' 'SYSTEM'>\n"
        << "<qgis version=\"3.28\" styleCategories=\"AllStyleCategories\">\n"
        << "  <pipe>\n"
        << "    <rasterrenderer type=\"paletted\" band=\"1\" opacity=\"1\" "
           "alphaBand=\"-1\" nodataColor=\"\">\n"
        << "      <colorPalette>\n";
    for (std::size_t k = 0; k < names.size(); ++k)
        qml << "        <paletteEntry value=\"" << k << "\" color=\"" << unit_colour(k)
            << "\" alpha=\"255\" label=\"" << xml_escape(names[k]) << "\"/>\n";
    qml << "      </colorPalette>\n"
        << "    </rasterrenderer>\n"
        << "  </pipe>\n"
        << "</qgis>\n";
}
}

int main(int argc, char* argv[])
{
    if (!lsdtt::lsdtt_param_parser::help_json_requested(argc, argv))
        print_banner();
    const auto cli = lsdtt::lsdtt_param_parser::parse_args_deferred(
        argc, argv, k_tool_name, k_status, k_citation);

    // -------------------------------------------------------------------------
    // Parameter declarations
    // -------------------------------------------------------------------------
    std::map<std::string, bool> bool_default_map;
    std::map<std::string, float> float_default_map;
    std::map<std::string, int> int_default_map;
    std::map<std::string, std::string> string_default_map;
    lsdtt::lsdtt_help_registry help_map;

    // --- File I/O ---
    string_default_map["write_path"] = "./outputs";
    help_map["write_path"] = {
        "string", "./outputs", "Directory for outputs.", "",
        "File I/O", "io", ""};

    string_default_map["read_path"] = "";
    help_map["read_path"] = {
        "string", "", "Optional directory containing an existing input grid.",
        "This loads a grid for a new run and automatically takes n_rows, "
        "n_cols and cell_size_metres from its raster metadata. It is distinct "
        "from automatic continuation: continuation instead discovers the "
        "highest <write_fname>_model_iteration_N.tif in write_path.",
        "File I/O", "io", ""};

    string_default_map["read_fname"] = "";
    help_map["read_fname"] = {
        "string", "", "Filename of the existing input grid in read_path.",
        "Use with read_path to start a new run from an existing grid; this is "
        "not a continuation switch.", "File I/O", "io", ""};

    string_default_map["write_fname"] = "litho_lem";
    help_map["write_fname"] = {
        "string", "litho_lem", "Output filename prefix.", "",
        "File I/O", "io", ""};

    string_default_map["write_output_format"] = "cog";
    help_map["write_output_format"] = {
        "string", "cog", "Elevation output: cog, gtiff, or png.",
        "Geology rasters (unit codes, erodibility, phi, cumulative uplift) are "
        "always GeoTIFF: gtiff when this is gtiff, otherwise cog.",
        "File I/O", "io", ""};

    // --- Lithology ---
    string_default_map["units_csv"] = "";
    help_map["units_csv"] = {
        "string", "", "CSV of rock units, oldest first: name, top_level, K, D.",
        "Required. A name may be repeated (e.g. alternating hard and soft beds); "
        "each row is still its own layer with its own contacts, K and D. "
        "top_level is the phi value of the unit's upper contact; leave it "
        "blank for the youngest unit, which is unbounded above. K is the erodibility "
        "of the unit in m^(1-2m) yr^-1; with use_specific_drainage_area it is K_a "
        "(Bonetti et al., 2020, PNAS), equivalent to K*dx^m (Litwin et al., 2025, "
        "ESurf), in m^(1-m) yr^-1. D is the hillslope diffusivity of the unit in "
        "m^2 yr^-1, finite and >= 0. A relative path is relative to the working "
        "directory.",
        "Lithology", "io", ""};

    string_default_map["structure_csv"] = "";
    help_map["structure_csv"] = {
        "string", "", "CSV of deformation steps, oldest first (planar and folded).",
        "Optional; empty gives flat-lying strata (phi = z). Columns: type (planar or "
        "folded), step, name, dip, dip_direction, overturned (planar), amplitude, "
        "wavelength, trend, plunge, axial_dip (folded), x0, y0, z0 (both). Steps "
        "are composed: phi is found by undoing them, youngest first, back to flat "
        "layers. A relative path is relative to the working directory.",
        "Lithology", "io", ""};

    string_default_map["structure_coordinates"] = "relative";
    help_map["structure_coordinates"] = {
        "string", "relative", "How x0 and y0 in structure_csv are given: relative or absolute.",
        "relative: metres from the lower-left (south-west) corner of the grid. "
        "absolute: map coordinates in the grid's CRS.",
        "Lithology", "param", ""};

    bool_default_map["check_periodic_geology"] = true;
    help_map["check_periodic_geology"] = {
        "bool", "true", "Refuse geology that does not repeat across periodic boundaries.",
        "On a periodic axis phi must repeat over one domain length, or the units "
        "jump at the seam. Set false only if such a seam is intended.",
        "Lithology", "switch", ""};

    // --- Grid settings ---
    int_default_map["n_rows"] = 128;
    help_map["n_rows"] = {
        "int", "128", "Number of grid rows.", "",
        "Grid settings", "param", ""};

    int_default_map["n_cols"] = 128;
    help_map["n_cols"] = {
        "int", "128", "Number of grid columns.", "",
        "Grid settings", "param", ""};

    float_default_map["cell_size_metres"] = 1.0f;
    help_map["cell_size_metres"] = {
        "float", "1", "Grid cell size (m).", "",
        "Grid settings", "param", ""};

    string_default_map["boundary_conditions"] = "opop";
    help_map["boundary_conditions"] = {
        "string", "opop", "Boundary conditions in N,E,S,W order.",
        "o=open fixed-baselevel, n=no-flux, p=periodic, b=forced outlet.",
        "Grid settings", "param", ""};

    int_default_map["n_threads"] = 0;
    help_map["n_threads"] = {
        "int", "0", "OpenMP threads; 0 uses all available.", "",
        "Grid settings", "io", ""};

    // --- Initial conditions ---
    int_default_map["random_seed"] = 33;
    help_map["random_seed"] = {
        "int", "33", "Red-noise random seed.", "",
        "Initial conditions", "param", ""};

    float_default_map["noise_target_stddev_metres"] = 1.0f;
    help_map["noise_target_stddev_metres"] = {
        "float", "1", "Red-noise standard deviation (m).", "",
        "Initial conditions", "param", ""};

    bool_default_map["fill_initial_surface"] = true;
    help_map["fill_initial_surface"] = {
        "bool", "true", "Fill the red-noise surface before routing.",
        "Set false only when initial internal drainage is intentional.",
        "Initial conditions", "switch", ""};

    // --- Fluvial incision ---
    string_default_map["fluvial_incision_model"] = "dinf";
    help_map["fluvial_incision_model"] = {
        "string", "dinf", "Fluvial model: d8 or dinf.",
        "D8 follows the numerical scheme of Braun & Willett (2013, "
        "doi:10.1016/j.geomorph.2012.10.008); whereas the dinf follows the "
        "numerical scheme of Anand et al. "
        "(2020, doi:10.1016/j.envsoft.2020.104804).",
        "Fluvial incision", "param", ""};

    // Erodibility has no parameter here: it comes from the K column of
    // units_csv, in m^(1-2m) yr^-1; with use_specific_drainage_area it is K_a
    // (Bonetti et al., 2020, PNAS), equivalent to K*dx^m (Litwin et al., 2025,
    // ESurf), in m^(1-m) yr^-1.

    float_default_map["m_exponent"] = 0.45f;
    help_map["m_exponent"] = {
        "float", "0.45", "Drainage-area exponent m.", "",
        "Fluvial incision", "param", ""};

    float_default_map["n_exponent"] = 1.0f;
    help_map["n_exponent"] = {
        "float", "1", "Slope exponent n.", "",
        "Fluvial incision", "param", ""};

    bool_default_map["use_specific_drainage_area"] = false;
    help_map["use_specific_drainage_area"] = {
        "bool", "false", "Use A/dx rather than total drainage area A.",
        "When false, normal drainage area is used and the model scales "
        "according to the nondimensionalised equations provided by "
        "Theodoratos et al., (2018, ESurf). When true, specific drainage area "
        "is used and the model scales according to the nondimensionalised "
        "equations in Litwin et al. (2025, ESurf).",
        "Fluvial incision", "param", ""};

    bool_default_map["multiply_stream_power_term_by_w_over_dx"] = false;
    help_map["multiply_stream_power_term_by_w_over_dx"] = {
        "bool", "false",
        "Multiply the stream-power incision term by channel_width_w / dx.",
        "This flow-width correction was proposed to reduce grid-resolution "
        "dependence by Perron et al. (2008, doi:10.1029/2007JF000977), "
        "following Howard (1994, doi:10.1029/94WR00757); see also Hergarten "
        "(2020, doi:10.5194/esurf-8-367-2020). The fixed channel-width "
        "approach is that of Perron et al. (2008). This correction is separate "
        "from use_specific_drainage_area. An alternative is to use specific "
        "area A/dx with m=1 and n=1 (Kargere et al., 2025, "
        "doi:10.5194/esurf-13-403-2025); that formulation implies channel "
        "concavity theta=m/n=1, rather than theta=0.5 for m=0.5 and n=1.",
        "Fluvial incision", "switch", ""};

    float_default_map["channel_width_w"] = 1.0f;
    help_map["channel_width_w"] = {
        "float", "1", "Channel width w, in the same length units as dx.",
        "Used only when multiply_stream_power_term_by_w_over_dx is true. "
        "The incision term is multiplied by w/dx.",
        "Fluvial incision", "param", ""};

    int_default_map["drainage_area_moving_average_kernel_size_pixels"] = 1;
    help_map["drainage_area_moving_average_kernel_size_pixels"] = {
        "int", "1", "Odd-sized square moving-average kernel for drainage area "
        "used by stream-power incision; 1 disables smoothing.",
        "Only positive odd values are allowed.", "Fluvial incision", "param", ""};

    // --- Hillslope diffusion ---
    string_default_map["hillslope_model"] = "adi";
    help_map["hillslope_model"] = {
        "string", "adi", "Hillslope model; only adi is supported.",
        "ADI linear diffusion follows Perron et al. "
        "(2008, doi:10.1029/2007JF000977). The diffusivity D of every pixel "
        "comes from the D column of units_csv; each face between two pixels "
        "uses the harmonic mean of their D, so a resistant unit limits the "
        "flux across a contact.",
        "Hillslope diffusion", "param", ""};

    // Hillslope diffusivity has no parameter here: it comes from the D column
    // of units_csv (m^2 yr^-1). Faces between pixels take the harmonic mean of
    // the two pixels' D (see compute_adi_hillslope_transport).

    // --- Uplift ---
    float_default_map["uplift_rate"] = 1e-4f;
    help_map["uplift_rate"] = {
        "float", "1e-4", "Uniform uplift rate (m yr^-1).", "",
        "Uplift", "param", ""};

    float_default_map["baselevel_elevation"] = 0.0f;
    help_map["baselevel_elevation"] = {
        "float", "0", "Fixed open-boundary elevation (m).", "",
        "Uplift", "param", ""};

    // --- Timestepping ---
    float_default_map["timestep"] = 100.0f;
    help_map["timestep"] = {
        "float", "100", "Fixed timestep (yr).",
        "Adaptive timesteps are not supported.",
        "Timestepping", "param", ""};

    int_default_map["number_of_iterations"] = 100;
    help_map["number_of_iterations"] = {
        "int", "100", "Number of fixed timesteps.",
        "No convergence or steady-state stopping is performed.",
        "Timestepping", "param", ""};
    int_default_map["progress_reporting_interval"] = 500;
    help_map["progress_reporting_interval"] = {
        "int", "500", "Progress-report interval in iterations.",
        "Set 0 to suppress progress reporting.",
        "Timestepping", "param", ""};

    // --- Outputs ---
    int_default_map["frequency_of_output_writing"] = 0;
    help_map["frequency_of_output_writing"] = {
        "int", "0",
        "Write elevation every N iterations; 0 disables intermediate output.",
        "Initial and final elevation are always written, each with a "
        "cumulative uplift raster (<frame>_cumulative_uplift.tif), which is "
        "also what a resumed run reads back.",
        "Outputs", "param", ""};

    bool_default_map["write_unit_maps"] = true;
    help_map["write_unit_maps"] = {
        "bool", "true", "Write a map of the unit at the surface with each elevation output.",
        "<frame>_unit_code.tif holds the name code of the rock at the surface: "
        "one code per distinct unit name, numbered from 0 in order of first "
        "appearance in units_csv, so layers that share a name share a code. "
        "<frame>_unit_code.qml beside it is a QGIS style that labels every code "
        "with its name, so QGIS opens the raster as a map of unit names. "
        "<write_fname>_unit_legend.csv lists every layer: layer, code, name, "
        "contact levels and K.",
        "Outputs", "switch", ""};

    bool_default_map["write_erodibility_rasters"] = false;
    help_map["write_erodibility_rasters"] = {
        "bool", "false", "Write the erodibility K at the surface with each elevation output.",
        "<frame>_erodibility.tif: the K the fluvial step used (initial and "
        "intermediate frames) or would use next (final frame).",
        "Outputs", "switch", ""};

    bool_default_map["write_diffusivity_rasters"] = false;
    help_map["write_diffusivity_rasters"] = {
        "bool", "false", "Write the hillslope diffusivity D at the surface with each elevation output.",
        "<frame>_diffusivity.tif: the D of each pixel that the hillslope step "
        "used (initial and intermediate frames) or would use next (final "
        "frame). Faces between pixels use the harmonic mean of these values.",
        "Outputs", "switch", ""};

    bool_default_map["write_phi_rasters"] = false;
    help_map["write_phi_rasters"] = {
        "bool", "false", "Write phi of the rock at the surface with each elevation output.",
        "<frame>_phi.tif: the potential field at the surface, i.e. the "
        "elevation the surface rock had before deformation. Contacts are its "
        "contour lines at the units_csv top_level values.",
        "Outputs", "switch", ""};

    // --- Channel network ---
    bool_default_map["write_channel_network"] = false;
    help_map["write_channel_network"] = {
        "bool", "false", "Write the channel network with each elevation output.",
        "Channels are the pixels with at least "
        "channel_network_threshold_contributing_pixels contributing pixels "
        "(the pixel itself included), routed D8 (steepest descent) on the "
        "model surface of that frame as it is: no pit filling. A pit or flat "
        "pixel with no lower neighbour ends the flow there. Boundaries follow "
        "boundary_conditions, so channels wrap across periodic edges. "
        "<frame>_channel_network.tif holds the drainage area (m^2) on channel "
        "pixels, nodata elsewhere; <frame>_channel_network.csv lists every "
        "channel pixel with its D8 receiver (blank where the flow leaves the "
        "grid or ends in a pit), drainage area and contributing pixels. The "
        "network is D8 whatever fluvial_incision_model is.",
        "Channel network", "switch", ""};

    int_default_map["channel_network_threshold_contributing_pixels"] = 50;
    help_map["channel_network_threshold_contributing_pixels"] = {
        "int", "50", "Contributing pixels (itself included) for a pixel to be a channel.",
        "Drainage area threshold = this x cell_size_metres^2. Must be >= 1.",
        "Channel network", "param", "write_channel_network"};

    // --- Cross-sections ---
    string_default_map["section_x_coordinates"] = "";
    help_map["section_x_coordinates"] = {
        "string", "", "x coordinates of north-south cross-sections, comma separated (e.g. 250,500).",
        "Each section runs along the grid column whose cells contain that x, "
        "snapped to the column's centre, so its surface is exactly the "
        "elevation raster's. Written with every elevation output: "
        "<frame>_section_x<x>_unit_code.tif (units, with the unit-map QGIS "
        "style beside it) and <frame>_section_x<x>_profile.csv (the surface). "
        "<x> is the snapped coordinate, in the convention of section_coordinates. "
        "In the section raster the horizontal axis is y, increasing northward "
        "(the section seen from the east); the vertical axis is elevation.",
        "Cross-sections", "param", ""};

    string_default_map["section_y_coordinates"] = "";
    help_map["section_y_coordinates"] = {
        "string", "", "y coordinates of west-east cross-sections, comma separated (e.g. 750).",
        "As section_x_coordinates, along a grid row: "
        "<frame>_section_y<y>_unit_code.tif and _profile.csv. The horizontal "
        "axis is x, increasing eastward (the section seen from the south).",
        "Cross-sections", "param", ""};

    string_default_map["section_coordinates"] = "relative";
    help_map["section_coordinates"] = {
        "string", "relative", "How section coordinates are given: relative or absolute.",
        "relative: metres from the lower-left (south-west) corner of the grid. "
        "absolute: map coordinates in the grid's CRS.",
        "Cross-sections", "param", ""};

    float_default_map["section_bottom_elevation_metres"] = 0.0f;
    help_map["section_bottom_elevation_metres"] = {
        "float", "0", "Elevation of the bottom of every cross-section (m).",
        "Fixed for the whole run, with section_top_elevation_metres, so every "
        "frame of a section has the same size and extent.",
        "Cross-sections", "param", ""};

    float_default_map["section_top_elevation_metres"] = 0.0f;
    help_map["section_top_elevation_metres"] = {
        "float", "0", "Elevation of the top of every cross-section (m).",
        "Must be above section_bottom_elevation_metres when sections are "
        "requested. Set it above the highest surface of the run: a surface "
        "above it is cut off (the run log notes it once).",
        "Cross-sections", "param", ""};

    float_default_map["section_dz_metres"] = 1.0f;
    help_map["section_dz_metres"] = {
        "float", "1", "Height of each elevation bin in the cross-sections (m).",
        "Each section cell shows the unit at its centre, so contacts are placed "
        "to within dz/2 vertically (and cell_size_metres/2 horizontally). A "
        "contact with apparent dip theta is drawn in steps about dz/tan(theta) "
        "wide; dz <= cell_size_metres * tan(theta) keeps them no coarser than "
        "the columns. dz only affects the sections, not the model.",
        "Cross-sections", "param", ""};

    bool_default_map["write_hillshade_rasters"] = false;
    help_map["write_hillshade_rasters"] = {
        "bool", "false", "Write hillshade diagnostic rasters.",
        "Written for the initial, intermediate and final topography, in the "
        "format set by diagnostics_write_output_format.",
        "Outputs", "switch", ""};

    bool_default_map["write_drainage_area_rasters"] = false;
    help_map["write_drainage_area_rasters"] = {
        "bool", "false", "Write log10 drainage-area diagnostic rasters.",
        "Written for the initial, intermediate and final topography, in the "
        "format set by diagnostics_write_output_format. Uses the routing "
        "model selected by fluvial_incision_model.",
        "Outputs", "switch", ""};

    string_default_map["diagnostics_write_output_format"] = "png";
    help_map["diagnostics_write_output_format"] = {
        "string", "png",
        "Format of hillshade and drainage-area diagnostics: cog, png, or both.",
        "Applies only to write_hillshade_rasters and "
        "write_drainage_area_rasters; elevation outputs use "
        "write_output_format.",
        "Outputs", "param", ""};

    string_default_map["intermediate_hillshade_write_path"] = "";
    help_map["intermediate_hillshade_write_path"] = {
        "string", "", "Optional directory for hillshade outputs.",
        "Empty uses write_path.", "Outputs", "io", ""};

    string_default_map["intermediate_drainage_area_write_path"] = "";
    help_map["intermediate_drainage_area_write_path"] = {
        "string", "", "Optional directory for drainage-area outputs.",
        "Empty uses write_path.", "Outputs", "io", ""};

    bool_default_map["write_intermediate_png_sidecars"] = false;
    help_map["write_intermediate_png_sidecars"] = {
        "bool", "false", "Keep PNG georeferencing sidecars.",
        "False removes .wld/.pgw and .aux.xml sidecars after writing.",
        "Outputs", "switch", ""};

    // -------------------------------------------------------------------------
    // Step 1 - Parse and validate the parameter file
    // -------------------------------------------------------------------------
    if (cli.help_requested)
    {
        lsdtt::lsdtt_param_parser::print_terminal_help(
            k_tool_name, k_status, k_citation, help_map, cli);
        return 0;
    }

    // Records the run: closing message, run summary file, failure box.
    lsdtt::lsdtt_run_record run_record(k_tool_name, argc, argv);

    lsdtt::lsdtt_param_parser parser(cli.path, cli.fname);
    parser.parse_all_parameters(
        float_default_map, int_default_map,
        bool_default_map, string_default_map);
    const auto bf = parser.get_bool_parameters();
    const auto ff = parser.get_float_parameters();
    const auto ifs = parser.get_int_parameters();
    const auto sf = parser.get_string_parameters();

    try
    {
        require(sf.at("fluvial_incision_model") == "d8" ||
                    sf.at("fluvial_incision_model") == "dinf",
                "fluvial_incision_model must be d8 or dinf");
        require(sf.at("hillslope_model") == "adi",
                "hillslope_model currently supports only adi");
        require(sf.at("read_path").empty() == sf.at("read_fname").empty(),
                "read_path and read_fname must either both be set or both be empty");
        require(ifs.at("n_rows") > 0 && ifs.at("n_cols") > 0,
                "n_rows and n_cols must be positive");
        require(ff.at("cell_size_metres") > 0.0f,
                "cell_size_metres must be positive");
        require(ff.at("channel_width_w") > 0.0f,
                "channel_width_w must be positive");
        require(ff.at("timestep") > 0.0f,
                "timestep must be positive");
        require(ifs.at("number_of_iterations") > 0,
                "number_of_iterations must be positive");
        require(ifs.at("frequency_of_output_writing") >= 0,
                "frequency_of_output_writing cannot be negative");
        require(ifs.at("progress_reporting_interval") >= 0,
                "progress_reporting_interval cannot be negative");
        require(ifs.at("drainage_area_moving_average_kernel_size_pixels") > 0 &&
                    ifs.at("drainage_area_moving_average_kernel_size_pixels") % 2 == 1,
                "drainage_area_moving_average_kernel_size_pixels must be a positive odd number");
        require(sf.at("boundary_conditions").size() == 4,
                "boundary_conditions must contain four characters");
        require(sf.at("diagnostics_write_output_format") == "cog" ||
                    sf.at("diagnostics_write_output_format") == "png" ||
                    sf.at("diagnostics_write_output_format") == "both",
                "diagnostics_write_output_format must be cog, png, or both");
        require(!sf.at("units_csv").empty(),
                "units_csv is required: a CSV of rock units (name, top_level, K, D)");
        require(sf.at("structure_coordinates") == "relative" ||
                    sf.at("structure_coordinates") == "absolute",
                "structure_coordinates must be relative or absolute");
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: " << e.what() << "\n";
        return 1;
    }

    // -------------------------------------------------------------------------
    // Step 1b - Construct the fixed-process model options
    // -------------------------------------------------------------------------
    lsdtt::lsdtt_lem_options options;
    options.timestep = ff.at("timestep");
    // The scalar is not used while erodibility_field is set, which it is
    // before every step; it only has to be a valid K.
    options.erodibility = 1.0f;
    options.m_exponent = ff.at("m_exponent");
    options.n_exponent = ff.at("n_exponent");
    options.drainage_area_moving_average_kernel_size_pixels =
        ifs.at("drainage_area_moving_average_kernel_size_pixels");
    // The scalar is not used while hillslope_diffusivity_field is set, which
    // it is before every step; it is set to the largest unit D below.
    options.hillslope_diffusivity = 0.0f;
    options.uplift_rate = ff.at("uplift_rate");
    options.divide_area_by_dx = bf.at("use_specific_drainage_area");
    options.multiply_stream_power_term_by_w_over_dx =
        bf.at("multiply_stream_power_term_by_w_over_dx");
    options.channel_width_w = ff.at("channel_width_w");
    options.hillslope_transport_model = "adi";
    options.coupling_regime = lsdtt::hillslope_coupling_regime::coupled;
    options.enable_d8_fluvial_erosion =
        sf.at("fluvial_incision_model") == "d8";
    options.enable_dinf_fluvial_erosion =
        sf.at("fluvial_incision_model") == "dinf";
    options.enable_hillslope_transport = true;
    options.enable_uplift = true;
    options.boundary_conditions = sf.at("boundary_conditions");
    options.n_threads = ifs.at("n_threads");

    // -------------------------------------------------------------------------
    // Step 2 - Read the units (the structure needs the grid; see Step 4b)
    // -------------------------------------------------------------------------
    std::vector<std::string> unit_names;
    std::vector<double> unit_levels, unit_K, unit_D;
    // Units may share a name (e.g. repeated hard and soft beds). Maps of unit
    // names are coded by name: name_codes[unit] indexes distinct_names.
    std::vector<std::string> distinct_names;
    std::vector<int> name_codes;
    try
    {
        const lsdtt::lsdtt_strat_sequence units =
            lsdtt::load_strat_sequence_csv(sf.at("units_csv"));
        unit_names = units.names();
        unit_levels = units.levels();
        unit_K = units.K();
        unit_D = units.D();
        distinct_names = units.distinct_names();
        name_codes = units.name_codes();
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: " << e.what() << "\n";
        return 1;
    }

    // -------------------------------------------------------------------------
    // Step 3 - Generate the red-noise initial surface, load a grid, or resume
    // -------------------------------------------------------------------------
    lsdtt::lsdtt_raster_meta meta;
    meta.n_rows = ifs.at("n_rows");
    meta.n_cols = ifs.at("n_cols");
    meta.cell_size = ff.at("cell_size_metres");
    meta.x_min = 500000.0;
    meta.y_min = 0.0;
    meta.no_data_value = -9999.0;
    meta.set_default_synthetic_georeference();
    lsdtt::lsdtt_data_loader loader;
    const auto latest = find_latest_intermediate(
        parser.get_write_path(), parser.get_write_fname());
    int starting_iteration = 0;
    lsdtt::lsdtt_raster_cpu current;
    if (!sf.at("read_path").empty())
    {
        std::string input_path = sf.at("read_path");
        if (input_path.back() != '/' && input_path.back() != '\\') input_path += '/';
        input_path += sf.at("read_fname");
        loader.open_raster(input_path);
        current = lsdtt::lsdtt_raster_cpu(loader);
        meta = current.get_meta();
        std::cout << "Loading existing grid for a new run: " << input_path << "\n";
    }
    else if (latest.second >= 0)
    {
        loader.open_raster(latest.first);
        current = lsdtt::lsdtt_raster_cpu(loader);
        starting_iteration = latest.second;
        meta = current.get_meta();
        std::cout << "Resuming from intermediate output at iteration "
                  << starting_iteration << ": " << latest.first << "\n";
    }
    else
    {
        current = lsdtt::generate_red_noise_surface(
            meta, ifs.at("random_seed"), 0.0,
            ff.at("noise_target_stddev_metres"), 6, ifs.at("n_threads"));
    }

    // -------------------------------------------------------------------------
    // Step 4 - Fill the initial surface and set baselevel boundaries
    // -------------------------------------------------------------------------
    // Not when resuming: the resumed grid is mid-run, and filling it again
    // makes a resumed run diverge from an uninterrupted one.
    // smoke_litho_lem_resume pins the equality.
    if (bf.at("fill_initial_surface") && starting_iteration == 0)
    {
        current = lsdtt::fill_pits(
            current, 0.0001f, sf.at("boundary_conditions"),
            ifs.at("n_threads"));
    }
    const std::vector<std::int64_t> boundary_flats =
        lsdtt::build_boundary_flats(current, sf.at("boundary_conditions"));
    for (const auto flat : boundary_flats)
        current.get_data()[static_cast<std::size_t>(flat)] =
            ff.at("baselevel_elevation");

    const auto format = lsdtt::resolve_raster_output_format(
        sf.at("write_output_format"));
    // Geology rasters carry data (codes, K, uplift a resumed run reads back),
    // so they are never min-max stretched into a PNG.
    const auto geology_format = sf.at("write_output_format") == "gtiff"
        ? lsdtt::raster_output_format::gtiff : lsdtt::raster_output_format::cog;

    // -------------------------------------------------------------------------
    // Step 4b - Build the geology on the grid and the rock frame
    // -------------------------------------------------------------------------
    const std::size_t n_cells = current.get_data().size();
    const std::vector<std::uint8_t>& valid = current.get_mask();
    lsdtt::lsdtt_rock_frame rock_frame(n_cells);
    if (starting_iteration > 0)
    {
        const std::string uplift_path = parser.make_output_path(
            "_model_iteration_" + std::to_string(starting_iteration) +
                "_cumulative_uplift", ".tif");
        try
        {
            require(std::filesystem::exists(uplift_path),
                    "cannot resume: " + uplift_path + " is missing. It holds the "
                    "cumulative uplift the geology is queried with; without it the "
                    "run cannot continue where it stopped.");
            lsdtt::lsdtt_data_loader uplift_loader;
            uplift_loader.open_raster(uplift_path);
            const lsdtt::lsdtt_raster_cpu uplift_raster(uplift_loader);
            require(uplift_raster.get_data().size() == n_cells,
                    "cannot resume: " + uplift_path + " is not on the grid of " +
                    latest.first);
            std::vector<double> uc(n_cells, 0.0);
            for (std::size_t i = 0; i < n_cells; ++i)
                if (valid[i]) uc[i] = static_cast<double>(uplift_raster.get_data()[i]);
            rock_frame = lsdtt::lsdtt_rock_frame(std::move(uc));
            std::cout << "Resuming cumulative uplift: " << uplift_path << "\n";
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: " << e.what() << "\n";
            return 1;
        }
    }

    std::unique_ptr<lsdtt::lsdtt_potential_stratigraphy> geology;
    try
    {
        lsdtt::lsdtt_potential_field field;
        if (!sf.at("structure_csv").empty())
        {
            const bool relative = sf.at("structure_coordinates") == "relative";
            field = lsdtt::load_potential_field_csv(
                sf.at("structure_csv"), relative ? meta.x_min : 0.0,
                relative ? meta.y_min : 0.0);
        }
        geology = std::make_unique<lsdtt::lsdtt_potential_stratigraphy>(
            field, lsdtt::lsdtt_strat_sequence(unit_names, unit_levels, unit_K, unit_D));

        // Periodic check, over every elevation the rock frame can query in
        // this run: the surface now, less the uplift still to come.
        if (bf.at("check_periodic_geology"))
        {
            const std::vector<double> z_rock = rock_frame.rock_elevation(current);
            double z_lo = std::numeric_limits<double>::infinity();
            double z_hi = -std::numeric_limits<double>::infinity();
            for (std::size_t i = 0; i < n_cells; ++i)
                if (valid[i]) { z_lo = std::min(z_lo, z_rock[i]); z_hi = std::max(z_hi, z_rock[i]); }
            const double remaining_uplift =
                std::fabs(static_cast<double>(ff.at("uplift_rate"))) *
                static_cast<double>(ff.at("timestep")) *
                (ifs.at("number_of_iterations") - starting_iteration);
            geology->field().check_periodic(sf.at("boundary_conditions"), meta,
                                            z_lo - remaining_uplift - 1.0, z_hi + 1.0);
        }
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: " << e.what() << "\n";
        return 1;
    }

    std::cout << "\nGeology\n";
    std::cout << "  Units (oldest first):\n";
    for (std::size_t k = 0; k < unit_names.size(); ++k)
    {
        std::cout << "    " << std::setw(3) << k << "  " << std::left << std::setw(20)
                  << unit_names[k] << std::right << "  phi ";
        if (unit_names.size() == 1) std::cout << "everywhere";
        else if (k == 0) std::cout << "below " << unit_levels.front();
        else if (k + 1 == unit_names.size()) std::cout << "from " << unit_levels.back() << " up";
        else std::cout << unit_levels[k - 1] << " to " << unit_levels[k];
        std::cout << "   K = " << unit_K[k] << "   D = " << unit_D[k] << "\n";
    }
    if (geology->field().n_steps() == 0)
        std::cout << "  Structure: flat-lying strata (phi = z)\n";
    else
    {
        std::cout << "  Structure (oldest step first):\n";
        for (std::size_t s = 0; s < geology->field().n_steps(); ++s)
            std::cout << "    " << (s + 1) << ". "
                      << lsdtt::describe_phi_step(geology->field().steps()[s]) << "\n";
    }
    // The explicit half of each ADI sweep multiplies z_P by 1 - gamma_N - gamma_S;
    // with gamma = D dt / (2 h^2) that stays >= 0 while D dt / h^2 <= 1. Beyond
    // that a pixel can overshoot its neighbours slightly near sharp features.
    // Not an instability, but set by the LARGEST D, so it is reported.
    {
        const double D_max = *std::max_element(unit_D.begin(), unit_D.end());
        options.hillslope_diffusivity = static_cast<float>(D_max);
        const double ratio = D_max * static_cast<double>(ff.at("timestep")) /
                             (meta.cell_size * meta.cell_size);
        if (ratio > 1.0)
            std::cout << "  NOTE: the largest D gives D dt / dx^2 = " << ratio
                      << " > 1. ADI stays stable, but small overshoots next to "
                         "sharp features are possible; a shorter timestep avoids them.\n";
    }
    std::cout << "\n";

    // -------------------------------------------------------------------------
    // Cross-sections: snapped to grid columns / rows, fixed vertical extent.
    // -------------------------------------------------------------------------
    struct section_output
    {
        lsdtt::lsdtt_grid_section section;
        std::string               label;   // e.g. "_section_x505"
    };
    std::vector<section_output> sections;
    double section_bottom = 0.0, section_dz = 1.0;
    int section_levels = 0;
    try
    {
        if (bf.at("write_channel_network"))
            require(ifs.at("channel_network_threshold_contributing_pixels") >= 1,
                    "channel_network_threshold_contributing_pixels must be >= 1");
        const std::vector<double> xs =
            parse_coordinate_list(sf.at("section_x_coordinates"), "section_x_coordinates");
        const std::vector<double> ys =
            parse_coordinate_list(sf.at("section_y_coordinates"), "section_y_coordinates");
        if (!xs.empty() || !ys.empty())
        {
            const std::string& convention = sf.at("section_coordinates");
            require(convention == "relative" || convention == "absolute",
                    "section_coordinates must be relative or absolute (got " + convention + ")");
            const bool relative = convention == "relative";
            section_bottom = ff.at("section_bottom_elevation_metres");
            const double top = ff.at("section_top_elevation_metres");
            section_dz = ff.at("section_dz_metres");
            require(section_dz > 0.0, "section_dz_metres must be > 0");
            require(top > section_bottom,
                    "cross-sections need section_top_elevation_metres above "
                    "section_bottom_elevation_metres (got " + coordinate_label(section_bottom) +
                    " to " + coordinate_label(top) + ")");
            const double n_bins = std::ceil((top - section_bottom) / section_dz - 1e-9);
            require(n_bins <= 100000.0,
                    "cross-sections would have " + coordinate_label(n_bins) +
                    " elevation bins; use a larger section_dz_metres (at most 100000 bins)");
            section_levels = static_cast<int>(n_bins);

            auto add = [&](char axis, double given)
            {
                const double origin = axis == 'x' ? meta.x_min : meta.y_min;
                const double map_value = relative ? origin + given : given;
                lsdtt::lsdtt_grid_section sec;
                try
                {
                    sec = axis == 'x' ? lsdtt::lsdtt_section_at_x(meta, map_value)
                                      : lsdtt::lsdtt_section_at_y(meta, map_value);
                }
                catch (const std::exception&)
                {
                    const double lo = relative ? 0.0 : origin;
                    const double hi = lo + (axis == 'x' ? meta.n_cols * meta.cell_size
                                                        : meta.n_rows * meta.pixel_height());
                    throw std::runtime_error(
                        std::string("section_") + axis + "_coordinates: " + coordinate_label(given) +
                        " is outside the grid (" + coordinate_label(lo) + " to " +
                        coordinate_label(hi) + ", " + convention + ")");
                }
                for (const auto& other : sections)
                    if (other.section.axis == axis && other.section.index == sec.index)
                    {
                        std::cout << "  NOTE: section " << axis << " = " << coordinate_label(given)
                                  << " snaps to the same " << (axis == 'x' ? "column" : "row")
                                  << " as an earlier one; written once.\n";
                        return;
                    }
                const double shown = relative ? sec.coordinate - origin : sec.coordinate;
                sections.push_back({std::move(sec),
                                    std::string("_section_") + axis + coordinate_label(shown)});
            };
            for (double x : xs) add('x', x);
            for (double y : ys) add('y', y);

            std::cout << "Cross-sections (" << convention << " coordinates), elevation "
                      << coordinate_label(section_bottom) << " to "
                      << coordinate_label(section_bottom + section_levels * section_dz)
                      << " m in " << section_levels << " bins of " << coordinate_label(section_dz)
                      << " m:\n";
            for (const auto& so : sections)
                std::cout << "    " << parser.get_write_fname() << "<frame>" << so.label
                          << "_unit_code.tif   (" << (so.section.axis == 'x' ? "column " : "row ")
                          << so.section.index << ")\n";
            std::cout << "\n";
        }
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: " << e.what() << "\n";
        return 1;
    }

    // The geology at the surface: unit index of the rock at zeta - Uc.
    auto units_at_surface = [&](const lsdtt::lsdtt_raster_cpu& surface)
    {
        return geology->unit_on_grid(meta, rock_frame.rock_elevation(surface), valid,
                                     ifs.at("n_threads"));
    };

    if (bf.at("write_unit_maps"))
    {
        const std::string legend_path = parser.make_output_path("_unit_legend", ".csv");
        std::ofstream legend(legend_path);
        if (!legend)
        {
            std::cerr << "FATAL: cannot write " << legend_path << "\n";
            return 1;
        }
        legend << "layer,code,name,bottom_level,top_level,K,D\n" << std::setprecision(10);
        for (std::size_t k = 0; k < unit_names.size(); ++k)
        {
            legend << k << "," << name_codes[k] << "," << csv_quote(unit_names[k]) << ",";
            if (k > 0) legend << unit_levels[k - 1];
            legend << ",";
            if (k + 1 < unit_names.size()) legend << unit_levels[k];
            legend << "," << unit_K[k];
            legend << "," << unit_D[k];
            legend << "\n";
        }
    }

    auto diagnostic_path = [&](const std::string& directory,
                               const std::string& frame,
                               const std::string& suffix,
                               const std::string& extension)
    {
        std::string path = directory.empty()
            ? parser.get_write_path() : directory;
        if (path.back() != '/' && path.back() != '\\') path += '/';
        return path + parser.get_write_fname() + frame + suffix + extension;
    };
    auto write_diagnostics = [&](const lsdtt::lsdtt_raster_cpu& raster,
                                 const std::string& frame)
    {
        const std::string& diag_format =
            sf.at("diagnostics_write_output_format");
        const std::string hill_format =
            bf.at("write_hillshade_rasters") ? diag_format : "none";
        const std::string area_format =
            bf.at("write_drainage_area_rasters") ? diag_format : "none";
        if (hill_format != "none")
        {
            const auto hillshade = lsdtt::compute_hillshade(
                raster, 315.0, 45.0, 1.0);
            if (hill_format == "cog" || hill_format == "both")
                loader.write_full(
                    hillshade.get_data(), hillshade.get_meta(),
                    diagnostic_path(sf.at("intermediate_hillshade_write_path"),
                                    frame, "_hillshade", ".tif"),
                    lsdtt::raster_output_format::cog);
            if (hill_format == "png" || hill_format == "both")
            {
                const std::string path = diagnostic_path(
                    sf.at("intermediate_hillshade_write_path"), frame,
                    "_hillshade", ".png");
                loader.write_full(
                    hillshade.get_data(), hillshade.get_meta(), path,
                    lsdtt::raster_output_format::png);
                if (!bf.at("write_intermediate_png_sidecars"))
                {
                    std::remove((path + ".aux.xml").c_str());
                    std::remove(
                        (path.substr(0, path.size() - 4) + ".pgw").c_str());
                    std::remove(
                        (path.substr(0, path.size() - 4) + ".wld").c_str());
                }
            }
        }
        if (area_format != "none")
        {
            lsdtt::lsdtt_raster_result area;
            if (sf.at("fluvial_incision_model") == "dinf")
            {
                lsdtt::lsdtt_flowgraph_options flow_options;
                flow_options.method = lsdtt::lsdtt_flowgraph_method::d_infinity;
                flow_options.boundary_conditions = sf.at("boundary_conditions");
                flow_options.n_threads = ifs.at("n_threads");
                lsdtt::lsdtt_flowgraph_cpu flow(
                    raster.get_data_array(), raster.get_mask_array(),
                    raster.get_meta(), flow_options);
                area = flow.accumulate_raster();
            }
            else
            {
                lsdtt::lsdtt_flowinfo_options flow_options;
                flow_options.boundary_conditions = sf.at("boundary_conditions");
                flow_options.build_s_vector = false;
                flow_options.n_threads = ifs.at("n_threads");
                lsdtt::lsdtt_flowinfo flow(
                    raster.get_data_array(), raster.get_mask_array(),
                    raster.get_meta(), flow_options);
                area = flow.get_drainage_area_raster();
            }
            if (bf.at("use_specific_drainage_area"))
            {
                const float dx = static_cast<float>(
                    raster.get_meta().cell_size);
                for (std::size_t i = 0; i < area.data.size(); ++i)
                    if (area.mask[i] != 0) area.data[i] /= dx;
            }
            float maximum = -std::numeric_limits<float>::infinity();
            for (std::size_t i = 0; i < area.data.size(); ++i)
            {
                if (area.mask[i] != 0 && area.data[i] > 0.0f)
                    maximum = std::max(maximum, std::log10(area.data[i]));
            }
            for (std::size_t i = 0; i < area.data.size(); ++i)
            {
                area.data[i] = (area.mask[i] == 0 || area.data[i] <= 0.0f)
                    ? area.meta.no_data_value
                    : maximum - std::log10(area.data[i]);
            }
            if (area_format == "cog" || area_format == "both")
                loader.write_full(
                    area.data, area.meta,
                    diagnostic_path(
                        sf.at("intermediate_drainage_area_write_path"), frame,
                        "_log10_drainage_area", ".tif"),
                    lsdtt::raster_output_format::cog);
            if (area_format == "png" || area_format == "both")
            {
                const std::string path = diagnostic_path(
                    sf.at("intermediate_drainage_area_write_path"), frame,
                    "_log10_drainage_area", ".png");
                loader.write_full(area.data, area.meta, path,
                                  lsdtt::raster_output_format::png);
                if (!bf.at("write_intermediate_png_sidecars"))
                {
                    std::remove((path + ".aux.xml").c_str());
                    std::remove(
                        (path.substr(0, path.size() - 4) + ".pgw").c_str());
                    std::remove(
                        (path.substr(0, path.size() - 4) + ".wld").c_str());
                }
            }
        }
    };
    bool section_top_warned = false;
    // The D8 channel network of `surface` (unfilled), for one output frame.
    auto write_channel_network = [&](const lsdtt::lsdtt_raster_cpu& surface,
                                     const std::string& frame)
    {
        lsdtt::lsdtt_flowinfo_options flow_options;
        flow_options.boundary_conditions = sf.at("boundary_conditions");
        flow_options.build_s_vector = false;
        flow_options.allow_pits_as_outlets = true;   // no filling: pits end channels
        flow_options.n_threads = ifs.at("n_threads");
        const lsdtt::lsdtt_flowinfo flow(surface.get_data_array(), surface.get_mask_array(),
                                         surface.get_meta(), flow_options);
        // Weight 1 per valid cell counts contributing pixels, itself included
        // (the default weight is the cell area).
        std::vector<double> ones(n_cells, 0.0);
        for (std::size_t i = 0; i < n_cells; ++i)
            if (valid[i]) ones[i] = 1.0;
        const std::vector<double> pixels = flow.accumulate(ones);
        const double cell_area = meta.cell_size * meta.pixel_height();
        const double threshold =
            static_cast<double>(ifs.at("channel_network_threshold_contributing_pixels"));
        const float nodata = static_cast<float>(meta.no_data_value);

        std::vector<float> area(n_cells, nodata);
        std::ofstream csv(diagnostic_path("", frame, "_channel_network", ".csv"));
        csv << "column,row,x,y,receiver_column,receiver_row,receiver_x,receiver_y,"
               "drainage_area_m2,contributing_pixels\n" << std::setprecision(12);
        std::size_t n_channel = 0;
        for (std::size_t i = 0; i < n_cells; ++i)
        {
            if (!valid[i] || pixels[i] < threshold) continue;
            ++n_channel;
            area[i] = static_cast<float>(pixels[i] * cell_area);
            const int r = static_cast<int>(i / static_cast<std::size_t>(meta.n_cols));
            const int c = static_cast<int>(i % static_cast<std::size_t>(meta.n_cols));
            csv << c << "," << r << "," << lsdtt::lsdtt_cell_centre_x(meta, c) << ","
                << lsdtt::lsdtt_cell_centre_y(meta, r) << ",";
            const std::int64_t rec = flow.receiver_of_unchecked(static_cast<std::int64_t>(i));
            if (rec >= 0 && static_cast<std::size_t>(rec) != i)
            {
                const int rr = static_cast<int>(rec / meta.n_cols);
                const int rc = static_cast<int>(rec % meta.n_cols);
                csv << rc << "," << rr << "," << lsdtt::lsdtt_cell_centre_x(meta, rc) << ","
                    << lsdtt::lsdtt_cell_centre_y(meta, rr);
            }
            else
                csv << ",,,";
            csv << "," << pixels[i] * cell_area << "," << pixels[i] << "\n";
        }
        loader.write_full(area, meta, diagnostic_path("", frame, "_channel_network", ".tif"),
                          geology_format);
        return n_channel;
    };
    // Geology rasters for one output frame, from the unit grid of `surface`.
    auto write_geology = [&](const lsdtt::lsdtt_raster_cpu& surface,
                             const std::vector<int>& units,
                             const std::string& frame)
    {
        const float nodata = static_cast<float>(meta.no_data_value);
        loader.write_full(rock_frame.uplift_as_float(valid, nodata), meta,
                          diagnostic_path("", frame, "_cumulative_uplift", ".tif"),
                          geology_format);
        if (bf.at("write_unit_maps"))
        {
            std::vector<float> codes(units.size(), nodata);
            for (std::size_t i = 0; i < units.size(); ++i)
                if (units[i] >= 0)
                    codes[i] = static_cast<float>(name_codes[static_cast<std::size_t>(units[i])]);
            const std::string path = diagnostic_path("", frame, "_unit_code", ".tif");
            loader.write_full(codes, meta, path, geology_format,
                              lsdtt::lsdtt_pixel_type::int16);
            write_unit_qml(path, distinct_names);
        }
        if (bf.at("write_erodibility_rasters"))
            loader.write_full(
                lsdtt::lsdtt_potential_stratigraphy::map_units(units, unit_K, nodata), meta,
                diagnostic_path("", frame, "_erodibility", ".tif"), geology_format);
        if (bf.at("write_diffusivity_rasters"))
            loader.write_full(
                lsdtt::lsdtt_potential_stratigraphy::map_units(units, unit_D, nodata), meta,
                diagnostic_path("", frame, "_diffusivity", ".tif"), geology_format);
        if (!sections.empty())
        {
            const std::vector<float>& z = surface.get_data();
            const std::vector<double>& uc = rock_frame.cumulative_uplift();
            const double section_top = section_bottom + section_levels * section_dz;
            for (const auto& so : sections)
            {
                const auto& sec = so.section;
                const std::vector<int> section_units = geology->unit_on_section(
                    meta, sec, z, uc, valid, section_bottom, section_dz, section_levels,
                    ifs.at("n_threads"));
                std::vector<float> codes(section_units.size(), nodata);
                for (std::size_t i = 0; i < section_units.size(); ++i)
                    if (section_units[i] >= 0)
                        codes[i] = static_cast<float>(
                            name_codes[static_cast<std::size_t>(section_units[i])]);

                // Horizontal axis: the map coordinate along the section; vertical
                // axis: elevation. No CRS: it is not a map.
                lsdtt::lsdtt_raster_meta sm;
                sm.n_rows = section_levels;
                sm.n_cols = static_cast<int>(sec.cells.size());
                sm.cell_size = sec.axis == 'x' ? meta.pixel_height() : meta.cell_size;
                sm.cell_size_y = section_dz;
                sm.x_min = sec.along.front() - 0.5 * sm.cell_size;
                sm.y_min = section_bottom;
                sm.no_data_value = meta.no_data_value;
                const std::string path = diagnostic_path("", frame, so.label + "_unit_code", ".tif");
                loader.write_full(codes, sm, path, lsdtt::raster_output_format::gtiff,
                                  lsdtt::lsdtt_pixel_type::int16);
                write_unit_qml(path, distinct_names);

                // The surface along the section, exactly as in the elevation raster.
                std::ofstream csv(diagnostic_path("", frame, so.label + "_profile", ".csv"));
                csv << "distance,along,x,y,column,row,surface_elevation,cumulative_uplift,"
                       "surface_code,surface_name\n" << std::setprecision(12);
                for (std::size_t j = 0; j < sec.cells.size(); ++j)
                {
                    const std::size_t cell = sec.cells[j];
                    const int r = static_cast<int>(cell / static_cast<std::size_t>(meta.n_cols));
                    const int c = static_cast<int>(cell % static_cast<std::size_t>(meta.n_cols));
                    csv << sec.along[j] - sec.along.front() << "," << sec.along[j] << ","
                        << lsdtt::lsdtt_cell_centre_x(meta, c) << ","
                        << lsdtt::lsdtt_cell_centre_y(meta, r) << "," << c << "," << r << ",";
                    if (valid[cell] && units[cell] >= 0)
                    {
                        const std::size_t layer = static_cast<std::size_t>(units[cell]);
                        csv << z[cell] << "," << uc[cell] << "," << name_codes[layer] << ","
                            << csv_quote(unit_names[layer]);
                        if (!section_top_warned && static_cast<double>(z[cell]) > section_top)
                        {
                            section_top_warned = true;
                            std::cout << "NOTE: the surface reaches " << z[cell]
                                      << " m, above section_top_elevation_metres; sections "
                                         "are cut off there.\n";
                        }
                    }
                    else
                        csv << ",,,";
                    csv << "\n";
                }
            }
        }
        if (bf.at("write_phi_rasters"))
        {
            const std::vector<double> phi = geology->phi_on_grid(
                meta, rock_frame.rock_elevation(surface), valid, ifs.at("n_threads"));
            std::vector<float> out(phi.size(), nodata);
            for (std::size_t i = 0; i < phi.size(); ++i)
                if (valid[i]) out[i] = static_cast<float>(phi[i]);
            loader.write_full(out, meta, diagnostic_path("", frame, "_phi", ".tif"),
                              geology_format);
        }
        if (bf.at("write_channel_network") && write_channel_network(surface, frame) == 0)
            std::cout << "NOTE: no channel pixels in frame " << frame << " (fewer than "
                      << ifs.at("channel_network_threshold_contributing_pixels")
                      << " contributing pixels everywhere); the channel network files are empty.\n";
    };

    std::vector<int> surface_units;
    try
    {
        surface_units = units_at_surface(current);
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: " << e.what() << "\n";
        return 1;
    }

    if (starting_iteration == 0)
    {
        const std::string initial_path =
            parser.make_output_path("_initial_topography", ".tif");
        loader.write_full(
            current.get_data(), current.get_meta(), initial_path, format);
        write_diagnostics(current, "_initial");
        write_geology(current, surface_units, "_initial");
    }

    // -------------------------------------------------------------------------
    // Step 5 - Fixed-timestep loop
    //
    // Each step:
    //   a. K and D of the rock at the surface (phi at zeta - Uc) become the
    //      erodibility and hillslope diffusivity fields
    //   b. run_lem_step: uniform uplift and base level, flow routing (on the
    //      start-of-step surface) and fluvial incision, ADI hillslope
    //      diffusion and boundary restoration
    //   c. the step's uplift is added to the cumulative uplift Uc, so the
    //      surface rock is found at zeta - Uc again
    // -------------------------------------------------------------------------
    lsdtt::lsdtt_hillslope_newton_workspace hillslope_workspace;
    lsdtt::lsdtt_hillslope_explicit_fv_workspace explicit_fv_workspace;
    for (int iteration = starting_iteration + 1;
         iteration <= ifs.at("number_of_iterations"); ++iteration)
    {
        // Step 5a - Erodibility and diffusivity from the rock at the surface
        options.erodibility_field =
            lsdtt::lsdtt_potential_stratigraphy::map_units(surface_units, unit_K);
        options.hillslope_diffusivity_field =
            lsdtt::lsdtt_potential_stratigraphy::map_units(surface_units, unit_D);

        // Step 5b - Advance one timestep
        std::pair<lsdtt::lsdtt_raster_cpu, lsdtt::lsdtt_lem_step_stats> result;
        try
        {
            stdout_silencer silence_core_output;
            result = lsdtt::run_lem_step(
                current, options, boundary_flats, &hillslope_workspace,
                &explicit_fv_workspace, nullptr);
        }
        catch (const std::exception& e)
        {
            std::cerr << "\nFATAL: at iteration " << iteration << ": " << e.what() << "\n";
            return 1;
        }
        current = std::move(result.first);

        // Step 5c - Track the cumulative uplift, then find the new surface rock
        rock_frame.add_uplift(static_cast<double>(options.uplift_rate),
                              static_cast<double>(options.timestep), valid);
        try
        {
            surface_units = units_at_surface(current);
        }
        catch (const std::exception& e)
        {
            std::cerr << "\nFATAL: at iteration " << iteration << ": " << e.what() << "\n";
            return 1;
        }

        const int progress_interval = ifs.at("progress_reporting_interval");
        if (progress_interval > 0 &&
            (iteration % progress_interval == 0 ||
             iteration == ifs.at("number_of_iterations")))
        {
            std::cout << "\rIteration: " << iteration
                      << "     Time: " << iteration * ff.at("timestep")
                      << " yr" << std::flush;
        }

        // Step 5d - Write scheduled elevation, diagnostics and geology
        if (ifs.at("frequency_of_output_writing") > 0 &&
            iteration % ifs.at("frequency_of_output_writing") == 0)
        {
            const std::string frame = "_model_iteration_" + std::to_string(iteration);
            const std::string path = parser.make_output_path(frame, ".tif");
            loader.write_full(
                current.get_data(), current.get_meta(), path, format);
            write_diagnostics(current, frame);
            write_geology(current, surface_units, frame);
        }
    }
    std::cout << "\n";
    // -------------------------------------------------------------------------
    // Step 6 - Write final elevation, diagnostics, geology and statistics
    // -------------------------------------------------------------------------
    const std::string final_path =
        parser.make_output_path("_modelled_topography", ".tif");
    loader.write_full(
        current.get_data(), current.get_meta(), final_path, format);
    write_diagnostics(current, "_modelled");
    write_geology(current, surface_units, "_modelled");

    std::vector<std::size_t> unit_counts(distinct_names.size(), 0);
    std::size_t n_valid = 0;
    for (int u : surface_units)
        if (u >= 0)
        {
            ++unit_counts[static_cast<std::size_t>(name_codes[static_cast<std::size_t>(u)])];
            ++n_valid;
        }
    std::cout << "\nUnits exposed at the final surface (by name):\n";
    for (std::size_t k = 0; k < distinct_names.size(); ++k)
        std::cout << "  " << std::left << std::setw(20) << distinct_names[k] << std::right
                  << std::setw(8) << std::fixed << std::setprecision(2)
                  << (n_valid ? 100.0 * static_cast<double>(unit_counts[k]) /
                                    static_cast<double>(n_valid) : 0.0)
                  << " %\n";
    std::cout.unsetf(std::ios::floatfield);
    std::cout << std::setprecision(6);

    parser.print_parameters();
    std::cout << "\nlsdtt-litho-lem: done.\n";
    return run_record.succeed();
}
