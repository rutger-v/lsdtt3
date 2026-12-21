// lsdtt-lem.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd and Rutger Vervoordeldonk
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// lsdtt-lem
//
// 
//
// Simple landscape evolution model (LEM) that has evolved from MuddPILE and DONKmodel. 
//  It has options for using:
//   - D8 flow routing (O'Callaghan & Mark 1984) or
//     D-infinity flow routing (Tarboton 1997)
//   - Implicit stream-power fluvial incision (Braun & Willett 2013 in the 
//     case of single flow receivers, or Anand et al. 2020 for multiple flow)
//   - Snapping to steady state with both fluvial only and either linear or nonlinear sediment flux laws
//   - Cidre finite-volume hillslope transport (Carretier et al. 2016)
//
// Usage:
//   lsdtt-lem <path> <parameter_file>
//   lsdtt-lem <parameter_file>   (path assumed to be ./)
//   lsdtt-lem -h                 (print help and exit)
//   lsdtt-lem -v                 (print version and exit)
//   lsdtt-lem -c                 (print citation and exit)
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../src/core/lsdtt_data_loader.hpp"
#include "../src/core/lsdtt_common_parameters.hpp"
#include "../src/core/lsdtt_param_parser.hpp"
#include "../src/core/lsdtt_run_record.hpp"
#include "../src/core/lsdtt_raster_meta.hpp"
#include "../src/cpu/lsdtt_lem_cpu.hpp"
#include "../src/cpu/lsdtt_lem_input_grid_cpu.hpp"
#include "../src/cpu/lsdtt_lem_parameter_rasters_cpu.hpp"
#include "../src/cpu/lsdtt_stream_power_cpu.hpp"
#include "../src/cpu/lsdtt_raster_cpu.hpp"
#include "../src/cpu/lsdtt_raster_flow_preprocessing_cpu.hpp"
#include "../src/cpu/lsdtt_raster_synthetic_surfaces_cpu.hpp"
#include "../src/cpu/lsdtt_steady_state_cpu.hpp"
#include "../src/cpu/lsdtt_hillslope_steady_state_cpu.hpp"
#include "../src/cpu/lsdtt_hillslope_newton_cpu.hpp"
#include "../src/cpu/lsdtt_hillslope_particle_io.hpp"
#include "../src/cpu/lsdtt_hillslope_peclet_cpu.hpp"
#include "../src/cpu/lsdtt_valley_spacing_cpu.hpp"
#include "../src/cpu/lsdtt_lem_timestep_cpu.hpp"
#include "../src/cpu/lsdtt_landscape_equilibration_cpu.hpp"
#include "../src/cpu/lsdtt_critical_slope_cpu.hpp"
#include "../src/cpu/lsdtt_raster_surface_metrics_cpu.hpp"
#include "../src/cpu/lsdtt_flowgraph_cpu.hpp"
#include "../src/utils/lsdtt_string_utils.hpp"
#include "../src/core/lsdtt_secret.hpp"
#include "../src/cpu/lsdtt_synthetic_domain_cpu.hpp"

static const std::string k_status   = "experimental";
static const std::string k_citation =
    "Mudd et al. (2023) LSDTopoTools2. "
    "Anand et al. (2020) Env. Modell. Softw. 134:104803. "
    "Carretier et al. (2016) Earth Surf. Dyn. 4:37-55. "
    "lsdtt3: " + lsdtt::lsdtt3_citation_url();
static const std::string k_tool_name = "lsdtt-lem";

// -----------------------------------------------------------------------------
// print_banner
// -----------------------------------------------------------------------------
static void print_banner()
{
    std::cout
        << "================================================================\n"
        << "|| Welcome to lsdtt-lem                                       ||\n"
        << "|| This is a simple landscape evolution model                 ||\n"
        << "|| but keeps getting more complicated through time            ||\n"
        << "|| used for simple experiment, use landlab or similar if you  ||\n"
        << "|| want a full fat lem.                                       ||\n"
        << "|| Part of lsdtt3 by Simon M. Mudd and Rutger Vervoordeldonk  ||\n"
        << "|| This is actually a family of lems carefully hand-crafted   ||\n"
        << "|| to support individual research projects. But maybe you,    ||\n"
        << "|| our clever and dedicated users, will find one of them      ||\n"
        << "|| useful.                                                    ||\n"
        << "|| One of these models used to be called MuddPILE, because    ||\n"
        << "|| SMM thought it was funny, despite nobody ever laughing.    ||\n"
        << "================================================================\n"
        << "|| lsdtt3 version : " << lsdtt::lsdtt3_package_version() << "\n"
        << "|| Status         : " << k_status
        << (k_status == "stable" ? "" : " -- not yet fully tested") << "\n"
        << "================================================================\n"
        << "|| Citation : " << k_citation << "\n"
        << "|| Docs     : " << lsdtt::lsdtt3_cli_documentation_url(k_tool_name) << "\n"
        << "|| -h       : help explaining the parameters\n"
        << "================================================================\n"
        << "Evolves loaded or synthetic topography through geomorphic processes.\n"
        << "For one-shot surfaces and ground-truth fixtures use\n"
        << "lsdtt-synthetic-surfaces; for optimised drainage topology use\n"
        << "lsdtt-synthetic-networks.\n\n";
}

// -----------------------------------------------------------------------------
// write_hillshade_png
//
// Computes a hillshade from the given raster and writes it as a PNG.
// Always writes PNG regardless of the model's write_output_format setting.
// -----------------------------------------------------------------------------
static std::string fmt_ext(lsdtt::raster_output_format fmt)
{
    return (fmt == lsdtt::raster_output_format::png) ? ".png" : ".tif";
}

static void write_hillshade_png(
    lsdtt::lsdtt_data_loader&      loader,
    const lsdtt::lsdtt_raster_cpu& raster,
    const std::string&             path,
    double azimuth,
    double altitude,
    double z_factor)
{
    const lsdtt::lsdtt_raster_cpu hs =
        lsdtt::compute_hillshade(raster, azimuth, altitude, z_factor);
    loader.write_full(hs.get_data(), hs.get_meta(), path,
                      lsdtt::raster_output_format::png);
}

static std::string diagnostic_path(
    const std::string& directory,
    const std::string& write_fname,
    const std::string& frame,
    const std::string& suffix)
{
    if (directory.empty()) return write_fname + frame + suffix + ".png";
    std::string path = directory;
    if (path.back() != '/' && path.back() != '\\') path += '/';
    return path + write_fname + frame + suffix + ".png";
}

static void remove_png_sidecars(const std::string& path)
{
    std::remove((path + ".aux.xml").c_str());
    std::remove((path.substr(0, path.size() - 4) + ".pgw").c_str());
    std::remove((path.substr(0, path.size() - 4) + ".wld").c_str());
}

static void write_intermediate_diagnostics(
    lsdtt::lsdtt_data_loader& loader,
    const lsdtt::lsdtt_raster_cpu& raster,
    const std::string& write_fname,
    const std::string& frame,
    const std::string& hillshade_path,
    const std::string& drainage_path,
    bool write_hillshade,
    bool write_drainage,
    bool keep_sidecars,
    const std::string& boundary_conditions,
    int n_threads,
    double hillshade_azimuth,
    double hillshade_altitude,
    double hillshade_z_factor)
{
    if (write_hillshade)
    {
        const std::string path = diagnostic_path(
            hillshade_path, write_fname, frame, "_hillshade");
        write_hillshade_png(loader, raster, path, hillshade_azimuth,
                            hillshade_altitude, hillshade_z_factor);
        if (!keep_sidecars) remove_png_sidecars(path);
    }
    if (write_drainage)
    {
        const std::string path = diagnostic_path(
            drainage_path, write_fname, frame, "_log10_dinf_drainage_area");
        lsdtt::lsdtt_flowgraph_options fg_opts;
        fg_opts.method = lsdtt::lsdtt_flowgraph_method::d_infinity;
        fg_opts.boundary_conditions = boundary_conditions;
        fg_opts.n_threads = n_threads;
        lsdtt::lsdtt_flowgraph_cpu flowgraph(
            raster.get_data_array(), raster.get_mask_array(), raster.get_meta(), fg_opts);
        lsdtt::lsdtt_raster_result area = flowgraph.accumulate_raster();
        float max_log_area = -std::numeric_limits<float>::infinity();
        for (std::size_t i = 0; i < area.data.size(); ++i)
            if (area.mask[i] != 0 && area.data[i] > 0.0f)
                max_log_area = std::max(max_log_area, std::log10(area.data[i]));
        for (std::size_t i = 0; i < area.data.size(); ++i)
        {
            if (area.mask[i] == 0 || area.data[i] <= 0.0f)
                area.data[i] = area.meta.no_data_value;
            else
                area.data[i] = max_log_area - std::log10(area.data[i]);
        }
        loader.write_full(area.data, area.meta, path,
                          lsdtt::raster_output_format::png);
        if (!keep_sidecars) remove_png_sidecars(path);
    }
}




// =============================================================================
// main
// =============================================================================

int main(int argc, char* argv[])
{
    if (!lsdtt::lsdtt_param_parser::help_json_requested(argc, argv))
        print_banner();

    lsdtt::lsdtt_cli_args cli_args = lsdtt::lsdtt_param_parser::parse_args_deferred(
        argc, argv, k_tool_name, k_status, k_citation);

    // -------------------------------------------------------------------------
    // Parameter file
    // -------------------------------------------------------------------------
    
    // -------------------------------------------------------------------------
    // Parameter declarations
    // -------------------------------------------------------------------------
    std::map<std::string, bool>        bool_default_map;
    std::map<std::string, float>       float_default_map;
    std::map<std::string, int>         int_default_map;
    std::map<std::string, std::string> string_default_map;
    std::map<std::string, double>      double_default_map;
    lsdtt::lsdtt_help_registry help_map;

    // --- DEM loading vs synthetic surface ---
    bool_default_map["read_initial_dem"] = false;
    help_map["read_initial_dem"] = {"bool","false",
        "Load initial topography from read_fname instead of building a synthetic surface.",
        "If true, the read_path / read_fname / read_ext from the parameter file are used.",
        "DEM loading vs synthetic surface", "param", ""};

    // --- Grid (when not loading a DEM) ---
    lsdtt::declare_synthetic_dimensions_parameters(int_default_map, help_map);
    lsdtt::declare_synthetic_cell_size_parameter(float_default_map, help_map);
    int_default_map["n_rows"] = 200;
    help_map["n_rows"][1] = "200";
    int_default_map["n_cols"] = 400;
    help_map["n_cols"][1] = "400";
    float_default_map["cell_size_metres"] = 30.0f;
    help_map["cell_size_metres"][1] = "30";
    
    string_default_map["synthetic_crs_wkt"] = "";
    help_map["synthetic_crs_wkt"] = {"string","",
        "Coordinate Reference System WKT string for synthetic surfaces.",
        "If left empty (the default), the grid is centred on Watopia (Teanu Island) in "
        "EPSG:32758 (WGS 84 / UTM zone 58S). A supplied WKT puts the lower-left corner at 0E, 0N.",
        "Grid (when not loading a DEM)", "param", ""};

    // --- Initial conditions ---
    lsdtt::declare_synthetic_noise_type_parameter(string_default_map, help_map);

    float_default_map["max_initial_elevation"] = 1.0f;
    help_map["max_initial_elevation"] = {"float","1.0",
        "Max elevation of white-noise surface (m). Min is 0.",
        "Used when noise_type is white_noise.",
        "Initial conditions", "param", ""};

    lsdtt::declare_synthetic_noise_target_stddev_parameter(
        float_default_map, help_map);

    int_default_map["noise_blur_passes"] = 6;
    help_map["noise_blur_passes"] = {"int","6",
        "Number of blur passes for red_noise surface generation.",
        "",
        "Initial conditions", "param", ""};

    float_default_map["diamond_square_roughness"] = 0.55f;
    help_map["diamond_square_roughness"] = {"float","0.55",
        "Roughness exponent (0-1) for diamond-square surface. Higher = rougher.",
        "",
        "Initial conditions", "param", ""};

    lsdtt::declare_synthetic_random_seed_parameter(int_default_map, help_map);

    float_default_map["parabola_relief"] = 0.0f;
    help_map["parabola_relief"] = {"float","0",
        "Peak elevation (m) of a N-S parabola added to random initial surfaces.",
        "The parabola is zero at the north and south boundaries and peaks at the "
        "centre row. Adding it biases drainage toward both N/S boundaries, reducing "
        "internal basins. Set > 0 to enable; typical values 2-5x the noise relief.",
        "Initial conditions", "param", ""};

    float_default_map["initial_surface_slope"] = 0.0001f;
    help_map["initial_surface_slope"] = {"float","0.0001",
        "Small regional slope added to generated surfaces toward the nearest "
        "declared open boundary. Prevents unresolved flats and gives initial flow "
        "a boundary-consistent direction. Set to 0 to disable.",
        "",
        "Initial conditions", "param", ""};

    float_default_map["post_breach_noise_relief"] = 0.0f;
    help_map["post_breach_noise_relief"] = {"float","0",
        "Half-amplitude (m) of uniform noise added after breaching the initial surface.",
        "Breaking up post-breach flats prevents unnaturally regular drainage. "
        "Set > 0 to enable; typical values 0.01-0.1 m. "
        "Breaching is performed whenever parabola_relief > 0 or post_breach_noise_relief > 0.",
        "Initial conditions", "param", ""};

    bool_default_map["fill_initial_surface"] = false;
    help_map["fill_initial_surface"] = {"bool","false",
        "Apply pit-filling to the initial surface before running.",
        "Applied after breaching/noise conditioning when those are also enabled.",
        "Initial conditions", "param", ""};

    float_default_map["fill_min_slope"] = 0.0001f;
    help_map["fill_min_slope"] = {"float","0.0001",
        "Minimum slope imposed by pit filling.",
        "Used when fill_initial_surface is true.",
        "Initial conditions", "param", ""};

    // --- Sinuous Boundaries ---
    bool_default_map["enable_sinuous_n_boundary"] = false;
    help_map["enable_sinuous_n_boundary"] = {"bool","false",
        "Apply a sinuous (sine wave) mask to the North domain boundary.", "",
        "Sinuous Boundaries", "switch", ""};

    float_default_map["sinuous_n_amplitude_fraction"] = 0.25f;
    help_map["sinuous_n_amplitude_fraction"] = {"float","0.25",
        "Amplitude of the North sinuous boundary as a fraction of total N-S domain length.", 
        "This can max be 0.25, as it create waves that span half the N-S domain.",
        "Sinuous Boundaries", "param", ""};

    int_default_map["sinuous_n_n_waves"] = 1;
    help_map["sinuous_n_n_waves"] = {"int","1",
        "Number of complete sine waves along the North boundary.", "",
        "Sinuous Boundaries", "param", ""};

    float_default_map["sinuous_n_phase_offset"] = 0.0f;
    help_map["sinuous_n_phase_offset"] = {"float","0.0",
        "Phase offset of the North sinuous boundary as a fractional value [0, 1].", "",
        "Sinuous Boundaries", "param", ""};

    bool_default_map["enable_sinuous_s_boundary"] = false;
    help_map["enable_sinuous_s_boundary"] = {"bool","false",
        "Apply a sinuous (sine wave) mask to the South domain boundary.", "",
        "Sinuous Boundaries", "switch", ""};

    float_default_map["sinuous_s_amplitude_fraction"] = 0.25f;
    help_map["sinuous_s_amplitude_fraction"] = {"float","0.25",
        "Amplitude of the South sinuous boundary as a fraction of total N-S domain length.",
        "This can max be 0.25, as it create waves that span half the N-S domain.",
        "Sinuous Boundaries", "param", ""};

    int_default_map["sinuous_s_n_waves"] = 1;
    help_map["sinuous_s_n_waves"] = {"int","1",
        "Number of complete sine waves along the South boundary.", "",
        "Sinuous Boundaries", "param", ""};

    float_default_map["sinuous_s_phase_offset"] = 0.0f;
    help_map["sinuous_s_phase_offset"] = {"float","0.0",
        "Phase offset of the South sinuous boundary as a fractional value [0, 1].", "",
        "Sinuous Boundaries", "param", ""};


    // --- Process switches ---
    bool_default_map["enable_d8_fluvial_erosion"] = true;
    help_map["enable_d8_fluvial_erosion"] = {"bool","true",
        "Enable D8 stream-power fluvial incision.",
        "D8 with n=1 always uses closed-form and is therefore very stable. "
        "For other n uses Newton-Raphson.",
        "Process switches", "switch", ""};

    bool_default_map["enable_dinf_fluvial_erosion"] = false;
    help_map["enable_dinf_fluvial_erosion"] = {"bool","false",
        "Enable D-infinity stream-power fluvial incision.",
        "Uses stable closed-form for n=1 only on nodes that have only a single "
        "receiver, otherwise uses Newton-Raphson.",
        "Process switches", "switch", ""};

    string_default_map["fluvial_incision_algorithm_choice"] = "implicit";
    help_map["fluvial_incision_algorithm_choice"] = {"string","implicit",
        "D8 fluvial incision scheme: implicit or tvd.",
        "implicit: the Braun & Willett (2013) sweep, stable at any timestep but first order, so a "
        "knickpoint spreads to about sqrt(dx (1 + C) X) after travelling X, where C is the Courant "
        "number of the step (reported per step in _model_elevation_stats.csv). "
        "tvd: an explicit flux-limited scheme (after Campforts et al. 2017) in an erodibility-weighted "
        "chi coordinate, substepped within the timestep at fluvial_cfl_safety; knickpoints stay a few "
        "cells wide. The steady state is the same as implicit's under uniform uplift. Needs D8 routing.",
        "Process switches", "param", "enable_d8_fluvial_erosion"};
    float_default_map["fluvial_cfl_safety"] = 0.9f;
    help_map["fluvial_cfl_safety"] = {"float","0.9",
        "Courant number of each tvd fluvial substep, in (0, 1].",
        "Only used when fluvial_incision_algorithm_choice is tvd. Lower values take more substeps.",
        "Process switches", "param", "fluvial_incision_algorithm_choice"};
    string_default_map["fluvial_flux_limiter_algorithm_choice"] = "van_leer";
    help_map["fluvial_flux_limiter_algorithm_choice"] = {"string","van_leer",
        "Flux limiter of the tvd fluvial scheme: van_leer, minmod, mc, superbee or upwind.",
        "upwind is first order (no limiter). The others are second order where the profile is smooth "
        "and differ in how sharp they keep a knickpoint and how far the slope above it overshoots. "
        "Only used when fluvial_incision_algorithm_choice is tvd.",
        "Process switches", "param", "fluvial_incision_algorithm_choice"};

    bool_default_map["enable_hillslope_transport"] = false;
    help_map["enable_hillslope_transport"] = {"bool","false",
        "Enable hillslope transport.",
        "The flux law is chosen by enable_nonlinear_hillslopes and the solver by hillslope_model; "
        "by default linear diffusion solved by backward Euler.",
        "Process switches", "switch", ""};

    bool_default_map["enable_nonlinear_hillslopes"] = false;
    help_map["enable_nonlinear_hillslopes"] = {"bool","false",
        "Use the nonlinear (Roering et al. 1999) hillslope flux law instead of linear diffusion.",
        "Requires enable_hillslope_transport. With hillslope_model: auto it picks the solver: "
        "linear_implicit when false, roering_explicit_fv (rkl2 integrator) when true. It also sets "
        "the law for cidre. Models named after a law ignore it: roering_implicit and "
        "roering_explicit_fv are always nonlinear, linear_implicit and adi always linear. In a "
        "steady-state solve it is read only for cidre; linear and roering set the flag themselves.",
        "Process switches", "switch", ""};

    bool_default_map["critical_slope_clamp_only"] = false;
    help_map["critical_slope_clamp_only"] = {"bool","false",
        "With hillslope_ss_model: critical_slope, LOWER cells above the target "
        "gradient instead of imposing it everywhere.",
        "The default imposes z = z_receiver + dx*S_c on every hillslope cell, "
        "manufacturing a landscape of uniform critical slopes and destroying "
        "whatever form the input had. Clamping preserves the input wherever it is "
        "already admissible and cuts back only the super-critical parts. "
        "Intended for handing an equilibrated LINEAR landscape to a Roering run: "
        "linear diffusion has no critical slope, so its steady state routinely "
        "carries gradients above S_c where the Roering flux law is singular. "
        "NOTE this limits the gradient ALONG THE FLOW PATH, not the full gradient "
        "magnitude the flux law uses -- cross-slope can still exceed S_c, so use "
        "critical_slope_clamp_fraction to leave headroom.",
        "Process switches", "switch", ""};

    float_default_map["critical_slope_clamp_fraction"] = 0.0f;
    help_map["critical_slope_clamp_fraction"] = {"float","0",
        "Multiply S_c by this before clamping. 0 = use S_c unchanged.",
        "Clamping to exactly S_c leaves the Roering flux law at its singularity, "
        "where alpha = 1/(1-(S/S_c)^2) diverges. Clamping to 0.9 S_c gives "
        "alpha ~ 5, and 0.8 gives alpha ~ 2.8 -- both comfortably solvable. It "
        "also leaves headroom for the cross-slope component that the along-flow "
        "clamp does not control.",
        "Process switches", "param", ""};

    bool_default_map["adaptive_timestep"] = false;
    help_map["adaptive_timestep"] = {"bool","false",
        "Adapt the LEM timestep to keep the coupled solve accurate.",
        "Both halves of a coupled run can be unconditionally STABLE and the run "
        "still be wrong at a large timestep: stability describes one operator, "
        "accuracy of an operator-split PAIR is a different question. The "
        "controller keys on the achieved maximum local elevation change of each "
        "step against the relief across one cell (dx * median gradient), holding "
        "that ratio near timestep_target_ratio. It shrinks faster than it grows, "
        "because an oversized step corrupts the landscape while an undersized one "
        "only costs time. `timestep` becomes the starting value.",
        "Timestep control", "switch", ""};

    float_default_map["timestep_target_ratio"] = 0.7f;
    help_map["timestep_target_ratio"] = {"float","0.7",
        "Target for (elevation change per step) / (relief across one cell).",
        "Measured on a 200x200 grid at 5 m: ratios of 0.13-0.67 gave 4-5% "
        "grid-scale roughness and a stable hillslope length; 2.67 gave 12.2% "
        "roughness and a hillslope length wrong by 5.7x, while still converging "
        "and still reporting ~99% of the uplift rate. Used both by the pre-run "
        "check and, with adaptive_timestep, by the controller.",
        "Timestep control", "param", ""};

    float_default_map["steady_state_dz_tolerance"] = 1.0e-4f;
    help_map["steady_state_dz_tolerance"] = {"float","0.0001",
        "Stop early when no cell moves more than this in one step (m).",
        "The run ends at whichever comes first: this steady-state criterion or "
        "run_until_time / number_of_iterations. Convergence is REFUSED while the "
        "timestep is below steady_state_min_dt_fraction of its initial value, "
        "because an absolute per-step tolerance is trivially met by a collapsing "
        "timestep while the landscape is still evolving as fast as ever. Set 0 to "
        "disable early stopping.",
        "Timestep control", "param", ""};

    float_default_map["steady_state_rate_tolerance"] = 0.0f;
    help_map["steady_state_rate_tolerance"] = {"float","0",
        "Steady state as a RATE (m/yr), dt-independent. 0 = use the per-step "
        "tolerance alone.",
        "The per-step tolerance is dt-dependent: halving the timestep halves every "
        "change without the landscape being any steadier (the same relaxed "
        "landscape measured 0.006 m/step at dt = 250 and 0.029 m/step at dt = "
        "2000). A rate means the same thing at any timestep. The measured floor "
        "for a coupled run is 1.4e-5 to 2.8e-5 m/yr -- 3.6-7.0% of the uplift rate "
        "-- set by continual reorganisation of the drainage network, so a tolerance "
        "below that cannot be met however long the run goes. A sensible choice is "
        "a small fraction of uplift_rate.",
        "Timestep control", "param", ""};

    int_default_map["steady_state_patience"] = 5;
    help_map["steady_state_patience"] = {"int","5",
        "Consecutive steps below tolerance before declaring steady state.",
        "One quiet step can happen by accident.",
        "Timestep control", "param", ""};

    float_default_map["steady_state_min_dt_fraction"] = 0.25f;
    help_map["steady_state_min_dt_fraction"] = {"float","0.25",
        "Refuse to declare steady state while dt is below this fraction of its "
        "initial value.",
        "Guards against a collapsing adaptive timestep faking convergence.",
        "Timestep control", "param", ""};

    bool_default_map["stop_on_stall"] = false;
    help_map["stop_on_stall"] = {"bool","false",
        "End the run when a stall or oscillation is detected, rather than warning.",
        "Off by default: stall detection is heuristic, and a false positive throws "
        "away a healthy run while a false negative only costs the time the run was "
        "going to take anyway. Convergence is a definite test and always stops the "
        "run; a stall only warns unless this is set.",
        "Timestep control", "switch", ""};

    int_default_map["stall_window"] = 1000;
    help_map["stall_window"] = {"int","1000",
        "Steps over which a lack of progress is judged (0 disables).",
        "If max|dz| has not fallen over this window while still above tolerance, "
        "the run is reported as STALLED, and as OSCILLATING when the step-to-step "
        "changes alternate in sign -- a period-2 cycle, which points at the "
        "numerics (timestep too large, or a limit cycle in the nonlinear solve) "
        "rather than at needing more model time. A stalled run is NOT a converged "
        "one and must not be reported as steady state.",
        "Timestep control", "param", ""};

    float_default_map["run_until_time"] = 0.0f;
    help_map["run_until_time"] = {"float","0",
        "Run until this much model time has elapsed (yr). 0 = use "
        "number_of_iterations instead.",
        "With a FIXED timestep the two are equivalent, but with adaptive_timestep "
        "they are not: if the controller shrinks dt, a fixed iteration count "
        "covers proportionally less model time, and different runs in a sweep end "
        "at different times. Measured on a 7-run sweep intended to cover 6 Myr "
        "each: the runs actually reached 0.70, 1.12 and 1.26 Myr because dt fell "
        "by up to 15x. Set this instead of number_of_iterations whenever the "
        "timestep adapts. number_of_iterations then acts as a safety cap.",
        "Timestep control", "param", ""};

    float_default_map["timestep_min"] = 0.0f;
    help_map["timestep_min"] = {"float","0",
        "Floor for the adaptive timestep (yr). 0 = timestep / 100.",
        "", "Timestep control", "param", ""};

    float_default_map["timestep_max"] = 0.0f;
    help_map["timestep_max"] = {"float","0",
        "Ceiling for the adaptive timestep (yr). 0 = timestep * 100.",
        "", "Timestep control", "param", ""};

    bool_default_map["hillslope_force_sor"] = false;
    help_map["hillslope_force_sor"] = {"bool","false",
        "Force the legacy SOR + Picard steady-state solver instead of Newton.",
        "Steady-state hillslope solves default to Newton, which is faster and more "
        "accurate for the linear problem and converges near Sc where Picard "
        "limit-cycles. SOR is still used automatically when Newton is unavailable "
        "(a build without Eigen) or fails to converge; this switch forces it for "
        "comparison or reproduction of an older run. With SOR the nonlinear "
        "operator needs hillslope_sor_omega set low (0.3-0.5); the auto value is "
        "the LINEAR optimum and diverges.",
        "Process switches", "switch", ""};

    string_default_map["hillslope_model"] = "auto";
    help_map["hillslope_model"] = {"string","auto",
        "Hillslope transport model: auto, linear_implicit, roering_explicit_fv, roering_implicit, "
        "adi, or cidre.",
        "auto: linear_implicit, or roering_explicit_fv when enable_nonlinear_hillslopes is true. "
        "linear_implicit: linear diffusion D*grad^2z by backward Euler (Newton, which for a "
        "linear law is one solve per step, with the factorisation reused at a fixed timestep). "
        "roering_explicit_fv: Roering (1999) nonlinear law by conservative soft-critical face "
        "transfers, integrated by explicit_fv_integrator (default auto, which uses rkl2), with "
        "optional bounded "
        "nonlocal transport and sparse Lagrangian tracing; permits finite-lived "
        "slopes above Sc and is the recommended fast nonlinear transient model. "
        "roering_implicit: unconditionally-stable implicit solver for the Roering (1999) "
        "nonlinear law, always nonlinear. Steady-state runs use Newton; transient runs use "
        "backward Euler with adaptive sub-stepping. Channels are Dirichlet sinks from the area "
        "threshold or channel_mask_fname. "
        "cidre: Carretier et al. (2016) finite-volume forward sweep using D-inf routing; "
        "explicit, so CFL-limited, but stable as slopes approach Sc via slope-restoration. "
        "Works with an emergent channel network (incision_threshold_specific_area = 0); "
        "since 2026-08-27 roering_implicit does too, for transient runs. "
        "adi: Crank-Nicolson implicit linear diffusion using uncoupled ADI sweeps "
        "(transient only; steady-state runs use Newton regardless). "
        "NOTE: 'linear' and 'roering' select EXPLICIT solvers and are run as asked: "
        "they are CFL-limited and less stable than the implicit path, and are retained "
        "for testing and for builds without Eigen. They are NOT redirected to "
        "roering_implicit -- if you want the implicit solver, ask for it by name. "
        "Requires enable_hillslope_transport.",
        "Process switches", "param", ""};

    float_default_map["explicit_fv_r_match"] = 0.99f;
    help_map["explicit_fv_r_match"] = {"float","0.99",
        "Slope ratio below which explicit finite-volume transport exactly follows Roering.",
        "Above this ratio the mobility follows a finite tangent continuation. "
        "Only used when hillslope_model is roering_explicit_fv.",
        // The parent slot names the PARAMETER this one depends on, so the help
        // renderer can nest it. A condition on that parameter's value belongs
        // in the guidance text above, not here.
        "Explicit finite-volume hillslopes", "param", "hillslope_model"};
    float_default_map["explicit_fv_cfl_safety"] = 0.9f;
    help_map["explicit_fv_cfl_safety"] = {"float","0.9",
        "Stability safety factor in (0,1].",
        "Only used when hillslope_model is roering_explicit_fv.",
        "Explicit finite-volume hillslopes", "param", "hillslope_model"};
    string_default_map["explicit_fv_integrator"] = "auto";
    help_map["explicit_fv_integrator"] = {"string","auto",
        "Time integrator of the explicit finite-volume hillslopes: ftcs, rkl2 or auto.",
        "ftcs: forward Euler, subcycled at its stability limit. rkl2: second-order "
        "Runge-Kutta-Legendre super-time-stepping (Meyer et al. 2014) with error control; faster "
        "where ftcs would need many substeps (fine grids, slopes near critical_hillslope_slope). "
        "auto (default): rkl2, except ftcs when ftcs needs at most three substeps (the same "
        "cost as the smallest rkl2 superstep) and with nonlocal transport or particles, where "
        "rkl2 is not available. Only used when hillslope_model is "
        "roering_explicit_fv.",
        "Explicit finite-volume hillslopes", "param", "hillslope_model"};
    float_default_map["explicit_fv_rkl2_error_tolerance_metres"] = 1e-3f;
    help_map["explicit_fv_rkl2_error_tolerance_metres"] = {"float","1e-3",
        "Largest estimated error of one rkl2 superstep, at any cell (m). 0 = no error control.",
        "Without it only stability limits the superstep, and a long timestep on rough terrain can "
        "be stable and wrong.",
        "Explicit finite-volume hillslopes", "param", "explicit_fv_integrator"};
    int_default_map["explicit_fv_rkl2_max_stages"] = 81;
    help_map["explicit_fv_rkl2_max_stages"] = {"int","81",
        "Most stages in one rkl2 superstep (>= 3; an even number is lowered by one).",
        "", "Explicit finite-volume hillslopes", "param", "explicit_fv_integrator"};
    float_default_map["explicit_fv_nonlocal_fraction"] = 0.0f;
    help_map["explicit_fv_nonlocal_fraction"] = {"float","0",
        "Fraction [0,1] of near-critical excess flux routed nonlocally.",
        "Zero gives local soft-critical transport. Only used when "
        "hillslope_model is roering_explicit_fv.",
        "Explicit finite-volume hillslopes", "param", "hillslope_model"};
    float_default_map["explicit_fv_nonlocal_activation_ratio"] = 0.8f;
    help_map["explicit_fv_nonlocal_activation_ratio"] = {"float","0.8",
        "Slope ratio at which nonlocal routing begins.",
        "Only used when explicit_fv_nonlocal_fraction is greater than 0.",
        "Explicit finite-volume hillslopes", "param", "explicit_fv_nonlocal_fraction"};
    float_default_map["explicit_fv_nonlocal_deposition_probability"] = 0.5f;
    help_map["explicit_fv_nonlocal_deposition_probability"] = {"float","0.5",
        "Per-cell geometric deposition probability for nonlocal volume.",
        "Only used when explicit_fv_nonlocal_fraction is greater than 0.",
        "Explicit finite-volume hillslopes", "param", "explicit_fv_nonlocal_fraction"};
    int_default_map["explicit_fv_nonlocal_max_hops"] = 4;
    help_map["explicit_fv_nonlocal_max_hops"] = {"int","4",
        "Maximum nonlocal travel distance in cells (>=2).",
        "Only used when explicit_fv_nonlocal_fraction is greater than 0.",
        "Explicit finite-volume hillslopes", "param", "explicit_fv_nonlocal_fraction"};
    bool_default_map["enable_hillslope_particles"] = false;
    help_map["enable_hillslope_particles"] = {"bool","false",
        "Track sparse Lagrangian sediment superparticles.",
        "Only valid when hillslope_model is roering_explicit_fv.",
        "Hillslope particle tracing", "switch", "hillslope_model"};
    int_default_map["hillslope_particle_inverse_density"] = 100;
    help_map["hillslope_particle_inverse_density"] = {"int","100",
        "Active cells represented per seeded superparticle.",
        "100 is the validated standard; smaller values seed more particles.",
        "Hillslope particle tracing", "param", "enable_hillslope_particles"};
    float_default_map["hillslope_particle_mixing_depth"] = 1.0f;
    help_map["hillslope_particle_mixing_depth"] = {"float","1",
        "Well-mixed active-layer depth represented by particles (m).", "",
        "Hillslope particle tracing", "param", "enable_hillslope_particles"};
    int_default_map["hillslope_particle_seed"] = 1;
    help_map["hillslope_particle_seed"] = {"int","1",
        "Deterministic particle sampling seed.", "",
        "Hillslope particle tracing", "param", "enable_hillslope_particles"};
    string_default_map["hillslope_particle_restart_fname"] = "";
    help_map["hillslope_particle_restart_fname"] = {"string","",
        "Particle CSV to restart from, relative to read_path.",
        "Empty seeds a new population.",
        "Hillslope particle tracing", "file", "enable_hillslope_particles"};

    // --- backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit) ---
    float_default_map["hillslope_implicit_relaxation_omega"] = 0.7f;
    help_map["hillslope_implicit_relaxation_omega"] = {"float","0.7",
        "Damped-Picard relaxation factor omega (0<omega<=1) for roering_implicit. Picard path only.",
        "Values below 1 stabilise the nonlinear iteration near Sc; the controller "
        "auto-tunes it down further on divergence. Ignored by other hillslope models.",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "param", ""};

    float_default_map["hillslope_implicit_picard_tolerance_metres"] = 1e-4f;
    help_map["hillslope_implicit_picard_tolerance_metres"] = {"float","1e-4",
        "Convergence tolerance max|delta_z| for the Picard iteration (roering_implicit). Picard path only.",
        "",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "param", ""};

    int_default_map["hillslope_implicit_picard_max_iter"] = 50;
    help_map["hillslope_implicit_picard_max_iter"] = {"int","50",
        "Maximum Picard iterations per sub-step (roering_implicit). Picard path only.",
        "",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "param", ""};

    float_default_map["hillslope_implicit_slope_ratio_cap"] = 0.99f;
    help_map["hillslope_implicit_slope_ratio_cap"] = {"float","0.99",
        "Regularised slope-ratio cap r_max (<1) bounding D_eff near Sc (roering_implicit). Picard path only.",
        "",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "param", ""};

    int_default_map["hillslope_implicit_solver_choice"] = 0;
    help_map["hillslope_implicit_solver_choice"] = {"int","0",
        "Linear solver for the Picard path of roering_implicit: 0 = SimplicialLDLT, 1 = CG+IncompleteCholesky.",
        "Picard path only. The default Newton solve chooses its own linear solver (SparseLU, switching to "
        "BiCGSTAB with ILUT for large systems) and ignores this. LDLT is robust for moderate grids; "
        "CG+IC scales better on very large grids.",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "param", ""};

    int_default_map["hillslope_implicit_time_integrator"] = 0;
    help_map["hillslope_implicit_time_integrator"] = {"int","0",
        "Time integrator for roering_implicit: 0 = backward Euler, 1 = TR-BDF2 (2nd order). Picard path only.",
        "TR-BDF2 is L-stable and time-accurate with embedded PI error control; use it for "
        "time-accurate transients rather than just the approach to steady state.",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "param", ""};

    float_default_map["hillslope_implicit_error_tolerance_metres"] = 0.0f;
    help_map["hillslope_implicit_error_tolerance_metres"] = {"float","0",
        "TR-BDF2 embedded-error tolerance (elevation units) for the PI step controller "
        "(0 = auto = a small fraction of the relief). Only used when time_integrator = 1. Picard path only.",
        "",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "param", ""};

    float_default_map["hillslope_implicit_dt_init"] = 0.0f;
    help_map["hillslope_implicit_dt_init"] = {"float","0",
        "Initial adaptive sub-step for roering_implicit (0 = auto = the LEM timestep).",
        "",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "param", ""};

    float_default_map["hillslope_implicit_dt_min"] = 0.0f;
    help_map["hillslope_implicit_dt_min"] = {"float","0",
        "Floor on the adaptive sub-step for roering_implicit (0 = auto). Picard path only; the Newton "
        "stepper uses 1e-9 of the step.",
        "",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "param", ""};

    float_default_map["hillslope_implicit_dt_max"] = 0.0f;
    help_map["hillslope_implicit_dt_max"] = {"float","0",
        "Cap on the adaptive sub-step for roering_implicit (0 = the LEM timestep). Picard path only; "
        "the Newton stepper caps at the LEM timestep.",
        "",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "param", ""};

    string_default_map["channel_mask_fname"] = "";
    help_map["channel_mask_fname"] = {"string","",
        "Optional raster (in read_path) whose cells > 0.5 are fixed-elevation channel "
        "pixels for the hillslope Dirichlet set, overriding the drainage-area threshold.",
        "Must lie on the model grid (rows, cols, cell size, origin and CRS), or be placed on it "
        "by input_raster_placement, like erodibility_fname. Empty (default) = derive channels "
        "from incision_threshold_specific_area. Useful for prescribed-channel / hillslope-strip "
        "runs.",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "param", ""};

    bool_default_map["hold_channel_mask_fixed"] = false;
    help_map["hold_channel_mask_fixed"] = {"bool","false",
        "Hold the channel_mask_fname pixels at fixed elevation through every step.",
        "Requires channel_mask_fname. The masked pixels join the open-edge boundary "
        "pixels as fixed-elevation cells, so uplift does not lift the channel network "
        "away from the hillslopes relaxing toward it. Use for hillslopes-only runs on a "
        "frozen network; leave false for coupled runs where the channels must incise.",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "param", ""};

    bool_default_map["write_channel_mask_raster"] = false;
    help_map["write_channel_mask_raster"] = {"bool","false",
        "Write the hillslope Dirichlet channel mask (1 = channel).",
        "Output file: <write_fname>_channel_mask.tif for the final topography, plus "
        "<write_fname>_model_iteration_<N>_channel_mask.tif at every output frame when "
        "frequency_of_output_writing > 0 (the migrating network of an animation). The mask "
        "is the one the hillslope step would use: the channel_mask_fname raster when "
        "supplied, else the pixels whose D-infinity drainage area reaches "
        "incision_threshold_specific_area (or channel_mask_threshold_specific_area). Feed it back in as "
        "channel_mask_fname to freeze a fluvially-evolved network for a hillslopes-only run.",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "switch", ""};

    bool_default_map["write_erosion_rate_raster"] = false;
    help_map["write_erosion_rate_raster"] = {"bool","false",
        "Write the per-pixel erosion rate (m/yr, positive = erosion, uplift backed out).",
        "Output file: <write_fname>_model_iteration_<N>_erosion_rate.tif at every output "
        "frame (needs frequency_of_output_writing > 0), plus <write_fname>_erosion_rate.tif "
        "for the final step. This is the field in which a transient pulse of incision is "
        "visible: knickpoints appear as a band of high erosion rate migrating up the "
        "channel network. Deposition appears as negative values.",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "switch", ""};

    float_default_map["channel_mask_threshold_specific_area"] = 0.0f;
    help_map["channel_mask_threshold_specific_area"] = {"float","0",
        "A/dx threshold in metres when divide_area_by_dx=true; map area A in m^2 "
        "when false. Defines the written channel mask (0 = use "
        "incision_threshold_specific_area).",
        "Only affects write_channel_mask_raster; the model itself is unchanged. Lets a run "
        "erode fluvially everywhere (incision_threshold_specific_area: 0) while still writing a "
        "channel network defined at a positive threshold. The run header resolves the "
        "threshold into specific area, map area, and contributing pixels.",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "param", ""};

    bool_default_map["enable_uplift"] = true;
    help_map["enable_uplift"] = {"bool","true",
        "Apply uniform tectonic uplift.",
        "",
        "backward-Euler solver knobs (used only when hillslope_model = roering_implicit or linear_implicit)", "switch", ""};

    // --- Process parameters ---
    float_default_map["uplift_rate"] = 1e-4f;
    help_map["uplift_rate"] = {"float","1e-4",
        "Tectonic uplift rate (m/yr).",
        "Applied uniformly, except to fixed base-level pixels, unless uplift_rate_fname is given. Constant unless overridden by "
        "forcing_history_fname.",
        "Process parameters", "param", ""};

    float_default_map["baselevel_fall_rate"] = 0.0f;
    help_map["baselevel_fall_rate"] = {"float","0",
        "Rate at which base level falls (m/yr, positive = down).",
        "The fixed-elevation boundary pixels are lowered at this rate instead of being "
        "held at their pre-step elevation, so a wave of incision propagates up the "
        "channel network. 0 (default) = static base level. Constant unless overridden "
        "by forcing_history_fname.",
        "Process parameters", "param", ""};

    string_default_map["forcing_history_fname"] = "";
    help_map["forcing_history_fname"] = {"string","",
        "Optional CSV (in read_path) making uplift_rate, baselevel_fall_rate, erodibility and hillslope_diffusivity functions of model time.",
        "Columns: time_yr, uplift_rate, baselevel_fall_rate (the latter two optional, "
        "default 0; any column order), plus optional erodibility and "
        "hillslope_diffusivity, where an absent column or empty cell keeps the "
        "parameter-file value. Stepping K or D walks the channelization index; "
        "the applied K, D and CI are written to the stats CSV. Applied as a piecewise-constant step function of "
        "model time -- the row in force is the last one with time_yr <= t -- so a pulse "
        "has sharp on/off edges. Overrides the constant uplift_rate and "
        "baselevel_fall_rate parameters for the whole run. Use it to impose a pulse of "
        "incision: a window of rapid base-level fall that sends knickpoints up the "
        "network, which the hillslopes then respond to. The forcing actually applied at "
        "each step is recorded in the uplift_rate / baselevel_fall_rate columns of "
        "<write_fname>_model_elevation_stats.csv.",
        "Process parameters", "param", ""};

    float_default_map["erodibility"] = 1e-3f;
    help_map["erodibility"] = {"float","1e-3",
        "Stream-power erodibility K. Must be > 0.",
        "Scales fluvial incision rate. Units: m^(1-m) yr^-1 with divide_area_by_dx: true "
        "(the default; specific area a = A/dx, so K is tied to m and to the cell size: "
        "K_specific = K_map * dx^m), or m^(1-2m) yr^-1 with divide_area_by_dx: false (map area).",
        "Process parameters", "param", ""};

    string_default_map["uplift_rate_fname"] = "";
    help_map["uplift_rate_fname"] = {"string","",
        "Optional raster (in read_path) of the uplift rate (m/yr) per pixel.",
        "Replaces the scalar uplift_rate in the time-stepping model. Every DEM-valid pixel needs "
        "a finite rate (nodata inside the domain is refused); zero and negative (subsidence, with "
        "a warning) are allowed. Fixed base-level pixels are never uplifted. A forcing-history "
        "uplift_rate scales the whole raster by U_forcing / uplift_rate, so uplift_rate must then "
        "be supplied. The raster is placed on the model grid by input_raster_placement. Not "
        "available with run_steady_state, run_hillslope_steady_state or "
        "snap_initial_surface_to_steady_state, which assume uniform uplift.",
        "Process parameters", "param", "enable_uplift"};

    // Spatially varying erodibility and the model grid.
    string_default_map["erodibility_fname"] = "";
    help_map["erodibility_fname"] = {"string","",
        "Optional raster (in read_path) of ABSOLUTE erodibility K per pixel.",
        "Replaces the scalar erodibility in the fluvial step. Every DEM-valid pixel needs a "
        "finite K > 0 (nodata inside the domain is refused). The scalar erodibility stays the "
        "reference K: a forcing-history erodibility column scales the whole raster by "
        "K_forcing / erodibility. The raster is placed on the model grid by "
        "input_raster_placement; it is never resampled inside the LEM.",
        "Process parameters", "param", ""};

    float_default_map["erodibility_raster_m_exponent"] = -1.0f;
    help_map["erodibility_raster_m_exponent"] = {"float","-1",
        "The m exponent the K raster was calibrated for (< 0 = not stated).",
        "K is tied to m: a stated m different from m_exponent is fatal; an unstated one gives "
        "a warning.",
        "Process parameters", "param", "erodibility_fname"};

    float_default_map["erodibility_raster_n_exponent"] = -1.0f;
    help_map["erodibility_raster_n_exponent"] = {"float","-1",
        "The n exponent the K raster was calibrated for (< 0 = not stated).",
        "A stated n different from n_exponent is fatal; an unstated one gives a warning.",
        "Process parameters", "param", "erodibility_fname"};

    string_default_map["erodibility_raster_area_convention"] = "unstated";
    help_map["erodibility_raster_area_convention"] = {"string","unstated",
        "Area convention of the K raster: map_area, specific_area or unstated.",
        "map_area K (units m^(1-2m) yr^-1) is converted to the run's specific-area K by dx^m "
        "when divide_area_by_dx is on; specific_area K is tied to its calibration cell size. "
        "The conversion and its factor are printed.",
        "Process parameters", "param", "erodibility_fname"};

    float_default_map["erodibility_raster_calibration_cell_size_metres"] = -1.0f;
    help_map["erodibility_raster_calibration_cell_size_metres"] = {"float","-1",
        "Cell size (m) a specific_area K raster was calibrated at (< 0 = not stated).",
        "A different run cell size converts K by (dx_run/dx_cal)^m, with a note.",
        "Process parameters", "param", "erodibility_fname"};

    bool_default_map["write_erodibility_raster"] = false;
    help_map["write_erodibility_raster"] = {"bool","false",
        "Write the erodibility K that drove the model.",
        "Output: <write_fname>_erodibility.tif (the last step), and "
        "<write_fname>_model_iteration_<N>_erodibility.tif at every output frame; "
        "<write_fname>_steady_state_erodibility.tif in run_steady_state mode. With no "
        "erodibility_fname the raster is the uniform scalar K.",
        "Process parameters", "param", ""};

    string_default_map["model_grid_source"] = "auto";
    help_map["model_grid_source"] = {"string","auto",
        "What defines the model grid: auto, parameters, dem or erodibility_raster.",
        "auto = the DEM with read_initial_dem, else parameters (n_rows, n_cols, "
        "cell_size_metres on the synthetic georeference). erodibility_raster with "
        "input_raster_placement: as_georeferenced runs a real place: the grid takes the K "
        "raster's CRS, origin, cell size, rows and cols, and its nodata footprint becomes the "
        "model domain (the footprint edge is a fixed base level on o/b sides). With "
        "relabel_whole_raster it takes only the raster's dimensions, on the synthetic "
        "georeference. erodibility_raster conflicts with n_rows, n_cols and cell_size_metres.",
        "Grid (when not loading a DEM)", "param", ""};

    string_default_map["input_raster_placement"] = "as_georeferenced";
    help_map["input_raster_placement"] = {"string","as_georeferenced",
        "How input rasters (erodibility_fname, channel_mask_fname) are placed on the model grid.",
        "as_georeferenced: already on the grid (strict check). warp_to_model_grid: warped onto "
        "the grid (both need a CRS). relabel_whole_raster: same rows, cols and cell size, "
        "georeference discarded. relabel_centre_clip / relabel_lower_left_clip: an "
        "n_rows x n_cols window at the model cell size around / from "
        "(input_raster_clip_easting_metres, input_raster_clip_northing_metres) in the raster's "
        "CRS, relabelled onto the synthetic grid; never rescaled, resampled to the model cell "
        "size if needed, refused if it runs off the raster. relabel_* placements need a "
        "synthetic grid.",
        "Grid (when not loading a DEM)", "param", ""};

    double_default_map["input_raster_clip_easting_metres"] =
        std::numeric_limits<double>::quiet_NaN();
    help_map["input_raster_clip_easting_metres"] = {"double","nan",
        "Easting of the clip centre (relabel_centre_clip) or lower-left corner "
        "(relabel_lower_left_clip), in the input raster's projected CRS.",
        "Required for the clip placements; fatal if given otherwise.",
        "Grid (when not loading a DEM)", "param", "input_raster_placement"};

    double_default_map["input_raster_clip_northing_metres"] =
        std::numeric_limits<double>::quiet_NaN();
    help_map["input_raster_clip_northing_metres"] = {"double","nan",
        "Northing of the clip centre or lower-left corner, in the input raster's CRS.",
        "Required for the clip placements; fatal if given otherwise.",
        "Grid (when not loading a DEM)", "param", "input_raster_placement"};

    string_default_map["input_raster_resampling_method"] = "near";
    help_map["input_raster_resampling_method"] = {"string","near",
        "Resampling for warp_to_model_grid and for clips whose cell size differs from the "
        "model's: near, bilinear, average or mode.",
        "The channel mask is categorical: near or mode when warped, always near in a clip.",
        "Grid (when not loading a DEM)", "param", "input_raster_placement"};

    float_default_map["m_exponent"] = 0.45f;
    help_map["m_exponent"] = {"float","0.45",
        "Drainage area exponent m in stream power law.",
        "",
        "Process parameters", "param", ""};

    float_default_map["n_exponent"] = 1.0f;
    help_map["n_exponent"] = {"float","1.0",
        "Slope exponent n in stream power law.",
        "n=1 uses closed-form solver; n!=1 uses Newton-Raphson.",
        "Process parameters", "param", ""};

    float_default_map["hillslope_diffusivity"] = 1e-3f;
    help_map["hillslope_diffusivity"] = {"float","1e-3",
        "Hillslope diffusivity kappa (m^2/yr).",
        "Used when enable_hillslope_transport is true.",
        "Process parameters", "param", ""};

    float_default_map["critical_hillslope_slope"] = 0.8f;
    help_map["critical_hillslope_slope"] = {"float","0.8",
        "Critical slope Sc (m/m) for nonlinear hillslope transport.",
        "",
        "Process parameters", "param", ""};

    float_default_map["incision_threshold_specific_area"] = 0.0f;
    help_map["incision_threshold_specific_area"] = {"float","0",
        "A/dx channel threshold in metres when divide_area_by_dx=true; map area "
        "A in m^2 when false. 0 = no threshold.",
        "With divide_area_by_dx true (the DEFAULT) the threshold is compared "
        "against specific catchment area a = A/dx, a length in metres; with it "
        "false, against map area A in m^2. Two consequences worth knowing before "
        "choosing a value: (1) under the default, threshold T selects cells "
        "with at least T/dx upstream pixels, so the same .param file carried "
        "from a 10 m DEM to a 1 m DEM asks for a ten times larger network in "
        "pixel terms; (2) a value picked as though it were m^2 is wrong by a "
        "factor of dx - on a 10 m grid '1000' means 100 pixels, not the 10 that "
        "1000 m^2 would give. The run header prints the resolved threshold in "
        "all three forms. The specific-area convention follows Bonetti et al. "
        "(2020) and Litwin et al. (2022) and exists to remove grid dependence "
        "from the erosion law; only its documentation was ever wrong. Also "
        "defines channel pixels for hillslope coupling.",
        "Process parameters", "param", ""};

    int_default_map["drainage_area_moving_average_kernel_size_pixels"] = 1;
    help_map["drainage_area_moving_average_kernel_size_pixels"] = {
        "int", "1",
        "Odd-sized square moving-average kernel for drainage area used by "
        "D8 or D-infinity stream-power incision and channel thresholding; "
        "1 disables smoothing.",
        "Must be a positive odd number. The filter is applied to drainage area "
        "before the threshold and incision calculation, following the convention "
        "used by lsdtt-advection-diffusion.",
        "Process parameters", "param", ""};

    string_default_map["hillslope_coupling_scheme"] = "auto";
    help_map["hillslope_coupling_scheme"] = {"string","auto",
        "How uplift and river incision reach the hillslope step: auto, split or source.",
        "auto (default): source if the hillslope model can take it, otherwise split; if a Newton "
        "step fails under auto, that step is taken split with Picard, and a message. "
        "split: the rivers cut all at once, then the hillslopes respond to the incised surface. "
        "source: the hillslopes start from the surface before the step, and uplift and incision "
        "reach every cell as a steady rate through the step; channels and base level move at "
        "their rate. Splitting can leave channel banks steeper than critical_hillslope_slope, "
        "where the nonlinear flux law has no solution; source avoids that and is more accurate "
        "with hillslope_model: roering_explicit_fv. Works with both hillslope_channel_coupling regimes. "
        "source needs enable_hillslope_transport, and hillslope_model roering_explicit_fv (without nonlocal "
        "transport or particles), roering_implicit or linear_implicit (without hillslope_force_sor).",
        "Process parameters", "param", "enable_hillslope_transport"};

    string_default_map["hillslope_channel_coupling"] = "auto";
    help_map["hillslope_channel_coupling"] = {"string","auto",
        "Which channel/hillslope coupling to run: auto, coupled, or "
        "channels_as_boundaries.",
        "lsdtt3 contains BOTH standard couplings, and which one you get has "
        "until now been an unreported side effect of incision_threshold_specific_area. "
        "channels_as_boundaries makes channels FIXED (Dirichlet) nodes for the "
        "hillslope solve, so drainage density is an INPUT - the MuddPILE "
        "configuration, D8 routing. coupled gives no Dirichlet set: both "
        "processes act everywhere and valley spacing, hillslope length and "
        "drainage density EMERGE - the DonkModel configuration, which needs "
        "D-infinity because D8 on a diverging hillslope manufactures channel "
        "heads. These are different experiments, not different settings. 'auto' "
        "reproduces the historical inference exactly and only reports it, and "
        "is the default because parameter files across this project already "
        "depend on the implicit behaviour. NOTE roering_implicit cannot run the "
        "coupled regime: it needs a Dirichlet set, so the most robust hillslope "
        "solver is the one that cannot do the emergent-drainage-density "
        "experiment.",
        // No parent: this depends on nothing. The allowed values are stated
        // in the description; the parent slot names a parameter, not a value set.
        "Process parameters", "param", ""};

    bool_default_map["divide_area_by_dx"] = true;
    help_map["divide_area_by_dx"] = {"bool","true",
        "Divide drainage area by cell size to get specific area a = A/dx.",
        "Applies to both fluvial incision and the hillslope coupling threshold, "
        "and changes the interpretation of incision_threshold_specific_area "
        "from map area in m^2 to specific area in metres. "
        "True is the Bonetti et al. (2020) / Litwin et al. (2022) convention "
        "(specific area, grid-independent); false is the Perron et al. (2008) "
        "total-area convention. The choice also changes the exponent in the "
        "landscape Peclet number, so it is not a free setting.",
        "Process parameters", "param", ""};

    float_default_map["slope_clamp"] = 1e-5f;
    help_map["slope_clamp"] = {"float","1e-5",
        "Minimum slope used as Newton-Raphson fallback in stream power solver.",
        "",
        "Process parameters", "param", ""};

    // --- Analytical steady-state ---
    bool_default_map["run_steady_state"] = false;
    help_map["run_steady_state"] = {"bool","false",
        "Compute analytical steady-state topography instead of running a time-stepping LEM.",
        "Uses the flow algorithm selected by enable_d8_fluvial_erosion or "
        "enable_dinf_fluvial_erosion. Writes _steady_state_elevation.tif and returns.",
        "Analytical steady-state", "switch", ""};

    string_default_map["steady_state_mode"] = "K";
    help_map["steady_state_mode"] = {"string","K",
        "Steady-state solver mode: K or relief.",
        "K-mode: K (erodibility) is specified by the user. "
        "Relief-mode: target_relief is specified and K is back-calculated.",
        "Analytical steady-state", "param", "run_steady_state"};

    float_default_map["target_relief"] = 1000.0f;
    help_map["target_relief"] = {"float","1000",
        "Target maximum relief (m) for relief-mode steady-state.",
        "The highest point in the output raster will be "
        "baselevel_elevation + target_relief.",
        "Analytical steady-state", "param", "run_steady_state"};

    float_default_map["baselevel_elevation"] = 0.0f;
    help_map["baselevel_elevation"] = {"float","0",
        "Elevation (m) assigned to outlet nodes in the steady-state solution.",
        "",
        "Analytical steady-state", "param", "run_steady_state"};

    int_default_map["steady_state_n_cycles"] = 1;
    help_map["steady_state_n_cycles"] = {"int","1",
        "Number of snapping cycles for steady-state computation.",
        "Each cycle recomputes the flow graph from the previous cycle's elevation, "
        "allowing drainage divides to migrate one pixel per cycle. "
        "Iterating (typically 5-20 cycles) smooths the sharp elevation breaks "
        "across divides that appear in a single-pass steady-state snap. "
        "The DEM is pit-filled between cycles.",
        "Analytical steady-state", "param", "run_steady_state"};

    bool_default_map["use_landscape_equilibration_cycle"] = false;
    help_map["use_landscape_equilibration_cycle"] = {"bool","false",
        "Route analytical steady-state through the landscape equilibration cycle module.",
        "Default false keeps legacy steady-state behavior unchanged.",
        "Analytical steady-state", "param", "run_steady_state"};

    int_default_map["divide_merge_search_steps"] = 5;
    help_map["divide_merge_search_steps"] = {"int","5",
        "Downstream search depth used by divide diagnostics in equilibration-cycle runs.",
        "Must be > 0 when use_landscape_equilibration_cycle is true.",
        "Analytical steady-state", "param", "use_landscape_equilibration_cycle"};

    bool_default_map["divide_use_d8_diagonals"] = true;
    help_map["divide_use_d8_diagonals"] = {"bool","true",
        "Include diagonal neighbors in divide-step diagnostics (D8 adjacency).",
        "Only used by equilibration-cycle diagnostics outputs/convergence checks.",
        "Analytical steady-state", "param", "use_landscape_equilibration_cycle"};

    bool_default_map["steady_state_check_convergence"] = false;
    help_map["steady_state_check_convergence"] = {"bool","false",
        "Enable convergence-based early stopping in equilibration-cycle steady-state runs.",
        "Default false keeps current behavior (always runs steady_state_n_cycles).",
        "Analytical steady-state", "param", "use_landscape_equilibration_cycle"};

    float_default_map["steady_state_tolerance_dz_over_relief"] = 1e-3f;
    help_map["steady_state_tolerance_dz_over_relief"] = {"float","1e-3",
        "Convergence tolerance for max|dz|/relief between equilibration cycles.",
        "Used when steady_state_check_convergence is true and steady_state_tolerance_dz_metres is 0.",
        "Analytical steady-state", "param", "steady_state_check_convergence"};

    float_default_map["steady_state_tolerance_dz_metres"] = 0.0f;
    help_map["steady_state_tolerance_dz_metres"] = {"float","0",
        "Absolute convergence tolerance for max|dz| (m) between equilibration cycles.",
        "If > 0 this overrides steady_state_tolerance_dz_over_relief.",
        "Analytical steady-state", "param", "steady_state_check_convergence"};

    float_default_map["steady_state_tolerance_receiver_fraction"] = 1e-3f;
    help_map["steady_state_tolerance_receiver_fraction"] = {"float","1e-3",
        "Convergence tolerance for fraction of pixels changing receiver each cycle.",
        "Set <= 0 to disable this convergence criterion.",
        "Analytical steady-state", "param", "steady_state_check_convergence"};

    float_default_map["divide_gradient_target"] = 0.0f;
    help_map["divide_gradient_target"] = {"float","0",
        "Optional divide-gradient acceptance target for equilibration diagnostics.",
        "Reporting-only threshold: when > 0, the final cycle reports whether divide "
        "gradient median <= this target; it does not change stopping.",
        "Analytical steady-state", "param", "use_landscape_equilibration_cycle"};

    int_default_map["steady_state_convergence_patience"] = 2;
    help_map["steady_state_convergence_patience"] = {"int","2",
        "Required number of consecutive converged cycles before early stopping.",
        "Only used when steady_state_check_convergence is true.",
        "Analytical steady-state", "param", "steady_state_check_convergence"};

    // --- Hillslope steady-state ---
    bool_default_map["run_hillslope_on_loaded_dem"] = false;
    help_map["run_hillslope_on_loaded_dem"] = {"bool","false",
        "Solve hillslopes on the loaded DEM without re-snapping the fluvial field.",
        "Requires read_initial_dem: true, run_hillslope_steady_state: true and "
        "incision_threshold_specific_area > 0. Channels at or above the resolved threshold keep the "
        "elevations they arrived with and act as Dirichlet boundaries; only "
        "hillslope pixels are solved. Use this when the fluvial field is a "
        "TRANSIENT that must be preserved -- a step-change landscape carries a "
        "migrating knickpoint, and run_steady_state would snap the channels to "
        "a single ksn and erase it. Exits after writing "
        "<write_fname>_hillslope_on_loaded_dem.",
        "Hillslope steady-state", "switch", ""};

    bool_default_map["run_hillslope_steady_state"] = false;
    help_map["run_hillslope_steady_state"] = {"bool","false",
        "Solve for hillslope steady-state elevations after fluvial steady-state.",
        "Solver is selected by hillslope_ss_model. Newton is the default solve; SOR is used when "
        "hillslope_force_sor is true or Newton fails. "
        "Requires run_steady_state: true and incision_threshold_specific_area > 0. "
        "Channel pixels at or above the resolved threshold become Dirichlet BCs.",
        "Hillslope steady-state", "switch", ""};

    float_default_map["hillslope_ss_tolerance"] = 1e-4f;
    help_map["hillslope_ss_tolerance"] = {"float","1e-4",
        "Convergence criterion for hillslope steady-state: max|delta_z| over hillslope pixels.",
        "Used by the SOR solver only. Newton converges on its residual (1e-12 m/yr, not settable here).",
        "Hillslope steady-state", "param", "run_hillslope_steady_state"};

    int_default_map["hillslope_ss_max_iterations"] = 10000;
    help_map["hillslope_ss_max_iterations"] = {"int","10000",
        "Maximum iterations for the hillslope steady-state solver.",
        "SOR sweeps. Newton is limited to the smaller of this value and 50 outer iterations.",
        "Hillslope steady-state", "param", "run_hillslope_steady_state"};

    string_default_map["hillslope_ss_model"] = "roering";
    help_map["hillslope_ss_model"] = {"string","roering",
        "Hillslope steady-state solver: linear, roering, cidre, or critical_slope.",
        "linear: D*grad^2z = -U (standard Laplacian diffusion), solved by Newton. "
        "roering: D*grad*[gradz/(1-(|gradz|/Sc)^2)] = -U (nonlinear), solved by Newton. "
        "linear and roering set the nonlinear flag themselves; enable_nonlinear_hillslopes is "
        "read only for cidre. Red-Black SOR is used instead when hillslope_force_sor is true or "
        "Newton fails, and then hillslope_sor_omega applies. "
        "critical_slope: imposes Sc by upslope integration from the channels -- not an "
        "elliptic solve, so it never finds a divide position, it inherits one; "
        "only available with run_hillslope_on_loaded_dem. "
        "cidre: pseudo-transient Cidre (Carretier 2016) iterated until steady state. "
        "Rebuilds the D-inf flow graph each iteration (Picard update of routing "
        "directions). The nonlinear flag for cidre is taken from enable_nonlinear_hillslopes. "
        "At steady state the nonlinear Cidre and Roering solvers produce the same "
        "elevation field (Carretier et al. 2016 Sec3.3).",
        "Hillslope steady-state", "param", "run_hillslope_steady_state"};

    bool_default_map["hillslope_every_cycle"] = true;
    help_map["hillslope_every_cycle"] = {"bool","true",
        "Solve the hillslopes on every equilibration cycle, not just the last one.",
        "Only used when use_landscape_equilibration_cycle and "
        "run_hillslope_steady_state are both true. Solving every cycle costs one "
        "extra solve per cycle but is the only way to show the divide is stable "
        "under re-routing; false solves once on the delivered surface.",
        "Hillslope steady-state", "param", "run_hillslope_steady_state"};

    float_default_map["channel_hysteresis_factor"] = 0.5f;
    help_map["channel_hysteresis_factor"] = {"float","0.5",
        "Hysteresis on the channel (Dirichlet) set between equilibration cycles.",
        "A pixel already flagged as channel stays channel until its drainage area "
        "falls below channel_hysteresis_factor * incision_threshold_specific_area. Stops the "
        "Dirichlet set flickering from cycle to cycle. 1.0 disables the hysteresis.",
        "Hillslope steady-state", "param", "run_hillslope_steady_state"};

    float_default_map["hillslope_sor_omega"] = 0.0f;
    help_map["hillslope_sor_omega"] = {"float","0",
        "SOR relaxation factor omega for hillslope steady-state (0 = auto). Used only when SOR runs.",
        "Values in (1, 2) accelerate convergence. 0 = auto-estimate from grid size "
        "(capped at 1.95). Typical manual values: 1.5 (safe) to 1.9 (fast). "
        "Reduce toward 1.3 if the nonlinear solver diverges.",
        "Hillslope steady-state", "param", "run_hillslope_steady_state"};

    // --- Hillshade output (steady-state runs only) ---
    bool_default_map["write_hillshade_png"] = false;
    help_map["write_hillshade_png"] = {"bool","false",
        "Write a hillshade PNG of the final steady-state elevation.",
        "Computes a standard Horn (1981) hillshade and saves it as a PNG alongside "
        "the elevation output. If run_hillslope_steady_state is also true, a second "
        "hillshade of the combined fluvial+hillslope surface is written. "
        "PNG is always used regardless of write_output_format.",
        "Hillshade output (steady-state runs only)", "switch", ""};

    float_default_map["hillshade_azimuth"] = 315.0f;
    help_map["hillshade_azimuth"] = {"float","315",
        "Sun azimuth for hillshade, degrees clockwise from grid north (grid up).",
        "315 = northwest (ESRI/QGIS default), relative to the raster grid.",
        "Hillshade output (steady-state runs only)", "param", "write_hillshade_png"};

    float_default_map["hillshade_altitude"] = 45.0f;
    help_map["hillshade_altitude"] = {"float","45",
        "Sun altitude above the horizon for hillshade, degrees.",
        "45 is the standard default.",
        "Hillshade output (steady-state runs only)", "param", "write_hillshade_png"};

    float_default_map["hillshade_z_factor"] = 1.0f;
    help_map["hillshade_z_factor"] = {"float","1",
        "Vertical exaggeration factor for hillshade.",
        "Use values > 1 to emphasise relief on low-gradient landscapes.",
        "Hillshade output (steady-state runs only)", "param", "write_hillshade_png"};

    bool_default_map["write_intermediate_hillshade_png"] = false;
    help_map["write_intermediate_hillshade_png"] = {"bool", "false",
        "Write a hillshade PNG at each intermediate output checkpoint.",
        "The PNG is written to intermediate_hillshade_write_path, or write_path when that path is empty.",
        "Intermediate diagnostics", "switch", "frequency_of_output_writing"};

    bool_default_map["write_intermediate_log10_dinf_drainage_area_png"] = false;
    help_map["write_intermediate_log10_dinf_drainage_area_png"] = {"bool", "false",
        "Write a log10 D-infinity drainage-area PNG at each intermediate output checkpoint.",
        "The PNG uses an inverted grayscale mapping so larger drainage areas are darker, and is written to intermediate_drainage_area_write_path.",
        "Intermediate diagnostics", "switch", "frequency_of_output_writing"};

    bool_default_map["write_intermediate_png_sidecars"] = false;
        help_map["write_intermediate_png_sidecars"] = {"bool", "false",
        "Keep PNG georeferencing sidecars (.wld/.pgw and .aux.xml) for intermediate diagnostics.",
        "False removes the sidecars after writing PNGs intended only for visual inspection.",
        "Intermediate diagnostics", "switch", ""};

    string_default_map["intermediate_hillshade_write_path"] = "";
    help_map["intermediate_hillshade_write_path"] = {"string", "",
        "Directory for intermediate hillshade PNGs.",
        "Empty uses write_path.",
        "Intermediate diagnostics", "io", "write_intermediate_hillshade_png"};

    string_default_map["intermediate_drainage_area_write_path"] = "";
    help_map["intermediate_drainage_area_write_path"] = {"string", "",
        "Directory for intermediate D-infinity drainage-area PNGs.",
        "Empty uses write_path.",
        "Intermediate diagnostics", "io", "write_intermediate_log10_dinf_drainage_area_png"};

    // --- Timestepping ---
    float_default_map["timestep"] = 100.0f;
    help_map["timestep"] = {"float","100",
        "Model timestep (yr).",
        "Stability depends on erodibility, resolution and slope.",
        "Timestepping", "param", ""};

    int_default_map["number_of_iterations"] = 100;
    help_map["number_of_iterations"] = {"int","100",
        "Number of timesteps to run.",
        "Ignored when stop_at_steady_state is true.",
        "Timestepping", "param", ""};

    float_default_map["snap_hillslope_slope_fraction"] = 0.8f;
    help_map["snap_hillslope_slope_fraction"] = {"float","0.8",
        "After the snap, rebuild hillslope cells up from the channels at this fraction of "
        "critical_hillslope_slope. 0 keeps the fluvial snap on hillslope cells.",
        "Used when snap_initial_surface_to_steady_state is true, hillslope transport is on and "
        "channels are boundaries (incision_threshold_specific_area > 0 or channel_mask_fname). "
        "The fluvial snap gives every cell the channel profile, so cells with small drainage "
        "areas start far steeper than critical_hillslope_slope (a median gradient of 18 was "
        "measured on a 3 m grid) and the first steps are spent collapsing them. Building the "
        "hillslopes as the lower envelope of cones of this gradient standing on the snapped "
        "channels (and the fixed boundary) starts much closer to the coupled steady state, with "
        "no gradient above it anywhere. Must be in [0, 1).",
        "Timestepping", "param", "snap_initial_surface_to_steady_state"};
    bool_default_map["snap_initial_surface_to_steady_state"] = true;
    help_map["snap_initial_surface_to_steady_state"] = {"bool","true",
        "Before time-stepping, snap the initial surface to the analytical fluvial "
        "steady state (chi-based, K-mode).",
        "A near-flat start cannot reach steady state sooner than R/U, the time "
        "uplift needs to build the final relief R, so a run from noise spends at "
        "least that long just gaining height (0.8 Myr for 165 m at 0.2 mm/yr, and "
        "~3 Myr in practice). The snap sets z = baselevel + (U/K)^(1/n) chi on the "
        "pit-filled initial surface, routed with the same flow method as the "
        "fluvial step (D-infinity when enable_dinf_fluvial_erosion, else D8), so "
        "time-stepping starts from the right relief and only has to equilibrate "
        "hillslopes and divides. Uses uplift_rate, erodibility, m_exponent, "
        "n_exponent, baselevel_elevation and divide_area_by_dx; with a forcing "
        "history the uplift rate at t = 0 is used. Skipped, with a message, when "
        "no fluvial process is enabled or the uplift rate is not positive. Set "
        "false to keep the initial surface as given -- REQUIRED for a transient "
        "experiment on a loaded DEM, whose topography this replaces.",
        "Timestepping", "switch", ""};

    bool_default_map["stop_at_steady_state"] = false;
    help_map["stop_at_steady_state"] = {"bool","false",
        "Stop when mean erosion rate is within 1% of uplift rate for 100 consecutive steps.",
        "After detection, runs 20x that step count more before stopping.",
        "Timestepping", "param", ""};

    // --- Output ---
    int_default_map["frequency_of_output_writing"] = 0;
    help_map["frequency_of_output_writing"] = {"int","0",
        "Write an intermediate raster every N iterations. 0 = write final only.",
        "",
        "Output", "param", "write_elevation_stats_csv"};

    string_default_map["write_output_format"] = "cog";
    help_map["write_output_format"] = {"string","cog",
        "Output raster format: cog, gtiff, same_as_input, png.",
        "png: 8-bit greyscale PNG for quick visualisation. Float32 elevation is "
        "normalised to 1-255 (nodata->0). A worldfile (.pgw) and GDAL PAM sidecar "
        "(.png.aux.xml) are written alongside for georeferencing. PNG cannot store "
        "float32 values or embed a CRS natively, so use cog/gtiff for analysis.",
        "Output", "io", ""};

    bool_default_map["write_elevation_stats_csv"] = true;
    help_map["write_elevation_stats_csv"] = {"bool","true",
        "Write per-timestep elevation statistics to a CSV file.",
        "",
        "Output", "switch", ""};

    bool_default_map["write_snap_convergence_csv"] = true;
    help_map["write_snap_convergence_csv"] = {"bool","true",
        "Write per-cycle snap convergence diagnostics for the landscape equilibration path.",
        "Only used when run_steady_state and use_landscape_equilibration_cycle are both true.",
        "Output", "switch", ""};

    bool_default_map["write_divide_step_raster"] = false;
    help_map["write_divide_step_raster"] = {"bool","false",
        "Write a divide-step raster from the final equilibration-cycle steady-state DEM.",
        "Only used when run_steady_state and use_landscape_equilibration_cycle are both true.",
        "Output", "switch", ""};

    // --- Routing and threading ---
    string_default_map["boundary_conditions"] = "oooo";
    help_map["boundary_conditions"] = {"string","oooo",
        "Flow routing boundary conditions (north/east/south/west).",
        "o=open, n=no-flux, p=periodic, b=forced outlet.",
        "Routing and threading", "param", ""};

    int_default_map["n_threads"] = 0;
    help_map["n_threads"] = {"int","0",
        "Number of OpenMP threads. 0 = all available.",
        "",
        "Routing and threading", "io", ""};

    // -------------------------------------------------------------------------
    // Parse
    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------
    // Help - rendered from the declarations above; no parameter file needed
    // -------------------------------------------------------------------------
    if (cli_args.help_requested)
    {
        lsdtt::lsdtt_param_parser::print_terminal_help(
            k_tool_name, k_status, k_citation, help_map, cli_args);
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
        {"nrows", "n_rows"},
        {"ncols", "n_cols"},
        {"grid_resolution", "cell_size_metres"},
        {"initial_surface_type", "noise_type"},
        {"noise_target_stddev", "noise_target_stddev_metres"},
        {"hillslope_implicit_picard_tol", "hillslope_implicit_picard_tolerance_metres"},
        {"hillslope_implicit_error_tol", "hillslope_implicit_error_tolerance_metres"},
        {"steady_state_tolerance_dz_m", "steady_state_tolerance_dz_metres"},
        {"incision_threshold_area", "incision_threshold_specific_area"},
        {"channel_mask_threshold_area", "channel_mask_threshold_specific_area"} });
    pp.parse_all_parameters(float_default_map, int_default_map,
                            bool_default_map, string_default_map, double_default_map);

    auto bf  = pp.get_bool_parameters();
    auto ff  = pp.get_float_parameters();
    auto ifs = pp.get_int_parameters();
    auto sf  = pp.get_string_parameters();
    auto df  = pp.get_double_parameters();

    if (ifs["drainage_area_moving_average_kernel_size_pixels"] <= 0 ||
        ifs["drainage_area_moving_average_kernel_size_pixels"] % 2 == 0)
    {
        std::cerr << "FATAL: drainage_area_moving_average_kernel_size_pixels "
                     "must be a positive odd number.\n";
        return 1;
    }

    const lsdtt::raster_output_format out_fmt =
        lsdtt::resolve_raster_output_format(sf["write_output_format"]);

    // -------------------------------------------------------------------------
    // Build LEM options
    // -------------------------------------------------------------------------
    lsdtt::lsdtt_lem_options opts;
    opts.timestep                        = ff["timestep"];
    opts.erodibility                     = ff["erodibility"];
    opts.m_exponent                      = ff["m_exponent"];
    opts.n_exponent                      = ff["n_exponent"];
    opts.incision_threshold_area         = ff["incision_threshold_specific_area"];
    opts.drainage_area_moving_average_kernel_size_pixels =
        ifs["drainage_area_moving_average_kernel_size_pixels"];
    opts.divide_area_by_dx               = bf["divide_area_by_dx"];
    opts.coupling_regime =
        lsdtt::parse_hillslope_coupling_regime(sf["hillslope_channel_coupling"]);
    opts.slope_clamp                     = ff["slope_clamp"];
    opts.hillslope_diffusivity           = ff["hillslope_diffusivity"];
    opts.enable_nonlinear_hillslopes     = bf["enable_nonlinear_hillslopes"];
    // `auto` is resolved here, once, and written back so that everything below
    // (validation, the run record, the summary) sees the model that runs.
    sf["hillslope_model"] = lsdtt::resolve_hillslope_transport_model(
        lsdtt::to_lower_ascii(sf["hillslope_model"]), bf["enable_nonlinear_hillslopes"]);
    opts.hillslope_transport_model       = sf["hillslope_model"];
    opts.critical_hillslope_slope        = ff["critical_hillslope_slope"];
    opts.deposit_on_hillslope_baselevels = true;
    opts.uplift_rate                     = ff["uplift_rate"];
    opts.baselevel_fall_rate             = ff["baselevel_fall_rate"];
    opts.compute_erosion_rate_field      = bf["write_erosion_rate_raster"];
    opts.enable_d8_fluvial_erosion       = bf["enable_d8_fluvial_erosion"];
    opts.enable_dinf_fluvial_erosion     = bf["enable_dinf_fluvial_erosion"];
    // Safeguard: If D-inf was explicitly requested, turn off D8
    if (opts.enable_dinf_fluvial_erosion) {
        opts.enable_d8_fluvial_erosion = false;
    }
    try
    {
        opts.fluvial_incision_algorithm_choice =
            lsdtt::parse_fluvial_incision_algorithm(sf["fluvial_incision_algorithm_choice"]);
        opts.fluvial_flux_limiter =
            lsdtt::parse_flux_limiter(sf["fluvial_flux_limiter_algorithm_choice"]);
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: " << e.what() << "\n";
        return 1;
    }
    opts.fluvial_cfl_safety = static_cast<double>(ff["fluvial_cfl_safety"]);
    if (!(opts.fluvial_cfl_safety > 0.0 && opts.fluvial_cfl_safety <= 1.0))
    {
        std::cerr << "FATAL: fluvial_cfl_safety must be in (0, 1] (got "
                  << opts.fluvial_cfl_safety << ").\n";
        return 1;
    }
    if (opts.fluvial_incision_algorithm_choice == lsdtt::fluvial_incision_algorithm::tvd
        && opts.enable_dinf_fluvial_erosion)
    {
        std::cerr << "FATAL: fluvial_incision_algorithm_choice: tvd needs D8 routing "
                     "(enable_d8_fluvial_erosion); D-infinity splits each knickpoint over two "
                     "receivers, which the flux limiter cannot keep sharp.\n";
        return 1;
    }
    opts.enable_hillslope_transport      = bf["enable_hillslope_transport"];
    opts.enable_uplift                   = bf["enable_uplift"];
    opts.boundary_conditions             = sf["boundary_conditions"];
    opts.n_threads                       = ifs["n_threads"];
    opts.explicit_fv_r_match                = ff["explicit_fv_r_match"];
    opts.explicit_fv_cfl_safety             = ff["explicit_fv_cfl_safety"];
    opts.explicit_fv_nonlocal_fraction      = ff["explicit_fv_nonlocal_fraction"];
    opts.explicit_fv_nonlocal_activation_ratio =
        ff["explicit_fv_nonlocal_activation_ratio"];
    opts.explicit_fv_nonlocal_deposition_probability =
        ff["explicit_fv_nonlocal_deposition_probability"];
    opts.explicit_fv_nonlocal_max_hops      = ifs["explicit_fv_nonlocal_max_hops"];

    // The scalar erodibility is the reference K in every run (Q2): K = 0 would
    // mean no fluvial erosion, which is what switching fluvial erosion off is for.
    if (!(opts.erodibility > 0.0f) || !std::isfinite(opts.erodibility))
    {
        std::cerr << "FATAL: erodibility must be > 0 (got " << opts.erodibility
                  << "); K = 0 means no fluvial erosion -- switch fluvial erosion off "
                     "instead.\n";
        return 1;
    }

    // -------------------------------------------------------------------------
    // Model grid source and input-raster placement
    // -------------------------------------------------------------------------
    lsdtt::lem_model_grid_source       grid_source;
    lsdtt::lsdtt_lem_input_raster_placement_options placement_opts;
    try
    {
        grid_source = lsdtt::parse_lem_model_grid_source(sf["model_grid_source"]);
        placement_opts.placement =
            lsdtt::parse_lem_input_raster_placement(sf["input_raster_placement"]);
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: " << e.what() << "\n";
        return 1;
    }
    placement_opts.clip_easting      = df["input_raster_clip_easting_metres"];
    placement_opts.clip_northing     = df["input_raster_clip_northing_metres"];
    placement_opts.resampling_method = sf["input_raster_resampling_method"];
    placement_opts.n_threads         = ifs["n_threads"];
    {
        using P = lsdtt::lem_input_raster_placement;
        using G = lsdtt::lem_model_grid_source;
        const P pl = placement_opts.placement;
        const bool clip = pl == P::relabel_centre_clip || pl == P::relabel_lower_left_clip;
        const bool has_clip_point = std::isfinite(placement_opts.clip_easting) ||
                                    std::isfinite(placement_opts.clip_northing);
        if (clip && !(std::isfinite(placement_opts.clip_easting) &&
                      std::isfinite(placement_opts.clip_northing)))
        {
            std::cerr << "FATAL: input_raster_placement: " << sf["input_raster_placement"]
                      << " needs input_raster_clip_easting_metres and "
                         "input_raster_clip_northing_metres.\n";
            return 1;
        }
        if (!clip && has_clip_point)
        {
            std::cerr << "FATAL: input_raster_clip_easting_metres / "
                         "input_raster_clip_northing_metres are only used by the clip "
                         "placements (relabel_centre_clip, relabel_lower_left_clip), not "
                      << sf["input_raster_placement"] << ".\n";
            return 1;
        }
        if (grid_source == G::automatic)
            grid_source = bf["read_initial_dem"] ? G::dem : G::parameters;
        if (bf["read_initial_dem"] && grid_source != G::dem)
        {
            std::cerr << "FATAL: read_initial_dem: true makes the loaded DEM the model grid; "
                         "model_grid_source: " << sf["model_grid_source"]
                      << " cannot be combined with it.\n";
            return 1;
        }
        if (grid_source == G::dem && !bf["read_initial_dem"])
        {
            std::cerr << "FATAL: model_grid_source: dem needs read_initial_dem: true.\n";
            return 1;
        }
        if (grid_source == G::lithology_raster)
        {
            std::cerr << "FATAL: model_grid_source: lithology_raster is reserved for the "
                         "lithology module, which this build does not have.\n";
            return 1;
        }
        if (grid_source == G::dem && (pl == P::relabel_whole_raster || clip))
        {
            std::cerr << "FATAL: input_raster_placement: " << sf["input_raster_placement"]
                      << " relabels a raster onto a synthetic grid, but the model grid is "
                         "the loaded DEM, whose georeference is kept. Use as_georeferenced "
                         "or warp_to_model_grid.\n";
            return 1;
        }
        if (grid_source == G::erodibility_raster)
        {
            if (sf["erodibility_fname"].empty())
            {
                std::cerr << "FATAL: model_grid_source: erodibility_raster needs "
                             "erodibility_fname.\n";
                return 1;
            }
            if (pl != P::as_georeferenced && pl != P::relabel_whole_raster)
            {
                std::cerr << "FATAL: with model_grid_source: erodibility_raster the K raster "
                             "IS the grid, so input_raster_placement must be as_georeferenced "
                             "(a real place) or relabel_whole_raster (its dimensions on the "
                             "synthetic georeference), not " << sf["input_raster_placement"]
                          << ".\n";
                return 1;
            }
            std::vector<std::string> conflicts = {"n_rows", "n_cols", "cell_size_metres"};
            if (pl == P::as_georeferenced) conflicts.push_back("synthetic_crs_wkt");
            for (const auto& key : conflicts)
                if (pp.parameter_supplied(key))
                {
                    std::cerr << "FATAL: " << key << " conflicts with model_grid_source: "
                                 "erodibility_raster, which takes the grid from the K "
                                 "raster. Remove " << key << ".\n";
                    return 1;
                }
        }
        placement_opts.model_grid_is_synthetic = grid_source != G::dem;
    }

    try
    {
        opts.coupling_scheme =
            lsdtt::parse_hillslope_coupling_scheme(sf["hillslope_coupling_scheme"]);
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: " << e.what() << "\n";
        return 1;
    }
    if (opts.coupling_scheme == lsdtt::hillslope_coupling_scheme::source)
    {
        const std::string& hm = opts.hillslope_transport_model;
        const char* why = nullptr;
        if (!opts.enable_hillslope_transport)
            why = "needs enable_hillslope_transport: true";
        else if (hm != "roering_explicit_fv" && !lsdtt::is_backward_euler_hillslope_model(hm))
            why = "needs hillslope_model: roering_explicit_fv, roering_implicit or linear_implicit";
        else if (lsdtt::is_backward_euler_hillslope_model(hm) && bf["hillslope_force_sor"])
            why = "cannot be used with hillslope_force_sor: true";
        else if (hm == "roering_explicit_fv" && bf["enable_hillslope_particles"])
            why = "cannot be used with enable_hillslope_particles: true";
        else if (hm == "roering_explicit_fv" && opts.explicit_fv_nonlocal_fraction > 0.0)
            why = "cannot be used with nonlocal explicit finite-volume transport";
        else if (bf["run_steady_state"] || bf["run_hillslope_on_loaded_dem"])
            why = "applies to time stepping, not to the steady-state modes";
        if (why)
        {
            std::cerr << "FATAL: hillslope_coupling_scheme: source " << why << ".\n";
            return 1;
        }
    }

    try
    {
        opts.explicit_fv_time_integrator =
            lsdtt::parse_explicit_fv_integrator(sf["explicit_fv_integrator"]);
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: " << e.what() << "\n";
        return 1;
    }
    opts.explicit_fv_rkl2_max_stages = ifs["explicit_fv_rkl2_max_stages"];
    opts.explicit_fv_rkl2_error_tolerance_metres =
        static_cast<double>(ff["explicit_fv_rkl2_error_tolerance_metres"]);
    if (opts.explicit_fv_rkl2_max_stages < 3
        || !(opts.explicit_fv_rkl2_error_tolerance_metres >= 0.0))
    {
        std::cerr << "FATAL: explicit_fv_rkl2_max_stages must be >= 3 and "
                     "explicit_fv_rkl2_error_tolerance_metres >= 0.\n";
        return 1;
    }
    if (opts.explicit_fv_time_integrator == lsdtt::explicit_fv_integrator::rkl2)
    {
        const char* why = nullptr;
        if (opts.hillslope_transport_model != "roering_explicit_fv")
            why = "needs hillslope_model: roering_explicit_fv";
        else if (bf["enable_hillslope_particles"])
            why = "cannot be used with enable_hillslope_particles: true";
        else if (opts.explicit_fv_nonlocal_fraction > 0.0)
            why = "cannot be used with nonlocal transport";
        if (why)
        {
            std::cerr << "FATAL: explicit_fv_integrator: rkl2 " << why << ".\n";
            return 1;
        }
    }

    const std::vector<std::string> valid_hillslope_models = {
        "roering_explicit_fv", "roering_implicit", "linear_implicit", "cidre", "adi",
        "linear", "roering"};
    if (std::find(valid_hillslope_models.begin(), valid_hillslope_models.end(),
                  opts.hillslope_transport_model) == valid_hillslope_models.end())
    {
        std::cerr << "FATAL: unknown hillslope_model '"
                  << opts.hillslope_transport_model << "'.\n";
        return 1;
    }
    if (bf["enable_hillslope_particles"]
        && opts.hillslope_transport_model != "roering_explicit_fv")
    {
        std::cerr << "FATAL: enable_hillslope_particles requires "
                     "hillslope_model: roering_explicit_fv.\n";
        return 1;
    }
    if (bf["enable_hillslope_particles"]
        && (!opts.enable_hillslope_transport
            || ifs["hillslope_particle_inverse_density"] <= 0
            || ff["hillslope_particle_mixing_depth"] <= 0.0f
            || ifs["hillslope_particle_seed"] < 0))
    {
        std::cerr << "FATAL: hillslope particles require enabled hillslope transport, "
                     "positive inverse density/mixing depth, and a non-negative seed.\n";
        return 1;
    }
    if (opts.hillslope_transport_model == "roering_explicit_fv"
        && (!(opts.explicit_fv_r_match > 0.0 && opts.explicit_fv_r_match < 1.0)
            || !(opts.explicit_fv_cfl_safety > 0.0 && opts.explicit_fv_cfl_safety <= 1.0)
            || !(opts.explicit_fv_nonlocal_fraction >= 0.0
                 && opts.explicit_fv_nonlocal_fraction <= 1.0)
            || !(opts.explicit_fv_nonlocal_activation_ratio >= 0.0
                 && opts.explicit_fv_nonlocal_activation_ratio < 1.0)
            || !(opts.explicit_fv_nonlocal_deposition_probability > 0.0
                 && opts.explicit_fv_nonlocal_deposition_probability <= 1.0)
            || (opts.explicit_fv_nonlocal_fraction > 0.0
                && opts.explicit_fv_nonlocal_max_hops < 2)))
    {
        std::cerr << "FATAL: invalid explicit finite-volume hillslope parameters; require "
                     "0<r_match<1, 0<cfl_safety<=1, fractions/probabilities in "
                     "range, and max_hops>=2 when nonlocal transport is enabled.\n";
        return 1;
    }

    // roering_implicit solver knobs (D/U/Sc/nonlinear/BC/threads are set in the LEM
    // step from the options above; these fill the rest of the implicit options).
    opts.hillslope_force_picard = bf["hillslope_force_sor"];
    opts.roering_implicit_opts.relaxation_omega = ff["hillslope_implicit_relaxation_omega"];
    opts.roering_implicit_opts.picard_tol = ff["hillslope_implicit_picard_tolerance_metres"];
    opts.roering_implicit_opts.picard_max_iter  = ifs["hillslope_implicit_picard_max_iter"];
    opts.roering_implicit_opts.slope_ratio_cap  = ff["hillslope_implicit_slope_ratio_cap"];
    opts.roering_implicit_opts.solver_choice    = ifs["hillslope_implicit_solver_choice"];
    opts.roering_implicit_opts.time_integrator  = ifs["hillslope_implicit_time_integrator"];
    opts.roering_implicit_opts.error_tol = ff["hillslope_implicit_error_tolerance_metres"];
    opts.roering_implicit_opts.dt_init          = ff["hillslope_implicit_dt_init"];
    opts.roering_implicit_opts.dt_min           = ff["hillslope_implicit_dt_min"];
    opts.roering_implicit_opts.dt_max           = ff["hillslope_implicit_dt_max"];

    // -------------------------------------------------------------------------
    // Safe output writing wrappers allowing NoData export without breaking
    // the stable zero-baseline math needed by explicit PDE solvers
    // -------------------------------------------------------------------------
    lsdtt::lsdtt_raster_cpu dem;
    lsdtt::lsdtt_data_loader loader;

    const float base_elev = ff["baselevel_elevation"];
    
    auto safe_write = [&](lsdtt::lsdtt_raster_cpu& raster, const std::string& out_path) {
        std::vector<float>& d = raster.get_data();
        const std::vector<uint8_t>& m = raster.get_mask();
        const float ndv = static_cast<float>(raster.get_meta().no_data_value);
        
        for (std::size_t i = 0; i < d.size(); ++i) {
            if (m[i] == 0) d[i] = ndv;
        }
        
        loader.write_full(raster.get_data(), raster.get_meta(), out_path, out_fmt);
        
        for (std::size_t i = 0; i < d.size(); ++i) {
            if (m[i] == 0) d[i] = base_elev;
        }
    };

    // -------------------------------------------------------------------------
    // Print settings summary
    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------
    // Coupling regime: resolve, validate, report.
    //
    // Every rule here is FATAL rather than a silent override. Each one describes
    // a configuration where the user has asked for two things that cannot both
    // be true, and quietly honouring one of them would produce a run that looks
    // like the experiment they wanted and is not.
    // -------------------------------------------------------------------------
    const lsdtt::hillslope_coupling_regime resolved_regime =
        lsdtt::resolve_hillslope_coupling_regime(
            opts.coupling_regime, opts.incision_threshold_area,
            !opts.explicit_channel_mask.empty());

    const bool regime_requested =
        opts.coupling_regime != lsdtt::hillslope_coupling_regime::automatic;
    bool routing_selected_by_regime = false;

    if (resolved_regime == lsdtt::hillslope_coupling_regime::coupled &&
        regime_requested)
    {
        std::string hs_model = lsdtt::to_lower_ascii(sf["hillslope_model"]);

        // NOTE (2026-08-27): `coupled` + `roering_implicit` used to be a FATAL
        // combination, on the reasoning that the implicit solver needs a
        // Dirichlet channel set. It does not -- it needs boundary conditions.
        //
        // A transient diffusion step is well posed under any boundary condition;
        // in the coupled regime the fluvial term is the sink and it is applied to
        // every cell in the same timestep; and an 'o' edge supplies base level
        // regardless of channels. The restriction ruled the most robust solver out
        // of the one experiment it is most useful for.
        //
        // The genuinely singular case is a STEADY solve with no Dirichlet data
        // ANYWHERE -- no channels and no 'o' edge -- which is caught below.
        if (hs_model == "roering_implicit" && bf["run_steady_state"])
        {
            const std::string bc = sf["boundary_conditions"];
            if (bc.find('o') == std::string::npos)
            {
                std::cerr << "\nFATAL: hillslope_channel_coupling: coupled with "
                             "run_steady_state and no 'o' edge.\n"
                             "  The steady hillslope problem is elliptic, so it "
                             "needs Dirichlet data somewhere.\n"
                             "  With no channel set AND no fixed-elevation ('o') "
                             "boundary there is none, and\n  the solution is not "
                             "determined -- the field drifts without bound.\n"
                             "  Give at least one 'o' edge in boundary_conditions, "
                             "or use a channel set.\n";
                return 1;
            }
        }

        if (pp.parameter_supplied("enable_d8_fluvial_erosion") &&
            bf["enable_d8_fluvial_erosion"])
        {
            std::cerr << "\nWARNING: hillslope_channel_coupling: coupled was "
                         "requested with\n  enable_d8_fluvial_erosion: true. "
                         "D8 can manufacture channel heads\n"
                         "  on diverging hillslopes, so drainage density may "
                         "depend on the router.\n"
                         "  Continuing because D8/coupled was explicitly "
                         "requested.\n";
        }

        if (bf["run_steady_state"])
        {
            std::cerr << "\nFATAL: hillslope_channel_coupling: coupled is not "
                         "available in the analytical\n  steady-state path "
                         "(run_steady_state). That path snaps channels first and "
                         "then\n  solves hillslopes against them, so it IS the "
                         "boundary-condition model by\n  construction. Coupled "
                         "behaviour exists only in the time-stepping path.\n";
            return 1;
        }

        // Routing: select D-infinity when the user left it unset, rather than
        // silently running D8.
        if (!pp.parameter_supplied("enable_dinf_fluvial_erosion") &&
            !pp.parameter_supplied("enable_d8_fluvial_erosion"))
        {
            opts.enable_d8_fluvial_erosion   = false;
            opts.enable_dinf_fluvial_erosion = true;
            routing_selected_by_regime       = true;
            // Reported below, in the configuration summary, so the D8/Dinf
            // line there shows what will actually run.
        }
    }

    if (resolved_regime == lsdtt::hillslope_coupling_regime::channels_as_boundaries &&
        regime_requested &&
        !(opts.incision_threshold_area > 0.0f) &&
        opts.explicit_channel_mask.empty())
    {
        std::cerr << "\nFATAL: hillslope_channel_coupling: channels_as_boundaries "
                      "needs a channel set,\n  but incision_threshold_specific_area is 0 "
                     "and no channel_mask_fname was given. There are\n  no "
                      "Dirichlet nodes to impose. Set incision_threshold_specific_area > 0, "
                     "supply a mask,\n  or ask for coupled.\n";
        return 1;
    }

    // The steady-state solvers take one uplift rate for the whole grid.
    if (!sf["uplift_rate_fname"].empty())
    {
        if (!opts.enable_uplift)
        {
            std::cerr << "\nFATAL: uplift_rate_fname is set but enable_uplift is false.\n";
            return 1;
        }
        for (const char* key : {"run_steady_state", "run_hillslope_steady_state",
                                "run_hillslope_on_loaded_dem"})
            if (bf[key])
            {
                std::cerr << "\nFATAL: uplift_rate_fname cannot be used with " << key
                          << ": the steady-state solvers assume a uniform uplift rate.\n";
                return 1;
            }
        if (bf["snap_initial_surface_to_steady_state"])
        {
            if (pp.parameter_supplied("snap_initial_surface_to_steady_state"))
            {
                std::cerr << "\nFATAL: uplift_rate_fname cannot be used with "
                             "snap_initial_surface_to_steady_state: true: the snap assumes a "
                             "uniform uplift rate.\n";
                return 1;
            }
            bf["snap_initial_surface_to_steady_state"] = false;
            std::cout << "NOTE: snap_initial_surface_to_steady_state is switched off because "
                         "uplift_rate_fname is set (the snap assumes uniform uplift).\n";
        }
    }

    std::cout << "\n--- Model configuration ---\n";
    std::cout << "  D8 fluvial erosion   : " << (opts.enable_d8_fluvial_erosion  ? "on" : "off")
              << "  Dinf fluvial erosion   : " << (opts.enable_dinf_fluvial_erosion  ? "on" : "off")
              << "  (K=" << opts.erodibility
              << (sf["erodibility_fname"].empty()
                    ? std::string("")
                    : std::string(" reference; per-pixel field from erodibility_fname"))
              << ", m=" << opts.m_exponent << ", n=" << opts.n_exponent << ")\n";
    if (opts.enable_d8_fluvial_erosion)
    {
        std::cout << "  Fluvial incision  : " << lsdtt::name_of(opts.fluvial_incision_algorithm_choice);
        if (opts.fluvial_incision_algorithm_choice == lsdtt::fluvial_incision_algorithm::tvd)
            std::cout << " (" << lsdtt::name_of(opts.fluvial_flux_limiter)
                      << ", cfl_safety " << opts.fluvial_cfl_safety << ")";
        std::cout << "\n";
    }
    {
        static const char* grid_names[] = {"auto", "parameters", "dem", "erodibility_raster",
                                           "lithology_raster"};
        std::cout << "  Model grid        : "
                  << grid_names[static_cast<int>(grid_source)] << ", input rasters "
                  << lsdtt::lem_input_raster_placement_name(placement_opts.placement) << "\n";
    }
    std::cout << "  Hillslope transp. : " << (opts.enable_hillslope_transport ? "on" : "off");
    if (opts.enable_hillslope_transport)
    {
        const std::string& hm = sf["hillslope_model"];
        std::cout << "  (model=" << hm
                  << ", kappa=" << opts.hillslope_diffusivity;
        if (hm == "roering_explicit_fv")
            std::cout << ", " << sf["explicit_fv_integrator"];
        if (hm == "roering" || hm == "cidre")
            std::cout << ", " << (opts.enable_nonlinear_hillslopes ? "nonlinear" : "linear");
        std::cout << ")";
    }
    std::cout << "\n";
    if (opts.enable_hillslope_transport)
        std::cout << "  Coupling scheme   : " << lsdtt::name_of(lsdtt::resolve_hillslope_coupling_scheme(
                         opts, bf["enable_hillslope_particles"]))
                  << (opts.coupling_scheme == lsdtt::hillslope_coupling_scheme::automatic
                          ? " (auto)" : " (requested)") << "\n";
    std::cout << "  Uplift            : " << (opts.enable_uplift ? "on" : "off")
              << "  (U=" << opts.uplift_rate << " m/yr"
              << (sf["uplift_rate_fname"].empty()
                    ? "" : " reference; per-pixel field from uplift_rate_fname") << ")\n";
    std::cout << "  Timestep          : " << opts.timestep << " yr\n";
    std::cout << "  Coupling regime   : " << lsdtt::name_of(resolved_regime)
              << (regime_requested ? " (requested)" : " (inferred from "
                                                       "incision_threshold_specific_area)")
              << "\n"
              << "                      "
              << (resolved_regime == lsdtt::hillslope_coupling_regime::coupled
                    ? "no Dirichlet channels: drainage density EMERGES"
                    : "channels are Dirichlet nodes: drainage density is IMPOSED")
              << "\n";
    if (routing_selected_by_regime)
        std::cout << "                      selected D-infinity routing "
                     "(D8 would manufacture channel heads)\n";

    {
        // The erosivity convention and the Peclet exponent it implies. One flag
        // sets both, and a run that reported one and applied the other would be
        // undetectable from its output.
        const double m = static_cast<double>(opts.m_exponent);
        const double n = static_cast<double>(opts.n_exponent);
        std::cout << "  Erosivity         : "
                  << (opts.divide_area_by_dx
                        ? "specific area a = A/dx (Bonetti/Litwin)"
                        : "total area A (Perron)")
                  << ", Peclet exponent p = "
                  << (opts.divide_area_by_dx ? (m + n) : (2.0 * m + n)) << "\n";
    }

    std::cout << "  Boundary conds    : " << opts.boundary_conditions << "\n";

    // The channel threshold in all three forms. The number alone is ambiguous:
    // its UNITS depend on divide_area_by_dx (specific area in metres when set,
    // map area in m^2 when not), so a reader cannot tell what was asked for
    // without the convention beside it.
    if (opts.incision_threshold_area > 0.0f)
    {
        const double dx = static_cast<double>(dem.get_meta().cell_size);
        const auto ct = lsdtt::describe_channel_threshold(
            static_cast<double>(opts.incision_threshold_area),
            dx, opts.divide_area_by_dx);
        std::cout << "  Channel threshold : " << opts.incision_threshold_area
                  << (opts.divide_area_by_dx
                        ? " m of SPECIFIC area (divide_area_by_dx on)"
                        : " m^2 of MAP area (divide_area_by_dx off)")
                  << "\n"
                  << "                      = " << ct.map_area_m2 << " m^2 map area"
                  << " = " << ct.specific_area_m << " m specific area"
                  << " = " << ct.equivalent_pixels << " upstream pixels at dx="
                  << dx << " m\n";
    }
    std::cout << "  Threads           : " << opts.n_threads << "\n";

    // -------------------------------------------------------------------------
    // Build or load initial DEM
    // -------------------------------------------------------------------------
    

    const bool load_from_file = bf["read_initial_dem"];
    // Mode 2: the K raster's validity mask, which becomes the model domain.
    std::vector<std::uint8_t> model_grid_footprint;

    if (load_from_file)
    {
        const std::string input_path = pp.get_full_read_path();
        std::cout << "\nLoading initial DEM: " << input_path << "\n";
        try
        {
            loader.open_raster(input_path);
            loader.print_raster_info();
            loader.get_meta().check_projected_metres();
            dem = lsdtt::lsdtt_raster_cpu(loader);
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: " << e.what() << "\n";
            return 1;
        }
    }
    else
    {
        // Synthetic flat or noise surface, on the model grid. With
        // model_grid_source: parameters a supplied WKT keeps the lower-left corner
        // at (0, 0) and none centres the grid on the default synthetic
        // georeference (Watopia, UTM zone 58S). With erodibility_raster the grid
        // comes from the K raster: its dimensions on the synthetic georeference
        // (relabel_whole_raster), or the whole grid of a real place
        // (as_georeferenced, mode 2), whose nodata footprint becomes the domain.
        const std::string crs_wkt = sf["synthetic_crs_wkt"];
        std::vector<std::string> grid_warnings;
        lsdtt::lsdtt_raster_meta syn_meta;
        try
        {
            if (grid_source == lsdtt::lem_model_grid_source::erodibility_raster)
            {
                const std::string k_path = pp.add_read_path_if_needed(sf["erodibility_fname"]);
                lsdtt::lsdtt_data_loader k_loader;
                k_loader.open_raster(k_path);
                const lsdtt::lsdtt_lem_source_grid k_src =
                    lsdtt::describe_lem_source_grid(k_loader, "erodibility");
                if (placement_opts.placement == lsdtt::lem_input_raster_placement::as_georeferenced)
                {
                    syn_meta = lsdtt::make_lem_model_grid_from_raster(k_src, "erodibility");
                    model_grid_footprint = k_loader.read_full().mask;
                    std::cout << "\nModel grid from the erodibility raster (a real place): "
                              << syn_meta.crs_name() << ", origin (" << std::setprecision(12)
                              << syn_meta.x_min << ", " << syn_meta.y_min << ")"
                              << std::defaultfloat << std::setprecision(6) << "\n";
                }
                else
                {
                    syn_meta = lsdtt::make_lem_model_grid_from_raster_dimensions(
                        k_src, crs_wkt, &grid_warnings);
                    std::cout << "\nModel grid from the erodibility raster's dimensions, on "
                                 "the synthetic georeference.\n";
                }
            }
            else
            {
                syn_meta = lsdtt::make_lem_synthetic_grid(
                    ifs["n_rows"], ifs["n_cols"], static_cast<double>(ff["cell_size_metres"]),
                    crs_wkt, &grid_warnings);
            }
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: " << e.what() << "\n";
            return 1;
        }
        for (const auto& w : grid_warnings) std::cerr << "WARNING: " << w << "\n";
        const int   nr = syn_meta.n_rows;
        const int   nc = syn_meta.n_cols;
        const float dx = static_cast<float>(syn_meta.cell_size);

        const std::string surf_type = sf["noise_type"];
        std::cout << "\nBuilding synthetic " << surf_type << " surface: "
                  << nr << " x " << nc << " @ " << dx << " m\n";

        if (!syn_meta.crs_wkt.empty()) {
            std::cout << "Assigned projection to synthetic raster"
                      << (!model_grid_footprint.empty()
                            ? " (from the erodibility raster).\n"
                            : crs_wkt.empty() ? " (default: Watopia, UTM zone 58S).\n"
                                              : ".\n");
        }

        if (surf_type == "white_noise")
        {
            std::cout << "I'm building an initial white noise surface." << std::endl;
            dem = lsdtt::generate_uniform_random_noise_surface(
                syn_meta,
                ifs["random_seed"],
                0.0,
                static_cast<double>(ff["max_initial_elevation"]),
                ifs["n_threads"]
            );
        }
        else if (surf_type == "red_noise")
        {
            std::cout << "I'm building an initial red noise surface." << std::endl;
            dem = lsdtt::generate_red_noise_surface(
                syn_meta,
                ifs["random_seed"],
                0.0,
                static_cast<double>(ff["noise_target_stddev_metres"]),
                ifs["noise_blur_passes"],
                ifs["n_threads"]
            );
        }
        else if (surf_type == "diamond_square")
        {
            std::cout << "I'm building an initial diamond square surface." << std::endl;
            dem = lsdtt::generate_diamond_square_surface(
                syn_meta,
                ifs["random_seed"],
                static_cast<double>(ff["diamond_square_roughness"]),
                1.0,
                0.0,
                static_cast<double>(ff["noise_target_stddev_metres"]),
                ifs["n_threads"]
            );
        }
        else
        {
            // flat (default) - all zeros
            const std::size_t n = static_cast<std::size_t>(nr) * nc;
            std::vector<float>   data(n, 0.0f);
            std::vector<uint8_t> mask(n, 1);

            dem = lsdtt::lsdtt_raster_cpu(
                std::move(data), std::move(mask), syn_meta);
        }

        // Mode 2: the model domain is the K raster's footprint. Its nodata pixels
        // become DEM nodata before any conditioning, so the boundary flats below
        // treat the footprint edge as a fixed base level on o/b sides.
        if (!model_grid_footprint.empty())
        {
            try
            {
                const std::size_t removed = lsdtt::apply_lem_source_footprint(
                    dem, model_grid_footprint, "erodibility");
                const std::size_t total = model_grid_footprint.size();
                std::cout << "Model domain = the erodibility raster's footprint: " << removed
                          << " nodata pixels removed ("
                          << 100.0 * static_cast<double>(total - removed) / total
                          << "% of the grid valid).\n";
            }
            catch (const std::exception& e)
            {
                std::cerr << "FATAL: " << e.what() << "\n";
                return 1;
            }
        }

        if (ff["initial_surface_slope"] < 0.0f)
        {
            std::cerr << "FATAL: initial_surface_slope must be non-negative.\n";
            return 1;
        }
        if (ff["initial_surface_slope"] > 0.0f)
        {
            std::cout << "Adding " << ff["initial_surface_slope"]
                      << " slope toward declared open boundaries.\n";
            dem = lsdtt::superimpose_open_boundary_gradient(
                dem, sf["boundary_conditions"], ff["initial_surface_slope"]);
        }
    }



    // -------------------------------------------------------------------------
    // Apply Sinuous Boundary Mask (if enabled)
    // Runs before secondary conditionings so that boundary states are respected.
    // -------------------------------------------------------------------------
    if (bf["enable_sinuous_n_boundary"] || bf["enable_sinuous_s_boundary"])
    {
        std::cout << "\nApplying sinuous boundaries...\n";
        try
        {
            dem = lsdtt::apply_sinuous_domain_mask(
                dem, 
                bf["enable_sinuous_n_boundary"], ff["sinuous_n_amplitude_fraction"], ifs["sinuous_n_n_waves"], ff["sinuous_n_phase_offset"],
                bf["enable_sinuous_s_boundary"], ff["sinuous_s_amplitude_fraction"], ifs["sinuous_s_n_waves"], ff["sinuous_s_phase_offset"],
                base_elev
            );
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: applying sinuous boundary failed: " << e.what() << "\n";
            return 1;
        }
    }

    // -------------------------------------------------------------------------
    // Identify boundary pixels and explicitly bind them to baselevel
    // -------------------------------------------------------------------------
    std::vector<std::int64_t> boundary_flats = lsdtt::build_boundary_flats(dem, opts.boundary_conditions);
    std::cout << "Boundary pixels identified: " << boundary_flats.size() << "\n";

    // -------------------------------------------------------------------------
    // Optional explicit channel mask (overrides the drainage-area Dirichlet set
    // for the hillslope step; Sec8).  Loaded from read_path + channel_mask_fname.
    // -------------------------------------------------------------------------
    if (!sf["channel_mask_fname"].empty())
    {
        const std::string mask_path = pp.add_read_path_if_needed(sf["channel_mask_fname"]);
        std::cout << "Loading channel mask: " << mask_path << "\n";
        try
        {
            // Same grid rules as every LEM input raster (D1c): strict unless
            // input_raster_placement places it.
            lsdtt::lsdtt_lem_input_raster_placement_options mask_place = placement_opts;
            mask_place.categorical = true;
            const lsdtt::lsdtt_lem_prepared_input_raster prepared =
                lsdtt::prepare_lem_input_raster(mask_path, dem.get_meta(), mask_place,
                                                "channel mask");
            for (const auto& n : prepared.notes) std::cout << "  " << n << "\n";
            for (const auto& w : prepared.warnings) std::cerr << "WARNING: " << w << "\n";
            const lsdtt::lsdtt_raster_cpu& mask_raster = prepared.raster;
            const std::vector<float>&   md = mask_raster.get_data();
            const std::vector<uint8_t>& mk = mask_raster.get_mask();
            opts.explicit_channel_mask.assign(md.size(), 0);
            std::size_t n_ch = 0;
            for (std::size_t i = 0; i < md.size(); ++i)
                if (mk[i] && md[i] > 0.5f) { opts.explicit_channel_mask[i] = 1; ++n_ch; }
            std::cout << "  channel pixels in mask: " << n_ch << "\n";
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: could not load channel mask: " << e.what() << "\n";
            return 1;
        }
    }

    // -------------------------------------------------------------------------
    // Optional per-pixel erodibility (erodibility_fname). The loaded field is the
    // BASE field: before each step it is scaled by K_forcing / erodibility (the
    // forcing-history rule) into opts.erodibility_field.
    // -------------------------------------------------------------------------
    const float erodibility_reference = ff["erodibility"];
    std::vector<float> erodibility_base_field;
    const bool erodibility_field_active = !sf["erodibility_fname"].empty();
    if (erodibility_field_active)
    {
        const std::string k_path = pp.add_read_path_if_needed(sf["erodibility_fname"]);
        std::cout << "\nErodibility raster: " << k_path << "\n"
                  << "  placement       : "
                  << lsdtt::lem_input_raster_placement_name(placement_opts.placement) << "\n";
        lsdtt::lsdtt_lem_erodibility_field_options fo;
        fo.reference_erodibility = erodibility_reference;
        fo.model_m_exponent = opts.m_exponent;
        fo.model_n_exponent = opts.n_exponent;
        fo.divide_area_by_dx = opts.divide_area_by_dx;
        fo.source_label = "erodibility";
        fo.stated.m_exponent = ff["erodibility_raster_m_exponent"];
        fo.stated.n_exponent = ff["erodibility_raster_n_exponent"];
        fo.stated.cell_size = ff["erodibility_raster_calibration_cell_size_metres"];
        try
        {
            if (sf["erodibility_raster_area_convention"] != "unstated")
                fo.stated.area_convention = lsdtt::parse_erodibility_area_convention(
                    sf["erodibility_raster_area_convention"]);
            const lsdtt::lsdtt_lem_erodibility_field field =
                lsdtt::load_lem_erodibility_field(k_path, dem, placement_opts, fo);
            for (const auto& n : field.notes) std::cout << "  " << n << "\n";
            std::cout << "  units           : " << field.units << "\n";
            if (field.conversion_factor != 1.0)
                std::cout << "  K range (raster): " << field.min_value / field.conversion_factor
                          << " to " << field.max_value / field.conversion_factor << "\n";
            std::cout << "  K range (run)   : " << field.min_value << " to " << field.max_value
                      << " (mean " << field.mean_value << ", " << field.n_valid
                      << " pixels)\n";
            for (const auto& w : field.warnings) std::cerr << "WARNING: " << w << "\n";
            erodibility_base_field = field.values;
            opts.erodibility_field = erodibility_base_field;
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: " << e.what() << "\n";
            return 1;
        }
    }

    // -------------------------------------------------------------------------
    // Optional per-pixel uplift (uplift_rate_fname). As for K, the loaded field is
    // the BASE field: a forcing history scales it by U_forcing / uplift_rate.
    // -------------------------------------------------------------------------
    const float uplift_reference = ff["uplift_rate"];
    std::vector<float> uplift_base_field;
    const bool uplift_field_active = !sf["uplift_rate_fname"].empty();
    if (uplift_field_active)
    {
        const std::string u_path = pp.add_read_path_if_needed(sf["uplift_rate_fname"]);
        std::cout << "\nUplift rate raster: " << u_path << "\n"
                  << "  placement       : "
                  << lsdtt::lem_input_raster_placement_name(placement_opts.placement) << "\n";
        try
        {
            const lsdtt::lsdtt_lem_uplift_field field =
                lsdtt::load_lem_uplift_field(u_path, dem, placement_opts);
            for (const auto& n : field.notes) std::cout << "  " << n << "\n";
            std::cout << "  U range         : " << field.min_value << " to " << field.max_value
                      << " m/yr (mean " << field.mean_value << ", " << field.n_valid
                      << " pixels)\n";
            for (const auto& w : field.warnings) std::cerr << "WARNING: " << w << "\n";
            uplift_base_field = field.values;
            opts.uplift_field = uplift_base_field;
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: " << e.what() << "\n";
            return 1;
        }
    }
    auto uplift_field_summary = [&]()
    {
        return lsdtt::summarise_lem_erodibility_field(opts.uplift_field, dem.get_mask());
    };

    // Lambda to snap all structurally-sound boundary pixels to user-defined baselevel elevation
    auto enforce_baselevel = [&]() {
        std::vector<float>& z_ref = dem.get_data();
        for (std::int64_t flat : boundary_flats)
        {
            z_ref[static_cast<std::size_t>(flat)] = base_elev;
        }
    };

    // Pin the boundary to base level. This is right for a synthetic LEM run,
    // where the boundary IS the base level and the interior is noise to be
    // cleared -- but it OVERWRITES real elevations on a loaded DEM.
    //
    // run_hillslope_on_loaded_dem exists to leave the loaded surface alone
    // apart from its hillslopes, so pinning the boundary there would silently
    // destroy the very data the mode is meant to preserve. Measured on a
    // step-change DEM before this guard: boundary mean 796.8 m -> 200.7 m and
    // interior max 1571 m -> 265 m, because the solve then relaxed the whole
    // surface toward a zeroed rim.
    if (!bf["run_hillslope_on_loaded_dem"])
        enforce_baselevel(); // Clear off any white/red/fractal noise immediately

    // Lambda to write the hillslope Dirichlet channel mask of a surface, so a
    // fluvial run can freeze its network for a later hillslopes-only run, and so an
    // animation can show the network migrating.  `descriptor` names the output.
    // used_mask: the channel set the model actually solved against, when the
    // caller has it. The equilibration cycle builds its set with D8 routing and
    // a hysteresis rule (a pixel that was already channel stays channel down to
    // channel_hysteresis_factor * threshold), neither of which a fresh
    // area-threshold recomputation reproduces -- so writing a recomputed mask
    // there produced a file that disagreed with the Dirichlet set of the solve.
    auto write_channel_mask = [&](const lsdtt::lsdtt_raster_cpu& final_dem,
                                  const std::string& descriptor,
                                  const std::vector<std::uint8_t>* used_mask = nullptr) {
        if (!bf["write_channel_mask_raster"]) return;

        const std::string mask_path =
            pp.make_output_path(descriptor, fmt_ext(out_fmt));
        std::cout << "Writing channel mask: " << mask_path << "\n";
        try
        {
            // The mask may be defined at its own area threshold, so that a run
            // eroding fluvially everywhere can still emit a channel network. An
            // explicit threshold is a request for a DIFFERENT network, so it
            // takes precedence over the set the model used.
            const bool own_threshold =
                ff["channel_mask_threshold_specific_area"] > 0.0f;
            const bool write_used =
                !own_threshold && used_mask != nullptr &&
                used_mask->size() == final_dem.get_mask().size();

            std::vector<std::uint8_t> is_channel;
            if (write_used)
            {
                is_channel = *used_mask;
                std::cout << "  (the channel set used by the hillslope solve)\n";
            }
            else
            {
                lsdtt::lsdtt_lem_options mask_opts = opts;
                if (own_threshold)
                    mask_opts.incision_threshold_area =
                        ff["channel_mask_threshold_specific_area"];
                is_channel = lsdtt::compute_lem_channel_mask(final_dem, mask_opts);
            }

            const std::vector<std::uint8_t>& valid = final_dem.get_mask();
            const lsdtt::lsdtt_raster_meta&  mm    = final_dem.get_meta();
            const float ndv = static_cast<float>(mm.no_data_value);

            std::vector<float> mask_z(is_channel.size());
            std::size_t n_ch = 0;
            for (std::size_t i = 0; i < is_channel.size(); ++i)
            {
                if (!valid[i]) { mask_z[i] = ndv; continue; }
                mask_z[i] = is_channel[i] ? 1.0f : 0.0f;
                if (is_channel[i]) ++n_ch;
            }
            std::cout << "  channel pixels: " << n_ch << "\n";

            loader.write_full(mask_z, mm, mask_path, out_fmt);
        }
        catch (const std::exception& e)
        {
            std::cerr << "Warning: channel mask write failed: " << e.what() << "\n";
        }
    };

    // Lambda to write the per-pixel erosion rate of a step (m/yr).  The field comes
    // straight from the step statistics, so it is the rate the model actually
    // applied over that step, not a re-derivation.
    // The erodibility that drove the last step: the scaled field when an
    // erodibility raster is active, else the uniform scalar. DEM-nodata is nodata.
    auto write_erodibility = [&](const lsdtt::lsdtt_raster_cpu& state,
                                 const std::string& descriptor) {
        if (!bf["write_erodibility_raster"]) return;
        const std::string path = pp.make_output_path(descriptor, fmt_ext(out_fmt));
        try
        {
            const std::vector<std::uint8_t>& valid = state.get_mask();
            const lsdtt::lsdtt_raster_meta&  mm    = state.get_meta();
            std::vector<float> k = opts.erodibility_field.empty()
                ? std::vector<float>(valid.size(), opts.erodibility)
                : opts.erodibility_field;
            const float ndv = static_cast<float>(mm.no_data_value);
            for (std::size_t i = 0; i < k.size() && i < valid.size(); ++i)
                if (!valid[i]) k[i] = ndv;
            loader.write_full(k, mm, path, out_fmt);
        }
        catch (const std::exception& e)
        {
            std::cerr << "Warning: erodibility write failed: " << e.what() << "\n";
        }
    };

    auto write_erosion_rate = [&](const std::vector<float>& erosion_rate,
                                  const lsdtt::lsdtt_raster_cpu& state,
                                  const std::string& descriptor) {
        if (!bf["write_erosion_rate_raster"] || erosion_rate.empty()) return;

        const std::string path = pp.make_output_path(descriptor, fmt_ext(out_fmt));
        try
        {
            const std::vector<std::uint8_t>& valid = state.get_mask();
            const lsdtt::lsdtt_raster_meta&  mm    = state.get_meta();
            const float ndv = static_cast<float>(mm.no_data_value);

            std::vector<float> e = erosion_rate;
            for (std::size_t i = 0; i < e.size() && i < valid.size(); ++i)
                if (!valid[i]) e[i] = ndv;

            loader.write_full(e, mm, path, out_fmt);
        }
        catch (const std::exception& e)
        {
            std::cerr << "Warning: erosion rate write failed: " << e.what() << "\n";
        }
    };


    // -------------------------------------------------------------------------
    // Initial surface conditioning (random surfaces only):
    //   1. Superimpose N-S parabola     (if parabola_relief > 0)
    //   2. Breach depressions           (if either conditioning param > 0)
    //   3. Add small post-breach noise  (if post_breach_noise_relief > 0)
    // This suppresses internal basins and breaks up the large flats that
    // breach/fill leaves behind, which otherwise produce unnaturally regular
    // drainage networks.
    // -------------------------------------------------------------------------
    const bool do_parabola = !bf["read_initial_dem"]
                             && ff["parabola_relief"] > 0.0f
                             && sf["noise_type"] != "flat";
    const bool do_breach   = !bf["read_initial_dem"]
                             && sf["noise_type"] != "flat"
                             && (ff["parabola_relief"] > 0.0f
                                 || ff["post_breach_noise_relief"] > 0.0f);
    const bool do_noise    = !bf["read_initial_dem"]
                             && ff["post_breach_noise_relief"] > 0.0f
                             && sf["noise_type"] != "flat";

    if (do_parabola)
    {
        std::cout << "Superimposing N-S parabola (peak=" << ff["parabola_relief"] << " m)...\n";
        dem = lsdtt::superimpose_ns_parabola(dem, ff["parabola_relief"]);
        enforce_baselevel();  // Re-pin boundaries in case the parabola lifted them
    }

    if (do_breach)
    {
        std::cout << "Breaching depressions (Lindsay 2016)...\n";
        try { dem = lsdtt::breach_depressions(dem, ifs["n_threads"]); }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: breaching failed: " << e.what() << "\n";
            return 1;
        }
    }

    if (do_noise)
    {
        const float half = ff["post_breach_noise_relief"];
        std::cout << "Adding post-breach noise (amplitude=" << half << " m)...\n";
        const lsdtt::lsdtt_raster_cpu noise =
            lsdtt::generate_uniform_random_noise_surface(
                dem.get_meta(),
                ifs["random_seed"] + 1,   // offset so pattern differs from initial surface
                static_cast<double>(-half),
                static_cast<double>( half),
                ifs["n_threads"]);
        // Add noise to dem pixel-by-pixel (valid cells only)
        const auto& meta_d = dem.get_meta();
        const std::int64_t n_cells =
            static_cast<std::int64_t>(meta_d.n_rows) * meta_d.n_cols;
        std::vector<float> zd = dem.get_data();
        const std::vector<float>& zn = noise.get_data();
        const std::vector<uint8_t>& md = dem.get_mask();
        for (std::int64_t i = 0; i < n_cells; ++i)
            if (md[static_cast<std::size_t>(i)])
                zd[static_cast<std::size_t>(i)] += zn[static_cast<std::size_t>(i)];
        dem = lsdtt::lsdtt_raster_cpu(
            std::move(zd),
            std::vector<uint8_t>(md),
            meta_d);
            
        enforce_baselevel(); // Re-pin boundaries to wipe off final noise layer
    }

    // Can this grid represent a hillslope at all? A coupled run whose hillslopes
    // are only a few cells wide still converges, still reports ~100% of the uplift
    // rate, and still writes a plausible landscape -- it is simply all channel, and
    // nothing else in the output says so.
    if (opts.enable_hillslope_transport)
    {
        const lsdtt::hillslope_resolution_estimate hres =
            lsdtt::estimate_hillslope_resolution(
                static_cast<double>(opts.hillslope_diffusivity),
                // With a K field the most erodible pixels make the narrowest
                // hillslopes, so they set the resolution requirement.
                static_cast<double>(erodibility_field_active
                    ? lsdtt::summarise_lem_erodibility_field(erodibility_base_field,
                                                             dem.get_mask()).max_value
                    : opts.erodibility),
                static_cast<double>(dem.get_meta().cell_size),
                static_cast<double>(opts.m_exponent),
                static_cast<double>(opts.n_exponent),
                opts.divide_area_by_dx);

        if (hres.cells > 0.0)
            std::cout << "  Hillslope scale   : L_h ~ " << hres.L_h_m << " m ("
                      << hres.cells << " cells across a hillslope)\n";
        if (hres.under_resolved)
            std::cerr << "\nWARNING: " << hres.warning << "\n\n";
    }

    // Is the timestep small enough for the COUPLED solve to be accurate? Both
    // solvers are unconditionally stable, so neither will complain.
    {
        const lsdtt::lsdtt_lem_timestep_diagnosis td =
            lsdtt::diagnose_lem_timestep(dem,
                                         // With an uplift field the fastest pixels decide.
                                         static_cast<double>(uplift_field_active
                                             ? uplift_field_summary().max_value
                                             : opts.uplift_rate),
                                         static_cast<double>(opts.timestep),
                                         static_cast<double>(ff["timestep_target_ratio"]));
        if (td.reference_slope > 0.0)
        {
            std::cout << "  Timestep ratio    : " << td.ratio
                      << "  (U*dt = " << td.uplift_per_step_m
                      << " m vs cell relief " << td.cell_relief_m << " m)\n";
            if (td.too_large && !bf["adaptive_timestep"])
                std::cerr << "\nWARNING: " << td.warning << "\n\n";
        }
    }

    // Optionally pit-fill the initial surface (applied after conditioning)
    if (bf["fill_initial_surface"])
    {
        std::cout << "Filling initial surface (min_slope=" << ff["fill_min_slope"] << ")...\n";
        try
        {
            dem = lsdtt::fill_pits(dem, ff["fill_min_slope"], sf["boundary_conditions"], ifs["n_threads"]);
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: pit filling failed: " << e.what() << "\n";
            return 1;
        }
    }

    // -------------------------------------------------------------------------
    // Hillslope-only mode (optional - exits after writing output)
    //
    // Solve hillslopes on the LOADED surface, holding channels fixed as
    // Dirichlet boundaries, WITHOUT re-snapping the fluvial field.
    //
    // This exists because the fluvial field is sometimes the thing you must not
    // touch. A step-change landscape carries a migrating knickpoint: it is a
    // transient, not a steady state, and running run_steady_state over it snaps
    // the channels to a single ksn and erases the very feature under study. The
    // one-shot hillslope step below cannot be used on its own because it reads
    // the steady-state result. Here the channels keep whatever elevations they
    // arrived with, and only hillslope pixels are solved.
    // -------------------------------------------------------------------------
    if (bf["run_hillslope_on_loaded_dem"])
    {
        if (!bf["run_hillslope_steady_state"])
        {
            std::cerr << "FATAL: run_hillslope_on_loaded_dem requires "
                         "run_hillslope_steady_state: true -- it selects which "
                         "surface the hillslope solve runs on, it does not "
                         "switch the solve on.\n";
            return 1;
        }

        const std::string hs_solver = sf["hillslope_ss_model"];
        const bool is_critical_slope =
            hs_solver == "critical_slope" || hs_solver == "critical-slope";
        const float thresh = ff["incision_threshold_specific_area"];
        if (thresh <= 0.0f && opts.explicit_channel_mask.empty() && !is_critical_slope)
        {
            std::cerr << "FATAL: run_hillslope_on_loaded_dem requires "
                         "incision_threshold_specific_area > 0 or channel_mask_fname; "
                         "the channel pixels are the Dirichlet set that pins "
                         "the solve.\n";
            return 1;
        }

        std::cout << "\n--- Hillslope solve on the loaded DEM "
                     "(fluvial field untouched) ---\n";

        lsdtt::lsdtt_flowinfo_options hs_fi_opts;
        hs_fi_opts.boundary_conditions = sf["boundary_conditions"];
        hs_fi_opts.build_s_vector      = false;
        hs_fi_opts.n_threads           = ifs["n_threads"];

        std::vector<double> hs_area;
        if (opts.explicit_channel_mask.empty())
        {
            try
            {
                lsdtt::lsdtt_flowinfo flow(dem.get_data_array(), dem.get_mask_array(),
                                           dem.get_meta(), hs_fi_opts);
                hs_area = flow.accumulate();
            }
            catch (const std::exception& e)
            {
                std::cerr << "FATAL: flow routing failed: " << e.what() << "\n";
                return 1;
            }
        }

        const lsdtt::lsdtt_raster_meta& hm = dem.get_meta();
        const float   dxh = static_cast<float>(hm.cell_size);
        const int64_t nh  = static_cast<int64_t>(hm.n_rows) * hm.n_cols;
        const std::vector<uint8_t>& hmask = dem.get_mask();

        std::vector<uint8_t> is_channel(static_cast<size_t>(nh), 0);
        int64_t n_chan = 0;
        if (!opts.explicit_channel_mask.empty())
        {
            is_channel = opts.explicit_channel_mask;
            n_chan = static_cast<int64_t>(std::count(
                is_channel.begin(), is_channel.end(), uint8_t{1}));
            std::cout << "  Channel pixels (explicit mask): " << n_chan
                      << "  Hillslope pixels: " << (nh - n_chan) << "\n";
        }
        else if (thresh > 0.0f)
        {
            for (int64_t flat = 0; flat < nh; ++flat)
            {
                if (!hmask[static_cast<size_t>(flat)]) continue;
                double A = hs_area[static_cast<size_t>(flat)];
                if (bf["divide_area_by_dx"]) A /= static_cast<double>(dxh);
                if (A >= static_cast<double>(thresh))
                {
                    is_channel[static_cast<size_t>(flat)] = 1;
                    ++n_chan;
                }
            }
            std::cout << "  Channel pixels (A >= " << thresh << "): " << n_chan
                      << "  Hillslope pixels: " << (nh - n_chan) << "\n";
        }
        else
        {
            // A coupled E2 landscape has no imposed channel set. The
            // critical-slope preconditioner is not an elliptic solve and only
            // needs seeds from which to integrate the limiting gradient, so its
            // declared open boundaries are sufficient anchors. This exception
            // is deliberately unavailable to the linear/Roering steady solves,
            // which remain singular without Dirichlet channels or boundaries.
            const std::string& bc = sf["boundary_conditions"];
            auto bc_at = [&](std::size_t i) -> char
            { return bc.size() > i ? bc[i] : 'o'; };
            const char bn = bc_at(0), be = bc_at(1);
            const char bs = bc_at(2), bw = bc_at(3);
            for (int r = 0; r < hm.n_rows; ++r)
                for (int c = 0; c < hm.n_cols; ++c)
                {
                    const std::size_t flat = static_cast<std::size_t>(r) * hm.n_cols + c;
                    if (!hmask[flat]) continue;
                    if ((r == 0 && bn == 'o') || (c == hm.n_cols - 1 && be == 'o')
                        || (r == hm.n_rows - 1 && bs == 'o') || (c == 0 && bw == 'o'))
                    {
                        is_channel[flat] = 1;
                        ++n_chan;
                    }
                }
            std::cout << "  Open-boundary anchor pixels: " << n_chan
                      << "  Interior pixels: " << (nh - n_chan) << "\n";
        }

        if (n_chan == 0)
        {
            std::cerr << "FATAL: no channel pixels at incision_threshold_specific_area="
                      << thresh << "; the hillslope solve would have no "
                         "Dirichlet set. Lower the threshold.\n";
            return 1;
        }

        // critical_slope is not an elliptic solve: it imposes S_c by upslope
        // integration from the channels, so there is no iteration, tolerance or
        // omega. It is handled separately and exits early.
        if (hs_solver == "critical_slope" || hs_solver == "critical-slope")
        {
            std::cout << "  Solver         : critical_slope (imposed by upslope "
                         "integration, not iterated)\n"
                      << "  Sc=" << ff["critical_hillslope_slope"] << "\n";

            lsdtt::lsdtt_critical_slope_options cs_opts;
            cs_opts.mode                = lsdtt::critical_slope_mode::fixed_gradient;
            cs_opts.S_c                 = static_cast<double>(ff["critical_hillslope_slope"]);
            cs_opts.is_channel_override = is_channel;
            cs_opts.clamp_only          = bf["critical_slope_clamp_only"];
            if (ff["critical_slope_clamp_fraction"] > 0.0f)
                cs_opts.S_c *= static_cast<double>(ff["critical_slope_clamp_fraction"]);

            lsdtt::lsdtt_critical_slope_result cs_result;
            try
            {
                lsdtt::lsdtt_flowinfo cs_flow(
                    dem.get_data_array(), dem.get_mask_array(),
                    dem.get_meta(), hs_fi_opts);
                cs_result = lsdtt::impose_critical_slope_hillslopes(
                    cs_flow, dem, cs_opts);
            }
            catch (const std::exception& e)
            {
                std::cerr << "FATAL: critical-slope hillslopes failed: "
                          << e.what() << "\n";
                return 1;
            }

            std::cout << "  Hillslope pixels: " << cs_result.n_hillslope_pixels
                      << "  max relief above channel: "
                      << cs_result.max_hillslope_relief_m << " m"
                      << "  max steps: " << cs_result.max_hillslope_steps << "\n";

            const std::string cs_path =
                pp.make_output_path("_hillslope_on_loaded_dem", fmt_ext(out_fmt));
            std::cout << "Writing: " << cs_path << "\n";
            try { safe_write(cs_result.elevation, cs_path); }
            catch (const std::exception& e)
            {
                std::cerr << "FATAL: writing hillslope elevation failed: "
                          << e.what() << "\n";
                return 1;
            }

            pp.print_help(help_map, pp.get_write_fname() + "_README",
                          k_status, k_citation);
            pp.print_parameters();
            std::cout << "\nlsdtt-lem: done.\n";
            return run_record.succeed();
        }

        lsdtt::lsdtt_hillslope_steady_state_options hs_opts;
        hs_opts.D                   = ff["hillslope_diffusivity"];
        hs_opts.U                   = ff["uplift_rate"];
        hs_opts.Sc                  = ff["critical_hillslope_slope"];
        hs_opts.boundary_conditions = sf["boundary_conditions"];
        hs_opts.tolerance           = ff["hillslope_ss_tolerance"];
        hs_opts.max_iterations      = ifs["hillslope_ss_max_iterations"];
        hs_opts.sor_omega           = ff["hillslope_sor_omega"];
        hs_opts.n_threads           = ifs["n_threads"];

        if (hs_solver == "roering")      hs_opts.nonlinear = true;
        else if (hs_solver == "linear")  hs_opts.nonlinear = false;
        else                             hs_opts.nonlinear = bf["enable_nonlinear_hillslopes"];

        // 'linear' and 'roering' name the EXPLICIT solvers, which are retained for
        // testing and for Eigen-free builds but are not offered as user options:
        // they are CFL-limited and less stable than the implicit path. In a
        // steady-state run they never had any effect anyway -- every value except
        // 'cidre' routed to the same solver -- so this only makes that visible.
        if (hs_solver == "linear" || hs_solver == "roering")
            std::cout << "\nNOTE: hillslope_model '" << hs_solver
                      << "' selects an explicit solver, which is retained for testing\n"
                         "      and for builds without Eigen. Using the implicit "
                         "(Newton) steady-state\n      solver instead; set "
                         "enable_nonlinear_hillslopes to choose the flux law.\n";

        std::cout << "  Solver         : " << hs_solver
                  << " (" << (hs_opts.nonlinear ? "nonlinear" : "linear") << ")\n"
                  << "  D=" << hs_opts.D << "  U=" << hs_opts.U;
        if (hs_opts.nonlinear) std::cout << "  Sc=" << hs_opts.Sc;
        std::cout << "  omega=" << hs_opts.sor_omega
                  << "  tol=" << hs_opts.tolerance
                  << "  max_iter=" << hs_opts.max_iterations << "\n";

        lsdtt::lsdtt_hillslope_steady_state_result hs_result;
        try
        {
            if (hs_solver == "cidre")
                hs_result = lsdtt::compute_cidre_hillslope_steady_state(
                    dem, is_channel, hs_opts);
            else
            {
                lsdtt::lsdtt_hillslope_solve_report rep;
                hs_result = lsdtt::compute_hillslope_steady_state_auto(
                    dem, is_channel, hs_opts, bf["hillslope_force_sor"], &rep);
                std::cout << "  Solver used    : " << rep.solver_used
                          << "  " << rep.detail << "\n";
                if (!rep.warning.empty())
                    std::cerr << "  NOTE: " << rep.warning << "\n";
            }
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: hillslope solve failed: " << e.what() << "\n";
            return 1;
        }

        std::cout << "  Iterations: " << hs_result.n_iterations
                  << "  max|Deltaz|: " << hs_result.final_residual
                  << "  converged: " << (hs_result.converged ? "yes" : "NO") << "\n";
        if (!hs_result.converged)
            std::cerr << "Warning: hillslope solver did not converge within "
                      << hs_opts.max_iterations << " iterations. Try a SMALLER "
                         "sor_omega -- the nonlinear solver needs "
                         "under-relaxation (0.8 or below) on steep grids.\n";

        const std::string hs_path =
            pp.make_output_path("_hillslope_on_loaded_dem", fmt_ext(out_fmt));
        std::cout << "Writing: " << hs_path << "\n";
        try { safe_write(hs_result.elevation, hs_path); }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: writing hillslope elevation failed: "
                      << e.what() << "\n";
            return 1;
        }

        if (bf["write_hillshade_png"])
        {
            const std::string png =
                pp.make_output_path("_hillslope_on_loaded_dem_hillshade", ".png");
            std::cout << "Writing: " << png << "\n";
            try {
                write_hillshade_png(loader, hs_result.elevation, png,
                    static_cast<double>(ff["hillshade_azimuth"]),
                    static_cast<double>(ff["hillshade_altitude"]),
                    static_cast<double>(ff["hillshade_z_factor"]));
            }
            catch (const std::exception& e)
            {
                std::cerr << "Warning: hillshade PNG failed: " << e.what() << "\n";
            }
        }

        pp.print_help(help_map, pp.get_write_fname() + "_README",
                      k_status, k_citation);
        pp.print_parameters();
        std::cout << "\nlsdtt-lem: done.\n";
        return run_record.succeed();
    }

    // -------------------------------------------------------------------------
    // Analytical steady-state (optional - exits after writing output)
    // -------------------------------------------------------------------------
    if (bf["run_steady_state"])
    {
        const int  n_cycles  = std::max(1, ifs["steady_state_n_cycles"]);
        const bool use_dinf  = bf["enable_dinf_fluvial_erosion"];
        const bool use_equilibration_cycle = bf["use_landscape_equilibration_cycle"];

        std::cout << "\n--- Analytical steady-state mode ---\n";
        if (n_cycles > 1)
            std::cout << "  Snapping cycles: " << n_cycles << "\n";

        lsdtt::lsdtt_fluvial_steady_state_options ss_opts;
        ss_opts.U                   = ff["uplift_rate"];
        ss_opts.K                   = ff["erodibility"];
        ss_opts.m                   = ff["m_exponent"];
        ss_opts.n                   = ff["n_exponent"];
        ss_opts.relief_mode         = (sf["steady_state_mode"] == "relief");
        ss_opts.target_relief       = ff["target_relief"];
        ss_opts.baselevel_elevation = ff["baselevel_elevation"];
        ss_opts.divide_area_by_dx   = bf["divide_area_by_dx"];
        ss_opts.n_threads           = ifs["n_threads"];
        // (H3) RESERVED HOOK: a per-step K source (e.g. lithology) rewrites
        //      erodibility_base_field here, from the starting surface.
        if (erodibility_field_active)
            ss_opts.erodibility_field = erodibility_base_field;

        // D8 flow options (reused each cycle)
        lsdtt::lsdtt_flowinfo_options fi_opts;
        fi_opts.boundary_conditions = sf["boundary_conditions"];
        fi_opts.build_s_vector      = false;
        fi_opts.n_threads           = ifs["n_threads"];

        // D-inf flow options (reused each cycle)
        lsdtt::lsdtt_flowgraph_options fg_opts;
        fg_opts.method              = lsdtt::lsdtt_flowgraph_method::d_infinity;
        fg_opts.boundary_conditions = sf["boundary_conditions"];
        fg_opts.n_threads           = ifs["n_threads"];

        lsdtt::lsdtt_fluvial_steady_state_result ss_result;
        std::vector<double> area_d;  // updated on each cycle; used by hillslope step

        // Set when the equilibration cycle has already solved the hillslopes,
        // so the one-shot post-step below does not solve them a second time.
        bool eq_hillslope_done = false;

        // The channel set of the delivered equilibration cycle (hysteresis
        // included), kept so the channel mask raster is the set actually used.
        std::vector<std::uint8_t> eq_channel_mask;

        // Working copy of the DEM - updated between cycles.
        lsdtt::lsdtt_raster_cpu cycle_dem = dem;

        if (use_equilibration_cycle)
        {
            std::cout << "  Path           : landscape_equilibration_cycle\n";

            // The equilibration cycle is D8-only. Silently routing D8 when the
            // user asked for D-infinity is the one failure here that could
            // mislead a science result, so refuse the combination outright.
            if (use_dinf)
            {
                std::cerr
                    << "FATAL: enable_dinf_fluvial_erosion: true is not supported "
                       "together with use_landscape_equilibration_cycle: true; "
                       "the equilibration cycle routes D8 only. Set one of "
                       "enable_dinf_fluvial_erosion or "
                       "use_landscape_equilibration_cycle to false.\n";
                return 1;
            }

            const bool steady_state_check_convergence = bf["steady_state_check_convergence"];
            const int steady_state_convergence_patience =
                ifs["steady_state_convergence_patience"];
            const float steady_state_tolerance_dz_m =
                ff["steady_state_tolerance_dz_metres"];
            const float steady_state_tolerance_dz_over_relief =
                ff["steady_state_tolerance_dz_over_relief"];
            const float steady_state_tolerance_receiver_fraction =
                ff["steady_state_tolerance_receiver_fraction"];
            const float divide_gradient_target = ff["divide_gradient_target"];

            if (steady_state_check_convergence &&
                steady_state_convergence_patience < 1)
            {
                std::cerr
                    << "FATAL: invalid steady_state_convergence_patience="
                    << steady_state_convergence_patience
                    << "; must be >= 1 when steady_state_check_convergence=true.\n";
                return 1;
            }

            if (steady_state_tolerance_dz_m < 0.0f)
            {
                std::cerr << "FATAL: invalid steady_state_tolerance_dz_metres="
                          << steady_state_tolerance_dz_m
                          << "; must be >= 0.\n";
                return 1;
            }

            if (steady_state_tolerance_dz_over_relief < 0.0f)
            {
                std::cerr
                    << "FATAL: invalid steady_state_tolerance_dz_over_relief="
                    << steady_state_tolerance_dz_over_relief
                    << "; must be >= 0.\n";
                return 1;
            }

            if (steady_state_tolerance_receiver_fraction < 0.0f ||
                steady_state_tolerance_receiver_fraction > 1.0f)
            {
                std::cerr
                    << "FATAL: invalid steady_state_tolerance_receiver_fraction="
                    << steady_state_tolerance_receiver_fraction
                    << "; must be in [0, 1].\n";
                return 1;
            }

            if (divide_gradient_target < 0.0f)
            {
                std::cerr << "FATAL: invalid divide_gradient_target="
                          << divide_gradient_target
                          << "; must be >= 0.\n";
                return 1;
            }

            lsdtt::lsdtt_equilibration_options eq_opts;
            eq_opts.fluvial = ss_opts;
            eq_opts.use_dinf = use_dinf;
            eq_opts.max_cycles = n_cycles;
            eq_opts.boundary_conditions = sf["boundary_conditions"];
            eq_opts.fill_min_slope = ff["fill_min_slope"];
            eq_opts.n_threads = ifs["n_threads"];
            eq_opts.convergence.check_convergence = steady_state_check_convergence;
            eq_opts.convergence.tolerance_dz_over_relief =
                steady_state_tolerance_dz_over_relief;
            eq_opts.convergence.tolerance_dz_m = steady_state_tolerance_dz_m;
            eq_opts.convergence.tolerance_receiver_fraction =
                steady_state_tolerance_receiver_fraction;
            eq_opts.convergence.divide_gradient_target =
                divide_gradient_target;
            eq_opts.convergence.patience_cycles = steady_state_convergence_patience;
            eq_opts.convergence.divide_opts.divide_merge_search_steps =
                ifs["divide_merge_search_steps"];
            eq_opts.convergence.divide_opts.use_d8_diagonals =
                bf["divide_use_d8_diagonals"];

            // Hillslope solve inside the cycle. Same parameter names as the
            // one-shot path below, so the two stay learnable.
            eq_opts.run_hillslope          = bf["run_hillslope_steady_state"];
            eq_opts.hillslope_model        = sf["hillslope_ss_model"];
            eq_opts.hillslope_every_cycle  = bf["hillslope_every_cycle"];
            eq_opts.channel_threshold_area = ff["incision_threshold_specific_area"];
            eq_opts.channel_hysteresis_factor =
                ff["channel_hysteresis_factor"];
            eq_opts.hillslope.D              = ff["hillslope_diffusivity"];
            eq_opts.hillslope.U              = ff["uplift_rate"];
            eq_opts.hillslope.Sc             = ff["critical_hillslope_slope"];
            eq_opts.hillslope.tolerance      = ff["hillslope_ss_tolerance"];
            eq_opts.hillslope.max_iterations = ifs["hillslope_ss_max_iterations"];
            eq_opts.hillslope.sor_omega      = ff["hillslope_sor_omega"];
            eq_opts.hillslope.nonlinear      = bf["enable_nonlinear_hillslopes"];

            if (eq_opts.run_hillslope && eq_opts.channel_threshold_area <= 0.0)
            {
                std::cerr
                    << "FATAL: run_hillslope_steady_state: true requires "
                       "incision_threshold_specific_area > 0; the channel pixels are the "
                       "Dirichlet set that pins the hillslope solve.\n";
                return 1;
            }

            if (eq_opts.run_hillslope)
            {
                std::cout << "  Hillslope      : " << eq_opts.hillslope_model
                          << " (" << (eq_opts.hillslope_every_cycle
                                        ? "every cycle" : "final cycle only")
                          << ", D=" << eq_opts.hillslope.D
                          << ", channel A>=" << eq_opts.channel_threshold_area
                          << ")\n";
            }

            lsdtt::lsdtt_equilibration_result eq_result;
            try
            {
                eq_result = lsdtt::equilibrate_landscape(dem, eq_opts);
            }
            catch (const std::exception& e)
            {
                std::cerr << "FATAL: landscape equilibration cycle failed: "
                          << e.what() << "\n";
                return 1;
            }

            ss_result = eq_result.final_snap;
            area_d = std::move(eq_result.drainage_area);
            eq_channel_mask = eq_result.is_channel;

            // _steady_state_elevation keeps meaning the fluvial surface, as in
            // the legacy path; the hillslope-solved surface is written under
            // the same name the one-shot path uses.
            if (eq_result.hillslope_ran)
            {
                eq_hillslope_done = true;

                const std::string eq_hs_path = pp.make_output_path(
                    "_hillslope_steady_state_elevation", fmt_ext(out_fmt));
                std::cout << "Writing hillslope steady-state elevation: "
                          << eq_hs_path << "\n";
                try { safe_write(eq_result.elevation, eq_hs_path); }
                catch (const std::exception& e)
                {
                    std::cerr << "FATAL: writing hillslope elevation failed: "
                              << e.what() << "\n";
                    return 1;
                }

                // The delivered surface -- channels AND hillslopes -- gets its own
                // hillshade, as in the one-shot path. The _steady_state_hillshade
                // written below is of the fluvial-only snap.
                if (bf["write_hillshade_png"])
                {
                    const std::string eq_hs_png = pp.make_output_path(
                        "_hillslope_steady_state_hillshade", ".png");
                    std::cout << "Writing hillslope steady-state hillshade PNG: "
                              << eq_hs_png << "\n";
                    try {
                        write_hillshade_png(loader, eq_result.elevation, eq_hs_png,
                            static_cast<double>(ff["hillshade_azimuth"]),
                            static_cast<double>(ff["hillshade_altitude"]),
                            static_cast<double>(ff["hillshade_z_factor"]));
                    }
                    catch (const std::exception& e)
                    {
                        std::cerr << "Warning: hillshade PNG write failed: "
                                  << e.what() << "\n";
                    }
                }
            }

            if (bf["write_divide_step_raster"])
            {
                lsdtt::lsdtt_divide_diagnostic_options divide_opts;
                divide_opts.divide_merge_search_steps = ifs["divide_merge_search_steps"];
                divide_opts.use_d8_diagonals = bf["divide_use_d8_diagonals"];
                divide_opts.n_threads = ifs["n_threads"];

                // Measure the DELIVERED surface, which is the hillslope-solved
                // one when a hillslope solve ran.
                //
                // This raster used to be built from ss_result.elevation, the
                // FLUVIAL-only snap, while the _snap_convergence.csv in the same
                // run reported the delivered surface -- so the two disagreed by
                // orders of magnitude with nothing to say why. Measured on a
                // 400x200 strip: the fluvial surface has a 116.7 m maximum
                // divide step, the delivered surface 3.9 m. Removing the
                // hillslope contribution is exactly what the raster must not do,
                // since the whole point of the hillslope solve is to close those
                // steps.
                const lsdtt::lsdtt_raster_cpu& divide_surface =
                    eq_hillslope_done ? eq_result.elevation : ss_result.elevation;

                lsdtt::lsdtt_raster_cpu divide_step_raster;
                try
                {
                    lsdtt::lsdtt_flowinfo divide_flow(
                        divide_surface.get_data_array(),
                        divide_surface.get_mask_array(),
                        divide_surface.get_meta(), fi_opts);
                    divide_step_raster = lsdtt::make_divide_step_raster(
                        divide_flow, divide_surface, divide_opts);
                }
                catch (const std::exception& e)
                {
                    std::cerr << "FATAL: divide-step raster computation failed: "
                              << e.what() << "\n";
                    return 1;
                }

                const std::string divide_step_path =
                    pp.make_output_path("_divide_step", fmt_ext(out_fmt));
                std::cout << "Writing divide-step raster: " << divide_step_path << "\n";
                try
                {
                    safe_write(divide_step_raster, divide_step_path);
                }
                catch (const std::exception& e)
                {
                    std::cerr << "FATAL: writing divide-step raster failed: "
                              << e.what() << "\n";
                    return 1;
                }
            }

            std::cout << "  Cycles completed: " << eq_result.cycles.size() << "\n";
            std::cout << "  Stop reason    : " << eq_result.stop_reason << "\n";
            if (ff["divide_gradient_target"] > 0.0f && !eq_result.cycles.empty())
            {
                const lsdtt::lsdtt_snap_cycle_record& final_cycle =
                    eq_result.cycles.back();
                const bool target_met =
                    final_cycle.divide.gradient_median <= ff["divide_gradient_target"];
                std::cout << "  Divide grad med: "
                          << final_cycle.divide.gradient_median
                          << " (target <= " << ff["divide_gradient_target"]
                          << ", " << (target_met ? "met" : "not met") << ")\n";
            }

            if (bf["write_snap_convergence_csv"])
            {
                const std::string snap_csv = pp.make_output_path("_snap_convergence", ".csv");
                std::cout << "Writing snap convergence CSV: " << snap_csv << "\n";

                const std::vector<std::string> snap_headers =
                    lsdtt::lsdtt_snap_cycle_record::csv_headers();

                std::vector<std::vector<std::string>> snap_rows;
                snap_rows.reserve(eq_result.cycles.size());
                for (const auto& rec : eq_result.cycles)
                {
                    snap_rows.push_back(rec.csv_row());
                }

                try { loader.write_csv(snap_csv, snap_headers, snap_rows); }
                catch (const std::exception& e)
                {
                    std::cerr << "Warning: snap convergence CSV write failed: "
                              << e.what() << "\n";
                }
            }
        }
        else
        {
            std::cout << "  Path           : legacy_steady_state\n";
            // Rewrite one line in a terminal; one line per cycle in a log.
            const bool rewrite_line = lsdtt::stdout_is_terminal();
            for (int cycle = 1; cycle <= n_cycles; ++cycle)
            {
                if (n_cycles > 1 && rewrite_line)
                    std::cout << "\rSnapping cycle " << cycle << " / " << n_cycles
                              << "  " << std::flush;
                else if (n_cycles > 1)
                    std::cout << "Snapping cycle " << cycle << " / " << n_cycles
                              << "\n" << std::flush;
                else
                    std::cout << "  ";

                // Pit-fill, route and solve (pit-filling is mandatory on every
                // cycle: the previous cycle's surface may have depressions).
                // (H4) RESERVED HOOK: a per-step K source rewrites the solve's
                //      erodibility_field in the callback, from the filled surface.
                try
                {
                    lsdtt::lsdtt_lem_snap_result snapped =
                        lsdtt::snap_lem_surface_to_fluvial_steady_state(
                            cycle_dem, ss_opts, use_dinf, fi_opts, fg_opts,
                            ff["fill_min_slope"], sf["boundary_conditions"], ifs["n_threads"]);
                    area_d    = std::move(snapped.drainage_area);
                    ss_result = std::move(snapped.steady);
                }
                catch (const std::exception& e)
                {
                    std::cerr << "\nFATAL: steady-state cycle " << cycle << " failed: "
                              << e.what() << "\n";
                    return 1;
                }

                if (cycle < n_cycles)
                    cycle_dem = ss_result.elevation;   // feed result into next cycle
            }

            if (n_cycles > 1 && rewrite_line) std::cout << "\n";
        }

        const std::string mode_str = ss_opts.relief_mode ? "relief" : "K";
        const std::string flow_str = use_dinf ? "d_infinity" : "d8";

        std::cout << "\nSteady-state result:\n"
                  << "  mode           : " << mode_str << "\n"
                  << "  flow_algorithm : " << flow_str << "\n"
                  << "  K_used         : " << ss_result.K_used << "\n"
                  << "  computed_relief: " << ss_result.computed_relief << " m\n"
                  << "  max_unit_height: " << ss_result.max_unit_height << "\n";
        if (erodibility_field_active)
        {
            std::cout << "  erodibility_field_scale: " << ss_result.erodibility_field_scale
                      << (ss_opts.relief_mode
                            ? " (relief mode: the K raster was scaled by this to hit the "
                              "target relief)\n"
                            : "\n");
        }
        if (bf["write_erodibility_raster"])
        {
            std::vector<float> applied;
            if (erodibility_field_active)
                lsdtt::scale_lem_erodibility_field(
                    erodibility_base_field, 1.0f, ss_result.erodibility_field_scale, applied);
            else
                applied.assign(ss_result.elevation.get_data().size(), ss_result.K_used);
            lsdtt::lsdtt_raster_cpu k_out(std::move(applied),
                                          std::vector<std::uint8_t>(ss_result.elevation.get_mask()),
                                          ss_result.elevation.get_meta());
            const std::string kp = pp.make_output_path("_steady_state_erodibility", fmt_ext(out_fmt));
            std::cout << "Writing steady-state erodibility: " << kp << "\n";
            try { safe_write(k_out, kp); }
            catch (const std::exception& e)
            {
                std::cerr << "Warning: steady-state erodibility write failed: " << e.what() << "\n";
            }
        }

        const std::string ss_elev_path = pp.make_output_path("_steady_state_elevation", fmt_ext(out_fmt));
        std::cout << "Writing steady-state elevation: " << ss_elev_path << "\n";
        try { 
            safe_write(ss_result.elevation, ss_elev_path);
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: writing steady-state elevation failed: " << e.what() << "\n";
            return 1;
        }

        if (bf["write_hillshade_png"])
        {
            const std::string hs_png = pp.make_output_path( "_steady_state_hillshade", ".png");
            std::cout << "Writing steady-state hillshade PNG: " << hs_png << "\n";
            try {
                write_hillshade_png(loader, ss_result.elevation, hs_png,
                    static_cast<double>(ff["hillshade_azimuth"]),
                    static_cast<double>(ff["hillshade_altitude"]),
                    static_cast<double>(ff["hillshade_z_factor"]));
            }
            catch (const std::exception& e)
            {
                std::cerr << "Warning: hillshade PNG write failed: " << e.what() << "\n";
            }
        }

        if (bf["write_elevation_stats_csv"])
        {
            const std::string ss_csv = pp.make_output_path( "_steady_state_stats", ".csv");
            std::cout << "Writing steady-state stats: " << ss_csv << "\n";
            const std::vector<std::string> ss_headers = {
                "mode", "flow_algorithm", "U", "K_input", "K_used",
                "m", "n", "target_relief", "computed_relief", "max_unit_height"
            };
            const std::vector<std::vector<std::string>> ss_rows = {{
                mode_str, flow_str,
                std::to_string(ss_opts.U),
                std::to_string(ss_opts.K),
                std::to_string(ss_result.K_used),
                std::to_string(ss_opts.m),
                std::to_string(ss_opts.n),
                std::to_string(ss_opts.target_relief),
                std::to_string(ss_result.computed_relief),
                std::to_string(ss_result.max_unit_height)
            }};
            try { loader.write_csv(ss_csv, ss_headers, ss_rows); }
            catch (const std::exception& e)
            {
                std::cerr << "Warning: steady-state stats CSV write failed: "
                          << e.what() << "\n";
            }
        }

        // ---------------------------------------------------------------------
        // Hillslope steady-state (optional post-step)
        // ---------------------------------------------------------------------
        if (bf["run_hillslope_steady_state"] && eq_hillslope_done)
        {
            std::cout << "\n--- Hillslope steady-state ---\n"
                      << "  Solved inside the equilibration cycle; skipping the "
                         "one-shot post-step.\n";
        }
        else if (bf["run_hillslope_steady_state"])
        {
            const float thresh = ff["incision_threshold_specific_area"];
            if (thresh <= 0.0f)
            {
                std::cerr << "Warning: run_hillslope_steady_state requires "
                             "incision_threshold_specific_area > 0. Skipping hillslope solve.\n";
            }
            else
            {
                // Build channel mask from drainage area
                const lsdtt::lsdtt_raster_meta& hs_meta = ss_result.elevation.get_meta();
                const float               dx_hs    = static_cast<float>(hs_meta.cell_size);
                const int64_t             n_hs     = static_cast<int64_t>(hs_meta.n_rows)
                                                     * hs_meta.n_cols;
                const std::vector<uint8_t>& hs_mask = ss_result.elevation.get_mask();

                std::vector<uint8_t> is_channel(static_cast<size_t>(n_hs), 0);
                int64_t n_chan = 0;
                for (int64_t flat = 0; flat < n_hs; ++flat)
                {
                    if (!hs_mask[static_cast<size_t>(flat)]) continue;
                    double A = area_d[static_cast<size_t>(flat)];
                    if (bf["divide_area_by_dx"]) A /= static_cast<double>(dx_hs);
                    if (A >= static_cast<double>(thresh))
                    {
                        is_channel[static_cast<size_t>(flat)] = 1;
                        ++n_chan;
                    }
                }

                std::cout << "\n--- Hillslope steady-state ---\n";
                std::cout << "  Channel pixels (A >= " << thresh << "): " << n_chan
                          << "  Hillslope pixels: " << (n_hs - n_chan) << "\n";

                const std::string hs_solver = sf["hillslope_ss_model"];

                lsdtt::lsdtt_hillslope_steady_state_options hs_opts;
                hs_opts.D                   = ff["hillslope_diffusivity"];
                hs_opts.U                   = ff["uplift_rate"];
                hs_opts.Sc                  = ff["critical_hillslope_slope"];
                hs_opts.boundary_conditions = sf["boundary_conditions"];
                hs_opts.tolerance           = ff["hillslope_ss_tolerance"];
                hs_opts.max_iterations      = ifs["hillslope_ss_max_iterations"];
                hs_opts.sor_omega           = ff["hillslope_sor_omega"];
                hs_opts.n_threads           = ifs["n_threads"];

                // hillslope_ss_model drives the nonlinear flag for the SOR solvers.
                // For cidre, enable_nonlinear_hillslopes controls linear vs nonlinear.
                if (hs_solver == "roering")
                    hs_opts.nonlinear = true;
                else if (hs_solver == "linear")
                    hs_opts.nonlinear = false;
                else  // cidre
                    hs_opts.nonlinear = bf["enable_nonlinear_hillslopes"];

                const std::string hs_mode = hs_opts.nonlinear ? "nonlinear" : "linear";
                std::cout << "  Solver         : " << hs_solver << "\n"
                          << "  Transport mode : " << hs_mode << "\n"
                          << "  D=" << hs_opts.D << "  U=" << hs_opts.U;
                if (hs_opts.nonlinear)
                    std::cout << "  Sc=" << hs_opts.Sc;
                std::cout << "  tol=" << hs_opts.tolerance
                          << "  max_iter=" << hs_opts.max_iterations << "\n";

                lsdtt::lsdtt_hillslope_steady_state_result hs_result;
                if (hs_solver == "cidre")
                    hs_result = lsdtt::compute_cidre_hillslope_steady_state(
                        ss_result.elevation, is_channel, hs_opts);
                else
                {
                    lsdtt::lsdtt_hillslope_solve_report rep;
                    hs_result = lsdtt::compute_hillslope_steady_state_auto(
                        ss_result.elevation, is_channel, hs_opts,
                        bf["hillslope_force_sor"], &rep);
                    std::cout << "  Solver used    : " << rep.solver_used
                              << "  " << rep.detail << "\n";
                    if (!rep.warning.empty())
                        std::cerr << "  NOTE: " << rep.warning << "\n";
                }

                std::cout << "  Iterations: " << hs_result.n_iterations
                          << "  max|Deltaz|: " << hs_result.final_residual
                          << "  converged: " << (hs_result.converged ? "yes" : "NO") << "\n";

                if (!hs_result.converged)
                    std::cerr << "Warning: hillslope solver did not converge within "
                              << hs_opts.max_iterations << " iterations.\n";

                const std::string hs_path = pp.make_output_path("_hillslope_steady_state_elevation", fmt_ext(out_fmt));
                std::cout << "Writing hillslope steady-state elevation: " << hs_path << "\n";
                try { 
                    safe_write(hs_result.elevation, hs_path);
                }
                catch (const std::exception& e)
                {
                    std::cerr << "FATAL: writing hillslope elevation failed: "
                              << e.what() << "\n";
                    return 1;
                }

                if (bf["write_hillshade_png"])
                {
                    const std::string hs_hs_png =
                        pp.make_output_path( "_hillslope_steady_state_hillshade", ".png");
                    std::cout << "Writing hillslope steady-state hillshade PNG: "
                              << hs_hs_png << "\n";
                    try {
                        write_hillshade_png(loader, hs_result.elevation, hs_hs_png,
                            static_cast<double>(ff["hillshade_azimuth"]),
                            static_cast<double>(ff["hillshade_altitude"]),
                            static_cast<double>(ff["hillshade_z_factor"]));
                    }
                    catch (const std::exception& e)
                    {
                        std::cerr << "Warning: hillshade PNG write failed: "
                                  << e.what() << "\n";
                    }
                }

                if (bf["write_elevation_stats_csv"])
                {
                    const std::string hs_csv = pp.make_output_path( "_hillslope_steady_state_stats", ".csv");
                    std::cout << "Writing hillslope stats: " << hs_csv << "\n";
                    const std::vector<std::string> hs_headers = {
                        "transport_mode", "D", "U", "Sc",
                        "incision_threshold_specific_area", "n_channel_pixels",
                        "n_iterations", "final_residual", "converged"
                    };
                    const std::vector<std::vector<std::string>> hs_rows = {{
                        hs_mode,
                        std::to_string(hs_opts.D),
                        std::to_string(hs_opts.U),
                        std::to_string(hs_opts.Sc),
                        std::to_string(thresh),
                        std::to_string(n_chan),
                        std::to_string(hs_result.n_iterations),
                        std::to_string(hs_result.final_residual),
                        hs_result.converged ? "1" : "0"
                    }};
                    try { loader.write_csv(hs_csv, hs_headers, hs_rows); }
                    catch (const std::exception& e)
                    {
                        std::cerr << "Warning: hillslope stats CSV failed: "
                                  << e.what() << "\n";
                    }
                }
            }
        }

        write_channel_mask(ss_result.elevation, "_channel_mask",
                           eq_channel_mask.empty() ? nullptr : &eq_channel_mask);

        pp.print_parameters();
        return run_record.succeed();
    }

    // -------------------------------------------------------------------------
    // Snap the initial surface to the analytical fluvial steady state.
    //
    // A run that has to build its relief from a near-flat start cannot equilibrate
    // sooner than R/U. Snapping first puts the relief in place, so time-stepping
    // only has to adjust hillslopes and divides to the coupled balance.
    // -------------------------------------------------------------------------
    if (!(ff["snap_hillslope_slope_fraction"] >= 0.0f && ff["snap_hillslope_slope_fraction"] < 1.0f))
    {
        std::cerr << "FATAL: snap_hillslope_slope_fraction must be in [0, 1) (got "
                  << ff["snap_hillslope_slope_fraction"] << ").\n";
        return 1;
    }
    if (bf["snap_initial_surface_to_steady_state"])
    {
        const bool fluvial_on =
            opts.enable_d8_fluvial_erosion || opts.enable_dinf_fluvial_erosion;

        // U and K at t = 0: from the forcing history when one is given (D7: K
        // too, so the snap matches the first time step), else the parameters.
        float snap_U = opts.enable_uplift ? ff["uplift_rate"] : 0.0f;
        float snap_K = erodibility_reference;
        if (!sf["forcing_history_fname"].empty())
        {
            try
            {
                const lsdtt::lsdtt_lem_forcing_point f0 = lsdtt::load_lem_forcing_history(
                    pp.add_read_path_if_needed(sf["forcing_history_fname"])).at(0.0f);
                if (opts.enable_uplift) snap_U = f0.uplift_rate;
                if (f0.erodibility > 0.0f) snap_K = f0.erodibility;
            }
            catch (const std::exception&)
            {
                // Reported properly where the forcing history is loaded below.
            }
        }

        std::cout << "\n--- Snap initial surface to fluvial steady state ---\n";
        if (!fluvial_on)
            std::cout << "  Skipped: no fluvial process is enabled, so there is no "
                         "fluvial steady state to snap to.\n";
        else if (!(snap_U > 0.0f))
            std::cout << "  Skipped: uplift rate is not positive, so the steady "
                         "state is flat.\n";
        else
        {
            if (bf["read_initial_dem"])
                std::cout << "  NOTE: this REPLACES the loaded DEM's topography. Set "
                             "snap_initial_surface_to_steady_state: false to evolve "
                             "the loaded surface as given.\n";

            lsdtt::lsdtt_fluvial_steady_state_options snap_opts;
            snap_opts.U                   = snap_U;
            snap_opts.K                   = snap_K;
            // (H2) RESERVED HOOK: a per-step K source (e.g. lithology) rewrites
            //      erodibility_base_field here, from the surface being snapped.
            if (erodibility_field_active)
            {
                try
                {
                    lsdtt::scale_lem_erodibility_field(erodibility_base_field,
                                                       erodibility_reference, snap_K,
                                                       snap_opts.erodibility_field);
                }
                catch (const std::exception& e)
                {
                    std::cerr << "FATAL: snapping the initial surface failed: " << e.what()
                              << "\n";
                    return 1;
                }
            }
            snap_opts.m                   = ff["m_exponent"];
            snap_opts.n                   = ff["n_exponent"];
            snap_opts.relief_mode         = false;
            snap_opts.baselevel_elevation = ff["baselevel_elevation"];
            snap_opts.divide_area_by_dx   = bf["divide_area_by_dx"];
            snap_opts.n_threads           = ifs["n_threads"];

            try
            {
                lsdtt::lsdtt_flowinfo_options snap_fi;
                snap_fi.boundary_conditions = sf["boundary_conditions"];
                snap_fi.build_s_vector      = false;
                snap_fi.n_threads           = ifs["n_threads"];
                lsdtt::lsdtt_flowgraph_options snap_fg;
                snap_fg.method              = lsdtt::lsdtt_flowgraph_method::d_infinity;
                snap_fg.boundary_conditions = sf["boundary_conditions"];
                snap_fg.n_threads           = ifs["n_threads"];
                lsdtt::lsdtt_fluvial_steady_state_result snap =
                    lsdtt::snap_lem_surface_to_fluvial_steady_state(
                        dem, snap_opts, opts.enable_dinf_fluvial_erosion, snap_fi, snap_fg,
                        ff["fill_min_slope"], sf["boundary_conditions"], ifs["n_threads"])
                        .steady;

                dem = std::move(snap.elevation);

                // Hillslopes: rebuilt up from the snapped channels at a fraction of
                // S_c, when channels are boundaries of the hillslope solve.
                const float hs_fraction = ff["snap_hillslope_slope_fraction"];
                if (hs_fraction > 0.0f && opts.enable_hillslope_transport
                    && lsdtt::resolve_hillslope_coupling_regime(
                           opts.coupling_regime, opts.incision_threshold_area,
                           !opts.explicit_channel_mask.empty())
                       == lsdtt::hillslope_coupling_regime::channels_as_boundaries)
                {
                    std::vector<std::uint8_t> seeds = lsdtt::compute_lem_channel_mask(dem, opts);
                    if (seeds.size() != dem.get_data().size()) seeds.assign(dem.get_data().size(), 0u);
                    std::int64_t n_seed_channels = 0;
                    for (std::uint8_t v : seeds) n_seed_channels += v ? 1 : 0;
                    // Fixed boundary cells are base level for the hillslopes too.
                    for (const std::int64_t f : lsdtt::build_boundary_flats(dem, sf["boundary_conditions"]))
                        seeds[static_cast<std::size_t>(f)] = 1u;
                    dem = lsdtt::impose_slope_envelope_from_channels(
                        dem, seeds,
                        static_cast<double>(hs_fraction) * static_cast<double>(ff["critical_hillslope_slope"]),
                        sf["boundary_conditions"]);
                    std::cout << "  Hillslopes     : rebuilt at " << hs_fraction
                              << " x critical_hillslope_slope as the lower envelope of cones on the "
                              << n_seed_channels << " channel cells and the fixed boundary\n";
                }
                std::cout << "  Routing        : "
                          << (opts.enable_dinf_fluvial_erosion ? "d_infinity" : "d8")
                          << "\n  U=" << snap_opts.U << "  K=" << snap_opts.K
                          << "  m=" << snap_opts.m << "  n=" << snap_opts.n
                          << "\n  Snapped relief : " << snap.computed_relief << " m\n";
            }
            catch (const std::exception& e)
            {
                std::cerr << "FATAL: snapping the initial surface failed: "
                          << e.what() << "\n";
                return 1;
            }
        }
    }

    // -------------------------------------------------------------------------
    // Write initial topography
    // -------------------------------------------------------------------------
    {
        const std::string path_init = pp.make_output_path("_initial_topography", fmt_ext(out_fmt));
        std::cout << "Writing initial topography: " << path_init << "\n";
        try { 
            safe_write(dem, path_init); 
        }
        catch (const std::exception& e)
        {
            std::cerr << "Warning: could not write initial topography: " << e.what() << "\n";
        }
    }
    try
    {
        write_intermediate_diagnostics(
            loader, dem, pp.get_write_fname(), "_initial",
            sf["intermediate_hillshade_write_path"],
            sf["intermediate_drainage_area_write_path"],
            bf["write_intermediate_hillshade_png"],
            bf["write_intermediate_log10_dinf_drainage_area_png"],
            bf["write_intermediate_png_sidecars"],
            sf["boundary_conditions"], ifs["n_threads"],
            ff["hillshade_azimuth"], ff["hillshade_altitude"], ff["hillshade_z_factor"]);
    }
    catch (const std::exception& e)
    {
        std::cerr << "Warning: initial diagnostic write failed: " << e.what() << "\n";
    }


    // -------------------------------------------------------------------------
    // Pixels held at fixed elevation through every step: the open-edge boundary
    // pixels, plus - when hold_channel_mask_fixed is set - the explicit channel
    // mask.  Holding the channels fixed freezes the network, so uplift cannot
    // lift it away from the hillslopes that are relaxing toward it.  This is
    // built after the enforce_baselevel calls above, which must only ever snap
    // the domain edges to base level, never the channels.
    // -------------------------------------------------------------------------
    std::vector<std::int64_t> fixed_flats = boundary_flats;
    if (bf["hold_channel_mask_fixed"] && !opts.explicit_channel_mask.empty())
    {
        for (std::size_t i = 0; i < opts.explicit_channel_mask.size(); ++i)
            if (opts.explicit_channel_mask[i])
                fixed_flats.push_back(static_cast<std::int64_t>(i));

        std::sort(fixed_flats.begin(), fixed_flats.end());
        fixed_flats.erase(std::unique(fixed_flats.begin(), fixed_flats.end()),
                          fixed_flats.end());
        std::cout << "Channel mask held at fixed elevation; fixed pixels: "
                  << fixed_flats.size() << "\n";
    }

    lsdtt::lsdtt_hillslope_particle_tracker particle_tracker;
    lsdtt::lsdtt_hillslope_particle_tracker* particle_tracker_ptr = nullptr;
    if (bf["enable_hillslope_particles"])
    {
        try
        {
            if (!sf["hillslope_particle_restart_fname"].empty())
            {
                const std::string restart_path = pp.get_read_path()
                    + sf["hillslope_particle_restart_fname"];
                std::cout << "Loading hillslope particles: " << restart_path << "\n";
                particle_tracker =
                    lsdtt::load_hillslope_particles_csv(restart_path);
            }
            else
            {
                std::vector<std::uint8_t> excluded(dem.get_data().size(), 0u);
                const std::vector<std::uint8_t> channels =
                    lsdtt::compute_lem_channel_mask(dem, opts);
                for (std::size_t i = 0; i < excluded.size(); ++i)
                    excluded[i] = channels[i];
                for (std::int64_t flat : fixed_flats)
                    if (flat >= 0 && static_cast<std::size_t>(flat) < excluded.size())
                        excluded[static_cast<std::size_t>(flat)] = 1u;
                particle_tracker = lsdtt::seed_sparse_hillslope_particles(
                    dem,
                    static_cast<std::size_t>(ifs["hillslope_particle_inverse_density"]),
                    ff["hillslope_particle_mixing_depth"],
                    static_cast<std::uint64_t>(ifs["hillslope_particle_seed"]),
                    excluded);
            }
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: hillslope particle setup failed: " << e.what() << "\n";
            return 1;
        }
        particle_tracker_ptr = &particle_tracker;
        std::cout << "Hillslope particles: " << particle_tracker.size()
                  << " (mixing depth " << particle_tracker.mixing_depth << " m)\n";
    }

    // -------------------------------------------------------------------------
    // Optional time-varying forcing (uplift rate and/or base-level fall as step
    // functions of model time -- e.g. a pulse of incision).  When absent the
    // constant uplift_rate / baselevel_fall_rate parameters are used throughout.
    // -------------------------------------------------------------------------
    lsdtt::lsdtt_lem_forcing_history forcing;
    if (!sf["forcing_history_fname"].empty())
    {
        const std::string forcing_path =
            pp.add_read_path_if_needed(sf["forcing_history_fname"]);
        std::cout << "Loading forcing history: " << forcing_path << "\n";
        try
        {
            forcing = lsdtt::load_lem_forcing_history(forcing_path);
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: could not load forcing history: " << e.what() << "\n";
            return 1;
        }

        if (forcing.empty())
        {
            std::cerr << "FATAL: forcing history " << forcing_path
                      << " has no data rows.\n";
            return 1;
        }

        // A forcing K scales the K raster by K_forcing / erodibility, so the
        // scalar erodibility must be the one the raster is relative to.
        bool forcing_sets_k = false;
        for (const auto& p : forcing.points) forcing_sets_k = forcing_sets_k || p.erodibility > 0.0f;
        if (erodibility_field_active && forcing_sets_k && !pp.parameter_supplied("erodibility"))
        {
            std::cerr << "FATAL: the forcing history sets erodibility, which scales the "
                         "erodibility raster by K_forcing / erodibility; supply erodibility "
                         "(the K the raster's values are relative to) in the parameter file.\n";
            return 1;
        }

        if (uplift_field_active &&
            (!pp.parameter_supplied("uplift_rate") || !(uplift_reference > 0.0f)))
        {
            std::cerr << "FATAL: a forcing history scales the uplift raster by "
                         "U_forcing / uplift_rate; supply uplift_rate > 0 (the rate the raster's "
                         "values are relative to) in the parameter file.\n";
            return 1;
        }

        std::cout << "  " << forcing.points.size() << " forcing intervals:\n";
        for (const auto& p : forcing.points)
        {
            std::cout << "    t >= " << std::setw(12) << p.time_yr << " yr :"
                      << "  U = " << p.uplift_rate << " m/yr"
                      << (uplift_field_active
                            ? " -> x" + std::to_string(p.uplift_rate / uplift_reference) +
                              " on the uplift raster"
                            : std::string())
                      << "   baselevel fall = " << p.baselevel_fall_rate << " m/yr";
            if (p.erodibility > 0.0f)
            {
                std::cout << "   K = " << p.erodibility;
                if (erodibility_field_active)
                    std::cout << " -> x" << p.erodibility / erodibility_reference
                              << " on the erodibility raster";
            }
            if (p.hillslope_diffusivity > 0.0f)
                std::cout << "   D = " << p.hillslope_diffusivity << " m^2/yr";
            std::cout << "\n";
        }
    }

    // -------------------------------------------------------------------------
    // Prepare stats CSV
    // -------------------------------------------------------------------------
    const std::string stats_csv_path = pp.make_output_path( "_model_elevation_stats", ".csv");
    std::vector<std::vector<std::string>> stats_rows;
    std::vector<std::string> stats_headers = {
        "iteration", "time_yr",
        "delta_max_z", "delta_mean_z",
        "max_local_delta_z",
        "mean_erosion_rate", "max_erosion_rate",
        "uplift_rate", "baselevel_fall_rate",
        "erodibility", "hillslope_diffusivity", "channelization_index",
        "fluvial_max_courant_number", "fluvial_fraction_courant_above_one",
        "fluvial_n_substeps"
    };
    if (erodibility_field_active)
        for (const char* h : {"erodibility_field_min", "erodibility_field_mean",
                              "erodibility_field_max"})
            stats_headers.push_back(h);

    if (uplift_field_active)
        for (const char* h : {"uplift_field_min", "uplift_field_mean", "uplift_field_max"})
            stats_headers.push_back(h);

    // std::to_string writes fixed 6-decimal notation, which reduces K = 6.75e-5
    // to "0.000067". Small process parameters get significant figures instead.
    auto sci = [](double v)
    {
        std::ostringstream o;
        o << std::setprecision(7) << v;
        return o.str();
    };

    // Length l in the channelization index CI = K l^(m+n) / (D^n U^(1-n))
    // (Bonetti et al. 2020): the extent between the fixed (outlet) edges, i.e.
    // along the flow direction. N-S outlets -> the row extent; E-W outlets -> the
    // column extent; otherwise the longer side.
    const double ci_length_m = [&]()
    {
        const std::string& bc = sf["boundary_conditions"];
        auto fixed = [&](std::size_t i)
        { return bc.size() > i && (bc[i] == 'o' || bc[i] == 'b'); };
        const lsdtt::lsdtt_raster_meta& cm = dem.get_meta();
        const double ns = static_cast<double>(cm.n_rows) * cm.cell_size;
        const double ew = static_cast<double>(cm.n_cols) * cm.cell_size;
        if (fixed(0) && fixed(2) && !(fixed(1) && fixed(3))) return ns;
        if (fixed(1) && fixed(3) && !(fixed(0) && fixed(2))) return ew;
        return std::max(ns, ew);
    }();

    // -------------------------------------------------------------------------
    // Time loop
    // -------------------------------------------------------------------------
    const int    n_iter          = ifs["number_of_iterations"];
    const int    write_freq      = ifs["frequency_of_output_writing"];
    const bool   steady_state    = bf["stop_at_steady_state"];
    // Not const: the adaptive controller rewrites it between steps.
    float        dt              = opts.timestep;

    // Steady-state detection state
    int   ss_consecutive = 0;
    int   ss_extra_iters = 0;
    bool  ss_phase2      = false;

    std::cout << "\n--- Starting model run ---\n";

    lsdtt::lsdtt_raster_cpu current = dem;
    float total_time = 0.0f;
    int   iter       = 0;

    // Kept so the final erosion-rate raster is the rate of the last step actually run.
    lsdtt::lsdtt_lem_step_stats last_stats{};

    // Held across EVERY timestep, which is the whole point: for a linear hillslope
    // run with a fixed dt the matrix never changes, so the factorisation computed on
    // the first step serves all of them. See lsdtt_hillslope_newton_workspace.
    lsdtt::lsdtt_hillslope_newton_workspace hillslope_ws;
    lsdtt::lsdtt_hillslope_explicit_fv_workspace explicit_fv_ws;

    // Adaptive outer timestep. Constructed regardless so the achieved ratio can be
    // reported even when adaptation is off -- knowing the run sat at 2.7 is useful
    // whether or not anything acted on it.
    lsdtt::lsdtt_lem_timestep_controller_options tc_opts;
    tc_opts.target_ratio = ff["timestep_target_ratio"];
    tc_opts.dt_min_yr    = ff["timestep_min"];
    tc_opts.dt_max_yr    = ff["timestep_max"];
    lsdtt::lsdtt_lem_timestep_controller tstep(static_cast<double>(dt), tc_opts);
    const bool adapt_dt = bf["adaptive_timestep"];

    // Single-precision elevations put a LOWER limit on the timestep. Advisory only:
    // it never changes the run.
    lsdtt::lsdtt_lem_rounding_monitor rounding_monitor;

    lsdtt::lsdtt_lem_convergence_options cv_opts;
    cv_opts.dz_tolerance_m   = ff["steady_state_dz_tolerance"];
    cv_opts.patience_steps   = ifs["steady_state_patience"];
    cv_opts.dz_rate_tolerance_m_per_yr = ff["steady_state_rate_tolerance"];
    cv_opts.min_dt_fraction  = ff["steady_state_min_dt_fraction"];
    cv_opts.stall_window     = ifs["stall_window"];
    cv_opts.stop_on_stall    = bf["stop_on_stall"];
    lsdtt::lsdtt_lem_convergence_monitor cmon(static_cast<double>(dt), cv_opts);
    // Either tolerance switches the early stop on. This used to test only the
    // per-step tolerance, so a run configured with steady_state_rate_tolerance
    // alone (steady_state_dz_tolerance: 0) had its convergence detected by the
    // monitor -- which stall detection keeps running -- and then ignored: it ran
    // on to run_until_time, 2 Myr past steady state on the run that found this.
    const bool watch_steady = (ff["steady_state_dz_tolerance"] > 0.0f) ||
                              (ff["steady_state_rate_tolerance"] > 0.0f);
    bool stop_early = false;

    // When and where convergence was FIRST declared. The end-of-run report used
    // to print the time the run ended, which is not the same thing whenever the
    // run does not stop at convergence.
    double converged_at_time = -1.0;
    int    converged_at_iter = -1;

    auto do_step = [&]()
    {
        try
        {
            // Time-varying forcing: the step from total_time to total_time + dt is
            // driven by the forcing in force at the start of the step.
            if (!forcing.empty())
            {
                const lsdtt::lsdtt_lem_forcing_point f = forcing.at(total_time);
                opts.uplift_rate         = f.uplift_rate;
                opts.baselevel_fall_rate = f.baselevel_fall_rate;
                // Negative = not given in the forcing file: keep the current value.
                if (f.erodibility > 0.0f)
                    opts.erodibility = f.erodibility;
                if (f.hillslope_diffusivity > 0.0f)
                    opts.hillslope_diffusivity = f.hillslope_diffusivity;
            }

            // The field is rescaled only when a forcing history can change it.
            if (uplift_field_active && !forcing.empty())
                lsdtt::scale_lem_uplift_field(uplift_base_field, uplift_reference,
                                              opts.uplift_rate, opts.uplift_field);

            // One representative rate for the diagnostics: the field's mean.
            const float diagnostic_U = uplift_field_active
                ? static_cast<float>(uplift_field_summary().mean_value) : opts.uplift_rate;

            if (rounding_monitor.update(
                    current, opts.enable_uplift ? diagnostic_U : 0.0f,
                    opts.baselevel_fall_rate, dt))
            {
                std::cerr << "\nWARNING: at t = " << total_time << " yr, "
                          << rounding_monitor.diagnosis().warning;
                if (opts.enable_hillslope_transport
                    && opts.hillslope_transport_model == "adi")
                    std::cerr << " The adi hillslope model does its own arithmetic in "
                                 "single precision and can exceed this estimate.";
                if (adapt_dt)
                    std::cerr << " adaptive_timestep is on: timestep_min sets its floor.";
                std::cerr << "\n\n";
            }

            // (H1) RESERVED HOOK: a per-step K source (e.g. lithology) rewrites
            //      erodibility_base_field here, from the current surface.
            if (erodibility_field_active)
                lsdtt::scale_lem_erodibility_field(erodibility_base_field,
                                                   erodibility_reference, opts.erodibility,
                                                   opts.erodibility_field);

            auto [next, stats] = lsdtt::run_lem_step(
                current, opts, fixed_flats, &hillslope_ws, &explicit_fv_ws,
                particle_tracker_ptr);
            current    = std::move(next);
            last_stats = stats;
            total_time += dt;
            ++iter;

            // Feed the achieved change back. The step just taken is KEPT even when
            // it overshot: one oversized step does not create the artefact (it
            // takes many), and rejecting would double the cost of every adjustment.
            {
                const double dz_max = static_cast<double>(stats.max_local_elevation_change);

                // Judge steady state on the p99.9, not the maximum: the maximum is
                // held up indefinitely by a handful of cells and would veto
                // convergence for an otherwise steady landscape.
                const double dz_step =
                    static_cast<double>(stats.p999_local_elevation_change);
                (void)dz_max;

                // Steady-state / stall check BEFORE adapting dt, so the state is
                // judged against the step that was actually taken.
                if (watch_steady || cv_opts.stall_window > 0)
                {
                    const lsdtt::lem_convergence_state st =
                        cmon.update(dz_step, static_cast<double>(dt));
                    if (st == lsdtt::lem_convergence_state::converged &&
                        converged_at_iter < 0)
                    {
                        converged_at_time = static_cast<double>(total_time);
                        converged_at_iter = iter;
                    }
                    if (st == lsdtt::lem_convergence_state::converged && watch_steady)
                        stop_early = true;
                    else if (st == lsdtt::lem_convergence_state::stalled &&
                             cv_opts.stop_on_stall)
                        stop_early = true;
                }

                // The TIMESTEP controller keeps using the maximum: an oversized
                // step is a safety question, and the worst cell is the right thing
                // to be safe about.
                const double dt_next = tstep.update(dz_max, current);
                if (adapt_dt)
                {
                    dt = static_cast<float>(dt_next);
                    opts.timestep = dt;
                }
            }

            // Store stats, including the forcing actually applied this step
            stats_rows.push_back({
                std::to_string(iter),
                std::to_string(total_time),
                std::to_string(stats.delta_max_elevation),
                std::to_string(stats.delta_mean_elevation),
                std::to_string(stats.max_local_elevation_change),
                std::to_string(stats.mean_erosion_rate),
                std::to_string(stats.max_erosion_rate),
                std::to_string(opts.uplift_rate),
                std::to_string(opts.baselevel_fall_rate),
                sci(opts.erodibility),
                sci(opts.hillslope_diffusivity),
                sci(lsdtt::channelization_index(
                    static_cast<double>(opts.erodibility),
                    static_cast<double>(opts.hillslope_diffusivity),
                    static_cast<double>(diagnostic_U), ci_length_m,
                    static_cast<double>(opts.m_exponent),
                    static_cast<double>(opts.n_exponent))),
                sci(stats.fluvial_max_courant_number),
                sci(stats.fluvial_incising_cells > 0
                        ? static_cast<double>(stats.fluvial_courant_above_one)
                              / static_cast<double>(stats.fluvial_incising_cells)
                        : 0.0),
                std::to_string(stats.fluvial_n_substeps)
            });
            if (erodibility_field_active)
            {
                const lsdtt::lsdtt_lem_erodibility_summary ks =
                    lsdtt::summarise_lem_erodibility_field(opts.erodibility_field,
                                                           current.get_mask());
                stats_rows.back().push_back(sci(ks.min_value));
                stats_rows.back().push_back(sci(ks.mean_value));
                stats_rows.back().push_back(sci(ks.max_value));
            }

            if (uplift_field_active)
            {
                const lsdtt::lsdtt_lem_erodibility_summary us = uplift_field_summary();
                stats_rows.back().push_back(sci(us.min_value));
                stats_rows.back().push_back(sci(us.mean_value));
                stats_rows.back().push_back(sci(us.max_value));
            }

            // Progress reporting every 10 steps
            if (iter % 10 == 0 || iter <= 5)
            {
                std::cout << "  iter=" << std::setw(6) << iter
                          << "  t=" << std::setw(10) << total_time << " yr"
                          << "  mean_erosion=" << std::scientific << std::setprecision(3)
                          << stats.mean_erosion_rate << " m/yr"
                          << "  delta_max_z=" << stats.delta_max_elevation << "\n"
                          << std::defaultfloat;
            }

              // Intermediate rasters: the animation frame for this iteration --
              // elevation, plus the erosion rate and channel network that show a
              // pulse of incision working its way up the network.
            if (write_freq > 0 && iter % write_freq == 0)
            {
                const std::string frame = "_model_iteration_" + std::to_string(iter);
                const std::string p = pp.make_output_path(frame, fmt_ext(out_fmt));
                try {
                    safe_write(current, p);
                }
                catch (const std::exception& e)
                {
                    std::cerr << "Warning: intermediate write failed: " << e.what() << "\n";
                }

                write_erosion_rate(stats.erosion_rate, current, frame + "_erosion_rate");
                write_channel_mask(current, frame + "_channel_mask");
                write_erodibility(current, frame + "_erodibility");

                if (bf["write_intermediate_hillshade_png"])
                {
                    const std::string path = diagnostic_path(
                        sf["intermediate_hillshade_write_path"],
                        pp.get_write_fname(), frame, "_hillshade");
                    try
                    {
                        write_hillshade_png(
                            loader, current, path,
                            ff["hillshade_azimuth"],
                            ff["hillshade_altitude"],
                            ff["hillshade_z_factor"]);
                        if (!bf["write_intermediate_png_sidecars"])
                            remove_png_sidecars(path);
                    }
                    catch (const std::exception& e)
                    {
                        std::cerr << "Warning: intermediate hillshade write failed: "
                                  << e.what() << "\n";
                    }
                }

                if (bf["write_intermediate_log10_dinf_drainage_area_png"])
                {
                    const std::string path = diagnostic_path(
                        sf["intermediate_drainage_area_write_path"],
                        pp.get_write_fname(), frame,
                        "_log10_dinf_drainage_area");
                    try
                    {
                        lsdtt::lsdtt_flowgraph_options fg_opts;
                        fg_opts.method = lsdtt::lsdtt_flowgraph_method::d_infinity;
                        fg_opts.boundary_conditions = sf["boundary_conditions"];
                        fg_opts.n_threads = ifs["n_threads"];
                        lsdtt::lsdtt_flowgraph_cpu flowgraph(
                            current.get_data_array(), current.get_mask_array(),
                            current.get_meta(), fg_opts);
                        lsdtt::lsdtt_raster_result area = flowgraph.accumulate_raster();
                        float max_log_area = -std::numeric_limits<float>::infinity();
                        for (std::size_t i = 0; i < area.data.size(); ++i)
                        {
                            if (area.mask[i] != 0 && area.data[i] > 0.0f)
                                max_log_area = std::max(
                                    max_log_area, std::log10(area.data[i]));
                        }
                        for (std::size_t i = 0; i < area.data.size(); ++i)
                        {
                            if (area.mask[i] == 0 || area.data[i] <= 0.0f)
                                area.data[i] = area.meta.no_data_value;
                            else
                                area.data[i] = max_log_area - std::log10(area.data[i]);
                        }
                        loader.write_full(
                            area.data, area.meta, path,
                            lsdtt::raster_output_format::png);
                        if (!bf["write_intermediate_png_sidecars"])
                            remove_png_sidecars(path);
                    }
                    catch (const std::exception& e)
                    {
                        std::cerr << "Warning: intermediate D-infinity area write failed: "
                                  << e.what() << "\n";
                    }
                }
            }

            return stats;
        }
        catch (const std::exception& e)
        {
            std::cerr << "\n[do_step] std::exception at iter=" << iter
                      << " t=" << total_time << "\n"
                      << "  what(): " << e.what() << "\n";
            std::cerr.flush();
            throw;  // reported once more, as FATAL, by the time-loop handler below
        }
        catch (...)
        {
            std::cerr << "\n[do_step] unknown exception at iter=" << iter
                      << " t=" << total_time << "\n";
            std::cerr.flush();
            throw;
        }
    };

    // A failure inside a step (a bad per-step K, a solver error) ends the run
    // with a FATAL message and exit code 1; final outputs are not written.
    try
    {
    if (steady_state)
    {
        std::cout << "(Steady-state stopping criterion active)\n";
        for (;;)
        {
            auto stats = do_step();

            if (!ss_phase2)
            {
                // Phase 1: detect steady state
                // Read the uplift rate back from opts, not a value cached before the
                // loop: under a forcing history it changes from step to step.
                // With a field, the landscape's mean erosion balances its mean uplift.
                const float U   = uplift_field_active
                    ? static_cast<float>(uplift_field_summary().mean_value) : opts.uplift_rate;
                const float tol = 0.01f * U;
                if (std::abs(stats.mean_erosion_rate - U) < tol)
                    ++ss_consecutive;
                else
                    ss_consecutive = 0;

                if (ss_consecutive >= 100)
                {
                    ss_extra_iters = 20 * iter;
                    ss_phase2      = true;
                    std::cout << "  Steady state detected at iter=" << iter
                              << ". Running " << ss_extra_iters
                              << " more steps.\n";
                }
            }
            else
            {
                // Phase 2: run extra steps
                --ss_extra_iters;
                if (ss_extra_iters <= 0)
                {
                    std::cout << "  Phase-2 steps complete at iter=" << iter << ".\n";
                    break;
                }
            }
        }
    }
    else if (ff["run_until_time"] > 0.0f)
    {
        // Time-bounded: the only correct form when dt adapts, because a fixed
        // iteration count would end each run of a sweep at a different model time.
        // number_of_iterations becomes a safety cap so a collapsing dt cannot spin
        // forever.
        const float  t_end   = ff["run_until_time"];
        const int    cap     = std::max(n_iter, 1000000);
        int          guard   = 0;
        while (total_time < t_end && guard < cap && !stop_early)
        {
            do_step();
            ++guard;
        }
        // Stopping short of t_end is only a problem when it was the CAP that
        // stopped the run; an early stop at steady state is the intended outcome.
        if (total_time < t_end && !stop_early)
            std::cerr << "\nWARNING: hit the iteration cap (" << cap
                      << ") at t = " << total_time << " yr, short of the requested "
                      << t_end << " yr. The timestep has collapsed; check the "
                         "[timestep] line.\n";
    }
    else
    {
        for (int i = 0; i < n_iter && !stop_early; ++i)
            do_step();
    }
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: time step failed at iter=" << iter << " t=" << total_time
                  << ": " << e.what() << "\n";
        return 1;
    }
    catch (...)
    {
        std::cerr << "FATAL: time step failed at iter=" << iter << " t=" << total_time
                  << "\n";
        return 1;
    }

    // -------------------------------------------------------------------------
    // Write final topography
    // -------------------------------------------------------------------------
    {
        const std::string path_final = pp.make_output_path("_modelled_topography", fmt_ext(out_fmt));
        std::cout << "\nWriting final topography: " << path_final << "\n";
        try { 
            safe_write(current, path_final); 
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: writing final topography failed: " << e.what() << "\n";
            return 1;
        }
    }
    write_erodibility(current, "_erodibility");
    try
    {
        write_intermediate_diagnostics(
            loader, current, pp.get_write_fname(), "_modelled",
            sf["intermediate_hillshade_write_path"],
            sf["intermediate_drainage_area_write_path"],
            bf["write_intermediate_hillshade_png"],
            bf["write_intermediate_log10_dinf_drainage_area_png"],
            bf["write_intermediate_png_sidecars"],
            sf["boundary_conditions"], ifs["n_threads"],
            ff["hillshade_azimuth"], ff["hillshade_altitude"], ff["hillshade_z_factor"]);
    }
    catch (const std::exception& e)
    {
        std::cerr << "Warning: final diagnostic write failed: " << e.what() << "\n";
    }

    write_erosion_rate(last_stats.erosion_rate, current, "_erosion_rate");
    write_channel_mask(current, "_channel_mask");

    if (particle_tracker_ptr)
    {
        const std::string particle_path =
            pp.make_output_path("_hillslope_particles", ".csv");
        std::cout << "Writing hillslope particles: " << particle_path << "\n";
        try { lsdtt::write_hillslope_particles_csv(particle_path, particle_tracker); }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: writing hillslope particles failed: "
                      << e.what() << "\n";
            return 1;
        }
    }

    // -------------------------------------------------------------------------
    // Write stats CSV
    // -------------------------------------------------------------------------
    if (bf["write_elevation_stats_csv"])
    {
        std::cout << "Writing elevation stats: " << stats_csv_path << "\n";
        try
        {
            loader.write_csv(stats_csv_path, stats_headers, stats_rows);
        }
        catch (const std::exception& e)
        {
            std::cerr << "Warning: stats CSV write failed: " << e.what() << "\n";
        }
    }

    if (cmon.n_steps() > 0 && !cmon.message().empty())
    {
        if (cmon.state() == lsdtt::lem_convergence_state::converged)
        {
            std::cout << "\n[steady state] " << cmon.message() << ", first reached at t = "
                      << converged_at_time << " yr (step " << converged_at_iter << ")";
            if (converged_at_iter >= 0 && converged_at_iter != iter)
                std::cout << "; the run continued to t = " << total_time
                          << " yr (" << iter << " steps)";
            std::cout << "\n";
        }
        else
            std::cerr << "\n[NOT CONVERGED] " << cmon.message()
                      << ". p99.9|dz| = " << cmon.last_dz() << " m at t = "
                      << total_time << " yr.\n";
    }

    if (tstep.last_ratio() > 0.0)
    {
        std::cout << "\n[timestep] final ratio " << tstep.last_ratio()
                  << " (target " << tc_opts.target_ratio << ")";
        if (adapt_dt)
            std::cout << ", dt " << tstep.dt() << " yr after "
                      << tstep.n_shrinks() << " shrinks / "
                      << tstep.n_grows() << " grows";
        std::cout << "\n";
        if (!adapt_dt && tstep.last_ratio() > tc_opts.target_ratio)
            std::cerr << "WARNING: the timestep ratio exceeded its target during "
                         "the run; grid-scale artefacts are likely. Reduce "
                         "timestep or set adaptive_timestep.\n";
    }

    if (hillslope_ws.n_solves() > 0)
        std::cout << "\n[hillslope cache] " << hillslope_ws.n_pattern_analyses()
                  << " pattern analyses, " << hillslope_ws.n_factorisations()
                  << " factorisations, " << hillslope_ws.n_solves() << " solves\n";

    std::cout << "\nModel run complete. "
              << iter << " iterations, "
              << total_time << " yr total.\n";

    pp.print_help(help_map, pp.get_write_fname() + "_README",
                  k_status, k_citation);
    pp.print_parameters();
    return run_record.succeed();
}
