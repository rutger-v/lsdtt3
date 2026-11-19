// lsdtt-medial-axis.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// lsdtt-medial-axis
//
// Pipeline:
//   1. Polynomial surface fit (to get surface normals)
//   2. Shrinking-ball Medial Axis Transform (using the surface normals)
//   3. Ridge points (projecting the MAT ball centers onto the topographic surface)
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../src/core/lsdtt_common_parameters.hpp"
#include "../src/core/lsdtt_data_loader.hpp"
#include "../src/core/lsdtt_param_parser.hpp"
#include "../src/core/lsdtt_raster_meta.hpp"
#include "../src/core/lsdtt_run_record.hpp"
#include "../src/cpu/lsdtt_medial_axis_cpu.hpp"
#include "../src/cpu/lsdtt_raster_cpu.hpp"
#include "../src/cpu/lsdtt_raster_surface_metrics_cpu.hpp"
#include "../src/utils/lsdtt_raster_geometry.hpp"

static const std::string k_status = "experimental";
static const std::string k_citation = lsdtt::lsdtt3_citation_url();
static const std::string k_tool_name = "lsdtt-medial-axis";

namespace
{

lsdtt::lsdtt_raster_cpu make_upward_normal_component_raster(
    const lsdtt::lsdtt_raster_cpu& dzdx,
    const lsdtt::lsdtt_raster_cpu& dzdy,
    int component)
{
    const std::size_t n = dzdx.get_data().size();
    const double output_nodata = dzdx.get_meta().no_data_value;
    std::vector<float> values(n, static_cast<float>(output_nodata));
    std::vector<std::uint8_t> mask(n, 0u);
    const auto& px = dzdx.get_data();
    const auto& qy = dzdy.get_data();
    const auto& mx = dzdx.get_mask();
    const auto& my = dzdy.get_mask();

    for (std::size_t i = 0; i < n; ++i)
    {
        if (mx[i] == 0u || my[i] == 0u ||
            dzdx.get_meta().is_nodata(px[i]) ||
            dzdy.get_meta().is_nodata(qy[i]) ||
            !std::isfinite(px[i]) || !std::isfinite(qy[i]))
            continue;

        const double length = std::sqrt(
            static_cast<double>(px[i]) * px[i] +
            static_cast<double>(qy[i]) * qy[i] + 1.0);
        const double value = component == 0 ? -px[i] / length
            : (component == 1 ? -qy[i] / length : 1.0 / length);
        values[i] = static_cast<float>(value);
        mask[i] = 1u;
    }

    lsdtt::lsdtt_raster_meta meta = dzdx.get_meta();
    lsdtt::lsdtt_raster_cpu result;
    result.set_from_vectors(std::move(values), std::move(mask), meta);
    return result;
}

} // namespace

// -----------------------------------------------------------------------------
// print_banner
// -----------------------------------------------------------------------------
static void print_banner()
{
    std::cout
        << "=========================================================\n"
        << "|| Welcome to lsdtt-medial-axis                        ||\n"
        << "|| Hillshade, slope, curvature, roughness, and         ||\n"
        << "|| surface-shape classification from a DEM             ||\n"
        << "|| Part of lsdtt3 by Simon M. Mudd                     ||\n"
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


// =============================================================================
// main
// =============================================================================
int main(int argc, char* argv[])
{
    if (!lsdtt::lsdtt_param_parser::help_json_requested(argc, argv))
        print_banner();

    const lsdtt::lsdtt_cli_args cli_args =
        lsdtt::lsdtt_param_parser::parse_args_deferred(
            argc, argv, k_tool_name, k_status, k_citation);


    // -------------------------------------------------------------------------
    // Parameter file
    // -------------------------------------------------------------------------
    
    // -------------------------------------------------------------------------
    // Parameter declarations
    //
    // Each parameter has its default and its help entry declared on consecutive
    // lines so the full contract for each parameter is visible in one place.
    // Parameters are grouped by the analysis step that uses them.
    // None are const - cross-parameter logic below may adjust values.
    //
    // help_map entry format: { type, default, short_desc, long_desc }
    // -------------------------------------------------------------------------

    std::map<std::string, bool> bool_default_map;
    std::map<std::string, float> float_default_map;
    std::map<std::string, int> int_default_map;
    std::map<std::string, std::string> string_default_map;
    lsdtt::lsdtt_help_registry help_map;

    // --- Threading ---
    int_default_map["n_threads"] = 0;
    help_map["n_threads"] = {"int", "0",
        "Number of OpenMP threads.",
        "0 uses the runtime default; a positive number is used verbatim. "
        "Applies to direct polyfit and polyfit metric calculations.",
        "Runtime configuration", "io", ""};
    
    // --- Output format ---
    string_default_map["write_output_format"] = "cog";
    help_map["write_output_format"] = {"string","cog",
        "Output raster format.",
        "Allowed values: cog, gtiff, same_as_input, png. "
        "cog: Cloud Optimised GeoTIFF (default). "
        "gtiff: plain compressed GeoTIFF. "
        "same_as_input: match the input raster format. "
        "png: 8-bit scaled image with a worldfile and PAM sidecar for "
        "georeferencing - for quick visualisation only, not for analysis "
        "reuse. Output files take the extension of the chosen format.",
        "Output format", "io", ""};
    
    string_default_map["write_vector_format"] = "flatgeobuf";
    help_map["write_vector_format"] = {"string", "flatgeobuf",
        "Vector output format: flatgeobuf or gpkg.",
        "Governs MAT-center and projected ridge-point layers.",
        "Output format", "io", ""};

    // --- Polynomial surface fit ---
    float_default_map["polyfit_lambda_metres"] = 70.0f;
    help_map["polyfit_lambda_metres"] = {"float", "70.0",
        "Characteristic lengthscale of the quadratic polynomial fit, in metres.",
        "This is a half-wavelength, not a radius. It sets the scale of the "
        "fitted gradient used to derive normals and must be at least one DEM "
        "cell in size.",
        "Polynomial surface fit", "param", ""};

    // --- Upward unit surface normal ---
    bool_default_map["write_normal_x_raster"] = false;
    help_map["write_normal_x_raster"] = {"bool", "false",
        "Write the eastward component of the upward unit surface normal.",
        "Output: <write_fname>_normal_x<ext>. Derived from the polynomial"
        "surface fit.",
        "Upward unit surface normal", "switch", "write_output_format"};

    bool_default_map["write_normal_y_raster"] = false;
    help_map["write_normal_y_raster"] = {"bool", "false",
        "Write the northward component of the upward unit surface normal.",
        "Output: <write_fname>_normal_y<ext>. Derived from the polynomial"
        "surface fit.",
        "Upward unit surface normal", "switch", "write_output_format"};

    bool_default_map["write_normal_z_raster"] = false;
    help_map["write_normal_z_raster"] = {"bool", "false",
        "Write the vertical component of the upward unit surface normal.",
        "Output: <write_fname>_normal_z<ext>. Derived from the polynomial"
        "surface fit.",
        "Upward unit surface normal", "switch", "write_output_format"};

    // --- Shrinking ball algorithm ---
    float_default_map["initial_radius_metres"] = 1500.0f;
    help_map["initial_radius_metres"] = {"float", "1500.0",
        "Initial shrinking-ball radius, in metres.",
        "The algorithm iteratively reduces this starting radius at each valid "
        "surface cell. Centers are initialized and constrained below the "
        "surface, opposite the upward normal. A cell is omitted when no radius "
        "smaller than this initial value is accepted.",
        "Shrinking ball algorithm", "param", ""};

    float_default_map["detect_planar_degrees"] = 10.0f;
    help_map["detect_planar_degrees"] = {"float", "10.0",
        "Planarity rejection angle, in degrees.",
        "On the first shrinking iteration, reject a ball if the angle between "
        "the two center-to-surface vectors is below this threshold. Set to 0 "
        "to disable this check. See Peters and Ledoux (2016), "
        "https://doi.org/10.1016/j.cageo.2016.02.019.",
        "Shrinking ball algorithm", "param", ""};

    float_default_map["denoise_degrees"] = 8.0f;
    help_map["denoise_degrees"] = {"float", "8.0",
        "Denoising angle, in degrees.",
        "After the first iteration, a smaller angle can stop shrinking and "
        "retain the prior ball. Set to 0 to disable this check. See Peters and Ledoux (2016), "
        "https://doi.org/10.1016/j.cageo.2016.02.019.",
        "Shrinking ball algorithm", "param", ""};

    float_default_map["radius_convergence_metres"] = 0.005f;
    help_map["radius_convergence_metres"] = {"float", "0.005",
        "Radius-change convergence tolerance, in metres.",
        "The shrinking iteration for a given point stops when successive radii "
        "differ by less than this tolerance, or when max_iterations is reached.",
        "Shrinking ball algorithm", "param", ""};

    int_default_map["max_iterations"] = 30;
    help_map["max_iterations"] = {"int", "30",
        "Maximum shrinking iterations per surface cell.",
        "The iteration also stops when the radius converges. This is a safety "
        "limit against a non-convergent sequence.",
        "Shrinking ball algorithm", "param", ""};

    bool_default_map["write_medial_axis_points"] = false;
    help_map["write_medial_axis_points"] = {"bool", "true",
        "Write the interior medial-axis center-point layer.",
        "The layer includes center x, y, z and radius_metres attributes.",
        "Shrinking ball algorithm", "switch", "write_vector_format"};

    // --- Ridge points ---
    bool_default_map["write_ridge_points"] = false;
    help_map["write_ridge_points"] = {"bool", "false",
        "Write projected interior ridge points, one feature per selected DEM cell.",
        "Each feature has z, radius_largest, radii (comma-separated), and count "
        "attributes. Radii are from all MAT centers projected to that cell. "
        "See and cite Lindenbergh et al. (2025, "
        "https://doi.org/10.5445/IR/1000179777) and Hulskamp et al. (2026, "
        "https://doi.org/10.1029/2026JF009232) for projecting MAT centers "
        "onto the topographic surface.",
        "Ridge points", "switch", "write_vector_format"};

    bool_default_map["write_ridge_count_raster"] = false;
    help_map["write_ridge_count_raster"] = {"bool", "false",
        "Write a raster of MAT-center hit counts at projected ridge cells.",
        "Cells with no projected ridge points are NoData. Output suffix: "
        "_ridge_count.",
        "Ridge points", "switch", "write_output_format"};

    bool_default_map["write_ridge_radius_largest_raster"] = false;
    help_map["write_ridge_radius_largest_raster"] = {"bool", "false",
        "Write a raster of the largest contributing MAT radius at each ridge cell.",
        "Cells with no projected ridge points are NoData. Output suffix: "
        "_ridge_radius_largest.",
        "Ridge points", "switch", "write_output_format"};

    if (cli_args.help_requested)
    {
        lsdtt::lsdtt_param_parser::print_terminal_help(
            k_tool_name, k_status, k_citation, help_map, cli_args);
        return 0;
    }

    // -------------------------------------------------------------------------
    // Parse - fills maps from the parameter file, falling back to defaults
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

    pp.parse_all_parameters(
        float_default_map,
        int_default_map,
        bool_default_map,
        string_default_map
    );

    std::map<std::string, bool>        bf  = pp.get_bool_parameters();
    std::map<std::string, float>       ff  = pp.get_float_parameters();
    std::map<std::string, int>         ii  = pp.get_int_parameters();
    std::map<std::string, std::string> sf  = pp.get_string_parameters();

    // ---------------------------------------------------------------------
    // Cross-parameter validation and derived settings
    // ---------------------------------------------------------------------

    // Normal writing
    const bool write_any_normal =
        bf.at("write_normal_x_raster") ||
        bf.at("write_normal_y_raster") ||
        bf.at("write_normal_z_raster");
    const std::vector<lsdtt::polyfit_metric> requested_metrics = {
        lsdtt::polyfit_metric::dzdx, lsdtt::polyfit_metric::dzdy};

    // Some parameter checks   
    const double polyfit_lambda = ff.at("polyfit_lambda_metres");
    const double initial_radius = ff.at("initial_radius_metres");
    const double convergence_tolerance =
        ff.at("radius_convergence_metres");
    const double planar_angle = ff.at("detect_planar_degrees");
    const double denoise_angle = ff.at("denoise_degrees");
    if (!(polyfit_lambda > 0.0) || !std::isfinite(polyfit_lambda))
        throw std::invalid_argument(
            "polyfit_lambda_metres must be positive and finite");
    if (!(initial_radius > 0.0) || !std::isfinite(initial_radius))
        throw std::invalid_argument(
            "initial_radius_metres must be positive and finite");
    if (!(convergence_tolerance > 0.0) ||
        !std::isfinite(convergence_tolerance))
        throw std::invalid_argument(
            "radius_convergence_metres must be positive and finite");
    if (!std::isfinite(planar_angle) || planar_angle < 0.0 ||
        planar_angle >= 180.0)
        throw std::invalid_argument(
            "detect_planar_degrees must be finite and in [0, 180)");
    if (!std::isfinite(denoise_angle) || denoise_angle < 0.0 ||
        denoise_angle >= 180.0)
        throw std::invalid_argument(
            "denoise_degrees must be finite and in [0, 180)");
    if (ii.at("max_iterations") < 0)
        throw std::invalid_argument("max_iterations must be non-negative");

    // Boolean switches
    const bool write_points = bf.at("write_medial_axis_points");
    const bool write_ridges = bf.at("write_ridge_points");
    const bool write_ridge_count_raster =
        bf.at("write_ridge_count_raster");
    const bool write_ridge_radius_raster =
        bf.at("write_ridge_radius_largest_raster");
    const bool write_any_ridge_output = write_ridges ||
        write_ridge_count_raster || write_ridge_radius_raster;

    // Ouput formats
    const lsdtt::raster_output_format raster_format =
        lsdtt::resolve_raster_output_format(sf.at("write_output_format"));

    const lsdtt::vector_output_format vector_format =
        (write_points || write_ridges)
        ? lsdtt::resolve_vector_output_format(sf.at("write_vector_format"))
        : lsdtt::vector_output_format::flatgeobuf;

    if (pp.get_write_fname().empty())
        throw std::invalid_argument("write_fname must not be empty");
    const std::filesystem::path output_directory(pp.get_write_path());
    if (!std::filesystem::exists(output_directory) ||
        !std::filesystem::is_directory(output_directory))
        throw std::invalid_argument(
            "write_path must name an existing directory: " +
            output_directory.string());
    lsdtt::lsdtt_run_record::add_provenance(
        "medial_axis_points_written", write_points ? "true" : "false");
    lsdtt::lsdtt_run_record::add_provenance(
        "ridge_points_written", write_ridges ? "true" : "false");
    lsdtt::lsdtt_run_record::add_provenance(
        "ridge_count_raster_written",
        write_ridge_count_raster ? "true" : "false");
    lsdtt::lsdtt_run_record::add_provenance(
        "ridge_radius_largest_raster_written",
        write_ridge_radius_raster ? "true" : "false");

    // Define the medial axis options
    lsdtt::medial_axis_options options;
    options.initial_radius_metres = ff.at("initial_radius_metres");
    options.detect_planar_degrees = ff.at("detect_planar_degrees");
    options.denoise_degrees = ff.at("denoise_degrees");
    options.radius_convergence_metres = ff.at("radius_convergence_metres");
    options.max_iterations = ii.at("max_iterations");
    const int n_threads = ii.at("n_threads");

    // -------------------------------------------------------------------------
    // Open DEM
    // -------------------------------------------------------------------------
    const std::string input_path = pp.get_full_read_path();
    std::cout << "\nOpening DEM: " << input_path << "\n";

    lsdtt::lsdtt_data_loader loader;
    try
    {
        loader.open_raster(input_path);
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error opening DEM: " << e.what() << "\n";
        return 1;
    }

    loader.print_raster_info();

    try
    {
        loader.get_meta().check_projected_metres();
    }
    catch (const std::exception& e)
    {
        std::cerr << "\nFATAL: " << e.what() << "\n";
        return 1;
    }

    // -------------------------------------------------------------------------
    // Load into CPU raster
    // -------------------------------------------------------------------------
    lsdtt::lsdtt_raster_cpu dem(loader);

    // ---------------------------------------------------------------------
    // Step 1 - Polynomial surface fit and compute gradients and normals 
    // ---------------------------------------------------------------------
    std::cout << "\n--- Polynomial surface fit ---\n";
    std::cout << "Lambda (lengthscale): " << ff["polyfit_lambda_metres"] << " m\n";
    const lsdtt::poly_fit_coeffs coefficients = lsdtt::direct_polyfit(
        dem, ff.at("polyfit_lambda_metres"), n_threads);

    lsdtt::polyfit_metric_request metric_request;
    metric_request.metrics = requested_metrics;
    metric_request.n_threads = n_threads;
    metric_request.z_factor = 1.0;
    const lsdtt::polyfit_metric_result gradients =
        lsdtt::compute_polyfit_metrics(coefficients, metric_request);

    lsdtt::lsdtt_data_loader raster_writer;
    const auto write_raster = [&](const lsdtt::lsdtt_raster_cpu& raster,
                                    const std::string& suffix)
    {
        const std::string path = pp.make_output_path(
            suffix, lsdtt::output_extension(raster_format,
                                            pp.get_read_ext()));
        raster_writer.write_full(raster.get_data(), raster.get_meta(),
                                    path, raster_format);
        lsdtt::lsdtt_run_record::add_output(path);
        std::cout << "Wrote raster: " << path << "\n";
    };

    if (write_any_normal)
    {
        const auto& dzdx = gradients.at(lsdtt::polyfit_metric::dzdx);
        const auto& dzdy = gradients.at(lsdtt::polyfit_metric::dzdy);
        if (bf.at("write_normal_x_raster"))
            write_raster(make_upward_normal_component_raster(dzdx, dzdy, 0),
                            "_normal_x");
        if (bf.at("write_normal_y_raster"))
            write_raster(make_upward_normal_component_raster(dzdx, dzdy, 1),
                            "_normal_y");
        if (bf.at("write_normal_z_raster"))
            write_raster(make_upward_normal_component_raster(dzdx, dzdy, 2),
                            "_normal_z");
    }

    // ---------------------------------------------------------------------
    // Step 2 - Compute the shrinking ball Medial Axis Transform
    // ---------------------------------------------------------------------
    std::cout << "\n--- Computing shrinking ball Medial Axis Transform ---\n";
    std::cout << "Please cite Ma et al. (2012,  https://doi.org/10.1007/s00371-011-0594-7) for the original algorithm\n";
    std::cout << "and Peters and Ledoux (2016,  "
              << "https://doi.org/10.1016/j.cageo.2016.02.019) for the "
              << "introduction of denoising parameters.\n";

    const lsdtt::medial_axis_result result =
        lsdtt::compute_interior_medial_axis(
            dem,
            gradients.at(lsdtt::polyfit_metric::dzdx),
            gradients.at(lsdtt::polyfit_metric::dzdy),
            options);
    
    std::cout << "Valid surface cells: " << result.valid_surface_cells
            << "; accepted interior MAT points: " << result.points.size()
            << "; rejected cells: " << result.rejected_surface_cells
            << "\n";

    if (write_points)
    {
        lsdtt::lsdtt_vector_schema schema;
        schema.field_names = {"x", "y", "z", "radius_metres"};
        schema.field_types = {
            lsdtt::lsdtt_vector_field_type::double_type,
            lsdtt::lsdtt_vector_field_type::double_type,
            lsdtt::lsdtt_vector_field_type::double_type,
            lsdtt::lsdtt_vector_field_type::double_type};

        const std::string output_path = pp.make_output_path(
            "_medial_axis",
            lsdtt::output_extension(vector_format));
        lsdtt::lsdtt_data_loader output_loader;
        output_loader.begin_vector_write(
            output_path, "interior_medial_axis", schema,
            dem.get_meta().crs_wkt, vector_format,
            true);

        for (const lsdtt::medial_axis_point& point : result.points)
        {
            const lsdtt::lsdtt_xy xy{point.center.x, point.center.y};
            output_loader.write_point(xy.x, xy.y, {
                point.center.x,
                point.center.y,
                point.center.z,
                point.radius_metres,
            });
        }
        output_loader.finish_vector_write();
        lsdtt::lsdtt_run_record::add_output(output_path);
    }

    // ---------------------------------------------------------------------
    // Step 3 - Ridge points
    // ---------------------------------------------------------------------
    std::cout << "\n--- Projecting MAT ball centers  ---\n";
    std::cout << "Please cite Lindenbergh et al. (2025, "
              << "https://doi.org/10.5445/IR/1000179777) and Hulskamp et al. "
              << "(2026, https://doi.org/10.1029/2026JF009232) for projecting "
              << "MAT shrinking-ball centers onto the topographic surface "
              << "to get ridge points.\n";

    std::vector<lsdtt::medial_axis_ridge_point> ridge_points;
    if (write_any_ridge_output)
    {
        std::cout << "Projecting MAT centers to DEM ridge samples...\n";
        ridge_points = lsdtt::project_interior_medial_axis_to_dem_cells(
            dem, result.points);
        if (!result.points.empty() && ridge_points.empty())
            throw std::runtime_error(
                "ridge projection found no valid DEM cell-center candidates");
    }

    if (write_ridges)
    {
        lsdtt::lsdtt_vector_schema schema;
        schema.field_names = {"z", "radius_largest", "radii", "count"};
        schema.field_types = {
            lsdtt::lsdtt_vector_field_type::double_type,
            lsdtt::lsdtt_vector_field_type::double_type,
            lsdtt::lsdtt_vector_field_type::string_type,
            lsdtt::lsdtt_vector_field_type::int64_type};
        const std::string output_path = pp.make_output_path(
            "_ridge_points",
            lsdtt::output_extension(vector_format));
        lsdtt::lsdtt_data_loader output_loader;
        output_loader.begin_vector_write(
            output_path, "interior_ridge_points", schema,
            dem.get_meta().crs_wkt, vector_format,
            true);
        for (const auto& ridge : ridge_points)
        {
            std::ostringstream radii;
            radii << std::setprecision(17);
            for (std::size_t i = 0; i < ridge.radii_metres.size(); ++i)
            {
                if (i != 0) radii << ',';
                radii << ridge.radii_metres[i];
            }
            output_loader.write_point(ridge.surface_point.x,
                ridge.surface_point.y, {
                    ridge.surface_point.z,
                    ridge.radius_largest_metres,
                    radii.str(),
                    static_cast<std::int64_t>(ridge.count)});
        }
        output_loader.finish_vector_write();
        lsdtt::lsdtt_run_record::add_output(output_path);
    }

    if (write_ridge_count_raster || write_ridge_radius_raster)
    {
        const auto make_ridge_raster = [&](bool use_radius)
        {
            const auto& meta = dem.get_meta();
            const std::size_t n = dem.get_data().size();
            std::vector<float> values(
                n, static_cast<float>(meta.no_data_value));
            std::vector<std::uint8_t> mask(n, 0u);
            for (const auto& ridge : ridge_points)
            {
                const int col = static_cast<int>(std::llround(
                    (ridge.surface_point.x - meta.x_min) /
                        meta.cell_size - 0.5));
                const int row = static_cast<int>(std::llround(
                    (meta.y_max() - ridge.surface_point.y) /
                        meta.cell_size - 0.5));
                if (row < 0 || row >= meta.n_rows ||
                    col < 0 || col >= meta.n_cols)
                    continue;
                const std::size_t cell = static_cast<std::size_t>(row) *
                    static_cast<std::size_t>(meta.n_cols) +
                    static_cast<std::size_t>(col);
                values[cell] = static_cast<float>(use_radius
                    ? ridge.radius_largest_metres
                    : static_cast<double>(ridge.count));
                mask[cell] = 1u;
            }
            lsdtt::lsdtt_raster_cpu raster;
            raster.set_from_vectors(std::move(values), std::move(mask), meta);
            return raster;
        };

        if (write_ridge_count_raster)
            write_raster(make_ridge_raster(false), "_ridge_count");
        if (write_ridge_radius_raster)
            write_raster(make_ridge_raster(true),
                            "_ridge_radius_largest");
    }

    if (write_any_ridge_output)
        std::cout << "Unique projected ridge cells: " << ridge_points.size()
                    << "\n";

    // -------------------------------------------------------------------------
    // Parameter echo - always printed so runs are reproducible from the log
    // -------------------------------------------------------------------------
    pp.print_help(
        help_map, pp.get_write_fname() + "_README", k_status, k_citation);
    pp.print_parameters();

    std::cout << "\nlsdtt-medial-axis: done.\n";
    return run_record.succeed();
}
