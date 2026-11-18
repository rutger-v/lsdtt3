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
//   1. Read a projected DEM and convert vertical elevations to metres.
//   2. Compute direct-polyfit coefficients at polyfit_lambda_metres and derive
//      dz/dx, dz/dy and upward unit surface normals.
//   3. Optionally write requested polyfit metrics and normal-component rasters.
//   4. Find interior shrinking-ball medial-axis points.
//   5. Optionally write medial-axis center points.
//
// Ridge projection and rasterized ridge hit counts are not implemented yet.
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <iostream>
#include <map>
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

static void print_banner()
{
    std::cout
        << "=========================================================\n"
        << "|| Welcome to lsdtt-medial-axis                       ||\n"
        << "|| Polyfit normals and interior shrinking-ball MAT    ||\n"
        << "|| Part of lsdtt3                                      ||\n"
        << "=========================================================\n"
        << "|| lsdtt3 version : " << lsdtt::lsdtt3_package_version() << "\n"
        << "|| Status         : " << k_status
        << " -- not yet fully tested\n"
        << "|| Citation : " << k_citation << "\n"
        << "|| Docs     : " << lsdtt::lsdtt3_cli_documentation_url(k_tool_name) << "\n"
        << "|| -h       : help explaining the parameters           ||\n"
        << "=========================================================\n\n";
}

int main(int argc, char* argv[])
{
    if (!lsdtt::lsdtt_param_parser::help_json_requested(argc, argv))
        print_banner();
    const lsdtt::lsdtt_cli_args cli_args =
        lsdtt::lsdtt_param_parser::parse_args_deferred(
            argc, argv, k_tool_name, k_status, k_citation);

    std::map<std::string, bool> bool_default_map;
    std::map<std::string, float> float_default_map;
    std::map<std::string, int> int_default_map;
    std::map<std::string, std::string> string_default_map;
    lsdtt::lsdtt_help_registry help_map;

    // --- Step 1: input DEM and vertical units --------------------------------
    string_default_map["vertical_units"] = "metres";
    help_map["vertical_units"] = {"string", "metres",
        "Units of DEM elevations.",
        "Accepted values include metres, feet, and us_survey_feet. Elevations "
        "are converted to metres before fitting and MAT calculations.",
        "Step 1: input DEM", "param", ""};

    // --- Step 2: direct-polyfit surface fit ----------------------------------
    float_default_map["polyfit_lambda_metres"] = 70.0f;
    help_map["polyfit_lambda_metres"] = {"float", "70.0",
        "Characteristic lengthscale of the quadratic polynomial fit, in metres.",
        "This is a half-wavelength, not a radius. It sets the scale of the "
        "fitted gradient used to derive normals and must be at least one DEM "
        "cell in size.",
        "Step 2: direct-polyfit surface fit", "param", ""};

    string_default_map["polyfit_metrics"] = "";
    help_map["polyfit_metrics"] = {"string", "",
        "Comma-separated list of direct-polyfit metric rasters to write.",
        "Use a metric name or 'all'. Available metrics: fitted_surface, "
        "dzdx, dzdy, d2zdx2, d2zdxdy, d2zdy2, slope, slope_degrees, "
        "aspect_radians, aspect_degrees, laplacian, hessian_determinant, "
        "mean_curvature, gaussian_curvature, maximum_curvature, "
        "minimum_curvature, curvedness, shape_index, profile_curvature, "
        "plan_curvature, tangential_curvature, difference_curvature, "
        "horizontal_excess_curvature, vertical_excess_curvature, "
        "accumulation_curvature, ring_curvature, rotor. These rasters are "
        "written after the direct fit using write_output_format. lsdtt3 uses "
        "the strict mathematical derivative/curvature convention; its upward "
        "normal is (-dz/dx, -dz/dy, 1).",
        "Step 2: direct-polyfit surface fit", "param", ""};

    string_default_map["compute_backend"] = "auto";
    help_map["compute_backend"] = {"string", "auto",
        "Preferred backend for direct polyfit.",
        "auto uses an available GPU implementation, otherwise CPU; cpu forces "
        "CPU; gpu prefers GPU and falls back to CPU when unavailable.",
        "Step 2: direct-polyfit surface fit", "param", ""};

    float_default_map["polyfit_lambda_metres"] = 70.0f;

    // --- Step 3: optional polyfit raster outputs ------------------------------
    bool_default_map["write_fitted_surface_raster"] = false;
    help_map["write_fitted_surface_raster"] = {"bool", "false",
        "Write the direct-polyfit fitted elevation surface.",
        "Output: <write_fname>_fitted_surface<ext>. Elevations are in metres. "
        "Requires fitted_surface in polyfit_metrics (or polyfit_metrics=all).",
        "Step 3: optional raster outputs", "switch", "write_output_format"};

    bool_default_map["write_normal_x_raster"] = false;
    help_map["write_normal_x_raster"] = {"bool", "false",
        "Write the eastward component of the upward unit surface normal.",
        "Output: <write_fname>_normal_x<ext>. Derived from the direct-fit "
        "dzdx and dzdy fields, even when those metrics are not separately "
        "listed for output.",
        "Step 3: optional raster outputs", "switch", "write_output_format"};

    bool_default_map["write_normal_y_raster"] = false;
    help_map["write_normal_y_raster"] = {"bool", "false",
        "Write the northward component of the upward unit surface normal.",
        "Output: <write_fname>_normal_y<ext>. Derived from the direct-fit "
        "dzdx and dzdy fields, even when those metrics are not separately "
        "listed for output.",
        "Step 3: optional raster outputs", "switch", "write_output_format"};

    bool_default_map["write_normal_z_raster"] = false;
    help_map["write_normal_z_raster"] = {"bool", "false",
        "Write the vertical component of the upward unit surface normal.",
        "Output: <write_fname>_normal_z<ext>. The upward normal is "
        "(-dz/dx, -dz/dy, 1), normalized to unit length, even when dzdx and "
        "dzdy are not separately listed for output.",
        "Step 3: optional raster outputs", "switch", "write_output_format"};

    string_default_map["write_output_format"] = "cog";
    help_map["write_output_format"] = {"string", "cog",
        "Raster output format: cog, gtiff, png or same_as_input.",
        "This single format setting governs all rasters written by the CLI. "
        "PNG does not preserve the elevation/normal floating-point precision; "
        "prefer cog or gtiff for analysis rasters.",
        "Step 3: optional raster outputs", "io", ""};

    // --- Step 4: interior shrinking-ball analysis ----------------------------
    float_default_map["initial_radius_metres"] = 1500.0f;
    help_map["initial_radius_metres"] = {"float", "1500.0",
        "Initial shrinking-ball radius, in metres.",
        "The algorithm iteratively reduces this starting radius at each valid "
        "surface cell. Centers are initialized and constrained below the "
        "surface, opposite the upward normal. A cell is omitted when no radius "
        "smaller than this initial value is accepted.",
        "Step 4: interior shrinking-ball analysis", "param", ""};
    float_default_map["initial_radius_metres"] = 1500.0f;

    float_default_map["detect_planar_degrees"] = 10.0f;
    help_map["detect_planar_degrees"] = {"float", "10.0",
        "Planarity rejection angle, in degrees.",
        "On the first shrinking iteration, reject a ball if the angle between "
        "the two center-to-surface vectors is below this threshold. Set to 0 "
        "to disable this check.",
        "Step 4: interior shrinking-ball analysis", "param", ""};

    float_default_map["denoise_degrees"] = 8.0f;
    help_map["denoise_degrees"] = {"float", "8.0",
        "Denoising angle, in degrees.",
        "After the first iteration, a smaller angle can stop shrinking and "
        "retain the prior ball. Set to 0 to disable this check.",
        "Step 4: interior shrinking-ball analysis", "param", ""};

    float_default_map["radius_convergence_metres"] = 0.005f;
    help_map["radius_convergence_metres"] = {"float", "0.005",
        "Radius-change convergence tolerance, in metres.",
        "The shrinking iteration stops when successive radii differ by less "
        "than this tolerance.",
        "Step 4: interior shrinking-ball analysis", "param", ""};

    int_default_map["max_iterations"] = 30;
    help_map["max_iterations"] = {"int", "30",
        "Maximum shrinking iterations per surface cell.",
        "The iteration also stops when the radius converges. This is a safety "
        "limit against a non-convergent sequence.",
        "Step 4: interior shrinking-ball analysis", "param", ""};

    // --- Runtime configuration -----------------------------------------------
    int_default_map["n_threads"] = 0;
    help_map["n_threads"] = {"int", "0",
        "Number of OpenMP threads.",
        "0 uses the runtime default; a positive number is used verbatim. "
        "Applies to direct polyfit and polyfit metric calculations.",
        "Runtime configuration", "io", ""};

    // --- Step 5: optional medial-axis point output ----------------------------
    bool_default_map["write_medial_axis_points"] = true;
    help_map["write_medial_axis_points"] = {"bool", "true",
        "Write the interior medial-axis center-point layer.",
        "The layer includes center x, y, z and radius_metres attributes.",
        "Step 5: optional medial-axis point output", "switch", "write_vector_format"};
    string_default_map["write_vector_format"] = "flatgeobuf";
    help_map["write_vector_format"] = {"string", "flatgeobuf",
        "Vector output format: flatgeobuf or gpkg.",
        "Governs the optional medial-axis point layer.",
        "Step 5: optional medial-axis point output", "io", ""};
    bool_default_map["calculate_spatial_index"] = true;
    help_map["calculate_spatial_index"] = {"bool", "true",
        "Whether to create a spatial index for the point layer.",
        "Index creation may use additional memory for large outputs.",
        "Step 5: optional medial-axis point output", "io", ""};

    if (cli_args.help_requested)
    {
        lsdtt::lsdtt_param_parser::print_terminal_help(
            k_tool_name, k_status, k_citation, help_map, cli_args);
        return 0;
    }

    // -------------------------------------------------------------------------
    // Run record and parameter-file parsing
    // -------------------------------------------------------------------------
    lsdtt::lsdtt_run_record run_record(k_tool_name, argc, argv);
    try
    {
        lsdtt::lsdtt_param_parser parser(cli_args.path, cli_args.fname);
        parser.parse_all_parameters(
            float_default_map, int_default_map, bool_default_map,
            string_default_map);
        const auto ff = parser.get_float_parameters();
        const auto ii = parser.get_int_parameters();
        const auto bf = parser.get_bool_parameters();
        const auto sf = parser.get_string_parameters();

        // ---------------------------------------------------------------------
        // Cross-parameter validation and derived settings
        // ---------------------------------------------------------------------
        const bool write_any_normal =
            bf.at("write_normal_x_raster") ||
            bf.at("write_normal_y_raster") ||
            bf.at("write_normal_z_raster");
        std::vector<lsdtt::polyfit_metric> requested_metrics;
        if (!sf.at("polyfit_metrics").empty())
            requested_metrics =
                lsdtt::parse_polyfit_metric_list(sf.at("polyfit_metrics"));
        const auto metric_requested = [&](lsdtt::polyfit_metric metric)
        {
            return std::find(requested_metrics.begin(), requested_metrics.end(),
                             metric) != requested_metrics.end();
        };
        if (bf.at("write_fitted_surface_raster") &&
            !metric_requested(lsdtt::polyfit_metric::fitted_surface))
            throw std::invalid_argument(
                "write_fitted_surface_raster requires fitted_surface in "
                "polyfit_metrics (or polyfit_metrics=all)");
        if (bf.at("write_normal_x_raster") || bf.at("write_normal_y_raster") ||
            bf.at("write_normal_z_raster"))
        {
            for (const auto metric : {lsdtt::polyfit_metric::dzdx,
                                      lsdtt::polyfit_metric::dzdy})
                if (!metric_requested(metric)) requested_metrics.push_back(metric);
        }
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
        for (const auto metric : {lsdtt::polyfit_metric::dzdx,
                                  lsdtt::polyfit_metric::dzdy})
            if (std::find(requested_metrics.begin(), requested_metrics.end(),
                          metric) == requested_metrics.end())
                requested_metrics.push_back(metric);
        if (ii.at("max_iterations") < 0)
            throw std::invalid_argument("max_iterations must be non-negative");
        const lsdtt::raster_output_format raster_format =
            lsdtt::resolve_raster_output_format(sf.at("write_output_format"));
        const bool write_points = bf.at("write_medial_axis_points");
        const lsdtt::vector_output_format vector_format = write_points
            ? lsdtt::resolve_vector_output_format(sf.at("write_vector_format"))
            : lsdtt::vector_output_format::flatgeobuf;

        if (parser.get_write_fname().empty())
            throw std::invalid_argument("write_fname must not be empty");
        const std::filesystem::path output_directory(parser.get_write_path());
        if (!std::filesystem::exists(output_directory) ||
            !std::filesystem::is_directory(output_directory))
            throw std::invalid_argument(
                "write_path must name an existing directory: " +
                output_directory.string());
        lsdtt::lsdtt_run_record::add_provenance(
            "medial_axis_points_written", write_points ? "true" : "false");

        // ---------------------------------------------------------------------
        // Pipeline step 1: load DEM, validate projection, normalize units
        // ---------------------------------------------------------------------
        lsdtt::medial_axis_options options;
        options.initial_radius_metres = ff.at("initial_radius_metres");
        options.detect_planar_degrees = ff.at("detect_planar_degrees");
        options.denoise_degrees = ff.at("denoise_degrees");
        options.radius_convergence_metres = ff.at("radius_convergence_metres");
        options.max_iterations = ii.at("max_iterations");
        const int n_threads = ii.at("n_threads");

        const std::string input_path = parser.get_full_read_path();
        std::cout << "Opening DEM: " << input_path << "\n";
        lsdtt::lsdtt_data_loader input_loader;
        input_loader.open_raster(input_path);
        input_loader.print_raster_info();
        const lsdtt::lsdtt_raster_cpu input_dem(input_loader);
        input_dem.get_meta().check_projected_metres();
        if (polyfit_lambda < input_dem.get_meta().cell_size)
            throw std::invalid_argument(
                "polyfit_lambda_metres must be at least the DEM cell size (" +
                std::to_string(input_dem.get_meta().cell_size) + " m)");
        const lsdtt::lsdtt_raster_cpu dem =
            lsdtt::convert_vertical_units_to_metres(
                input_dem,
                lsdtt::parse_vertical_unit(sf.at("vertical_units")));

        // ---------------------------------------------------------------------
        // Pipeline step 2: direct-polyfit surface fit
        // ---------------------------------------------------------------------
        std::cout << "Computing direct polynomial fit at lambda "
                  << ff.at("polyfit_lambda_metres") << " m...\n";
        const lsdtt::poly_fit_coeffs coefficients = lsdtt::direct_polyfit(
            dem, ff.at("polyfit_lambda_metres"), n_threads);

        // ---------------------------------------------------------------------
        // Pipeline step 3: compute gradients and requested polyfit metrics
        // ---------------------------------------------------------------------
        lsdtt::polyfit_metric_request metric_request;
        metric_request.metrics = requested_metrics;
        metric_request.n_threads = n_threads;
        metric_request.z_factor = 1.0;
        const lsdtt::polyfit_metric_result gradients =
            lsdtt::compute_polyfit_metrics(coefficients, metric_request);

        // ---------------------------------------------------------------------
        // Pipeline step 4: optional polyfit and normal raster outputs
        // ---------------------------------------------------------------------
        lsdtt::lsdtt_data_loader raster_writer;
        const auto write_raster = [&](const lsdtt::lsdtt_raster_cpu& raster,
                                      const std::string& suffix)
        {
            const std::string path = parser.make_output_path(
                suffix, lsdtt::output_extension(raster_format,
                                                parser.get_read_ext()));
            raster_writer.write_full(raster.get_data(), raster.get_meta(),
                                     path, raster_format);
            lsdtt::lsdtt_run_record::add_output(path);
            std::cout << "Wrote raster: " << path << "\n";
        };

        for (const auto& entry : lsdtt::all_polyfit_metrics())
            if (metric_requested(entry.metric))
                write_raster(gradients.at(entry.metric),
                    entry.metric == lsdtt::polyfit_metric::fitted_surface
                        ? "_fitted_surface"
                        : std::string("_polyfit_") + entry.name);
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
        // Pipeline step 5: compute interior shrinking-ball MAT points
        // ---------------------------------------------------------------------
        std::cout << "Computing interior shrinking-ball MAT points...\n";
        const lsdtt::medial_axis_result result =
            lsdtt::compute_interior_medial_axis(
                dem,
                gradients.at(lsdtt::polyfit_metric::dzdx),
                gradients.at(lsdtt::polyfit_metric::dzdy),
                options);

        if (write_points && result.valid_surface_cells > 0 && result.points.empty())
            throw std::runtime_error(
                "shrinking-ball analysis produced no accepted MAT points from " +
                std::to_string(result.valid_surface_cells) +
                " valid surface cells; no point output was written");

        // ---------------------------------------------------------------------
        // Pipeline step 6: optionally write MAT center-point layer
        // ---------------------------------------------------------------------
        if (write_points)
        {
            lsdtt::lsdtt_vector_schema schema;
            schema.field_names = {"x", "y", "z", "radius_metres"};
            schema.field_types = {
                lsdtt::lsdtt_vector_field_type::double_type,
                lsdtt::lsdtt_vector_field_type::double_type,
                lsdtt::lsdtt_vector_field_type::double_type,
                lsdtt::lsdtt_vector_field_type::double_type};

            const std::string output_path = parser.make_output_path(
                "_interior_medial_axis",
                lsdtt::output_extension(vector_format));
            lsdtt::lsdtt_data_loader output_loader;
            output_loader.begin_vector_write(
                output_path, "interior_medial_axis", schema,
                dem.get_meta().crs_wkt, vector_format,
                bf.at("calculate_spatial_index"));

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

        std::cout << "Valid surface cells: " << result.valid_surface_cells
                  << "; accepted interior MAT points: " << result.points.size()
                  << "; rejected cells: " << result.rejected_surface_cells
                  << "\n";
        parser.print_help(
            help_map, parser.get_write_fname() + "_README", k_status, k_citation);
        parser.print_parameters();
        return run_record.succeed();
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: " << e.what() << "\n";
        return 1;
    }
}
