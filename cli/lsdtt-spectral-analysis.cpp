// lsdtt-spectral-analysis.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// ported from lsdtt2 code by David T Milodowski and Simon Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// lsdtt-spectral-analysis
//
// Runs a full Perron-style spectral analysis on a DEM.
//
// Pipeline:
//   1. Load DEM
//   2. Compute 2D periodogram, synthetic background, normalised spectrum
//   3. Estimate rollover frequency and beta
//   4. Write selected outputs
//
// Optional analyses (each off by default):
//   run_valley_spacing   characteristic valley spacing (Perron 2008 / Bonetti 2020)
//   run_holder_exponent  pointwise Hölder exponent, the local counterpart of
//                        the spectral slope, by the oscillation estimator
//                        (default) or the second-difference estimator
//                        (holder_estimator_algorithm_choice)
//   run_holder_hypsometry  Holder-conditioned hypsometry over the whole DEM
//                        (Keylock et al. 2020): I_hyp, I_alpha and the two
//                        conditional profiles from the alpha raster;
//                        needs run_holder_exponent
//
// Usage:
//   lsdtt-spectral-analysis <path> <parameter_file>
//   lsdtt-spectral-analysis <parameter_file>   (path assumed to be ./)
//   lsdtt-spectral-analysis -h                 (print help and exit)
//   lsdtt-spectral-analysis -v                 (print version and exit)
//   lsdtt-spectral-analysis -c                 (print citation and exit)
// -----------------------------------------------------------------------------

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../src/core/lsdtt_param_parser.hpp"
#include "../src/core/lsdtt_run_record.hpp"
#include "../src/core/lsdtt_common_parameters.hpp"
#include "../src/core/lsdtt_true_north.hpp"
#include "../src/core/lsdtt_data_loader.hpp"
#include "../src/cpu/lsdtt_raster_cpu.hpp"
#include "../src/cpu/lsdtt_raster_spectral_cpu.hpp"
#include "../src/cpu/lsdtt_holder_exponent_cpu.hpp"
#include "../src/cpu/lsdtt_holder_hypsometry_cpu.hpp"
#include "../src/utils/lsdtt_nested_extrema.hpp"
#include "../src/utils/lsdtt_string_utils.hpp"
#include "../src/cpu/lsdtt_valley_spacing_cpu.hpp"

static const std::string k_status   = "stable";
static const std::string k_citation = lsdtt::lsdtt3_citation_url();
static const std::string k_tool_name = "lsdtt-spectral-analysis";

// -----------------------------------------------------------------------------
// print_banner
// -----------------------------------------------------------------------------
static void print_banner()
{
    std::cout
        << "=========================================================\n"
        << "|| Welcome to lsdtt-spectral-analysis                  ||\n"
        << "|| I am going to run spectral analysis on your DEM     ||\n"
        << "|| Replicates the original Perron et al papers but has ||\n"  
        << "|| been adjusted a few times to support research on    ||\n"  
        << "|| patterned ground, with a lot of feedback from       ||\n"
        << "|| real mathematicians: Toyo Vignal, Liu' Pagani       ||\n"
        << "|| and Nadia Al-Kiyumi                                 ||\n"    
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
    lsdtt::lsdtt_help_registry help_map;

    // --- Threading and boundaries (shared declaration) ---
    // boundary_conditions is read only for periodicity here: it sets which
    // axes the Hölder windows wrap across and which edges they may not cross.
    lsdtt::declare_routing_core_parameters(
        int_default_map, string_default_map, help_map);
    help_map["boundary_conditions"][2] =
        "Boundary conditions (north, east, south, west); only periodicity is used.";
    help_map["boundary_conditions"][3] =
        "Four-character string for north, east, south, west: o = open, "
        "n = no-flux, p = periodic, b = forced outlet. Here only periodicity "
        "matters: the Holder exponent's windows wrap across a periodic pair "
        "(north and south, or east and west, must agree) and may not cross any "
        "other edge, so cells within a window radius of a non-periodic edge lose "
        "that scale.";
    help_map["boundary_conditions"][4] = "Threading and boundaries";
    help_map["n_threads"][4]           = "Threading and boundaries";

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

    // --- Spectral options ---
    float_default_map["spectral_log_bin_width"] = 0.05f;
    help_map["spectral_log_bin_width"] = {"float","0.05",
        "Log10 bin width for the radial spectrum.",
        "Controls the width of each frequency bin in log10 space. "
        "Smaller values give finer frequency resolution. Default is 0.05.",
        "Spectral options", "param", ""};

    bool_default_map["run_spectral_analysis"] = true;
    help_map["run_spectral_analysis"] = {"bool","true",
        "Run the full spectral analysis (periodogram, background, rollover).",
        "The periodogram, the Monte Carlo background spectrum, the rollover and "
        "spectral slopes, and every output that depends on them "
        "(write_2d_spectrum_rasters, write_radial_spectrum, "
        "write_significant_frequencies, write_significant_frequencies_2d, the "
        "spectral_slope band fit). Most of the run time is the background "
        "spectrum (n_background_iterations synthetic surfaces, each FFT'd on the "
        "padded grid). Set false to run only the Holder exponent, the "
        "Holder-conditioned hypsometry or the valley spacing; the spectral "
        "output toggles are then ignored.",
        "Spectral options", "switch", ""};

    int_default_map["n_background_iterations"] = 100;
    help_map["n_background_iterations"] = {"int","100",
        "Number of synthetic fractal surfaces averaged into the background spectrum.",
        "Each iteration makes a synthetic surface (white noise filtered to a "
        "power-law spectrum with the fitted exponent beta, scaled to the "
        "tile's standard deviation) and takes its periodogram with the same "
        "window and padding; the background is their mean. Its scatter in "
        "each cell is about 1/sqrt(N), and the 2D test's threshold assumes "
        "the background is exact: at 9.21 the per-cell false-alarm rate is "
        "(1 + 9.21/N)^-N, about 1.5e-4 at the default N = 100 (nominal 1e-4) "
        "and 5e-4 at N = 20. Default is 100.",
        "Spectral options", "param", ""};

    int_default_map["background_seed"] = -1;
    help_map["background_seed"] = {"int","-1",
        "Base seed for the Monte Carlo background spectrum.",
        "Iteration i uses seed = background_seed + i. "
        "Default (-1) uses the built-in sequence (base 1000), which is always "
        "reproducible. Set an explicit non-negative integer to pin a specific "
        "realisation - record the value alongside results to reproduce them exactly.",
        "Spectral options", "param", ""};

    // 0 (the default) = unset. An explicit 0 is the same as unset: the ingested
    // parameter file writes every default, so a re-run from it supplies both
    // keys, and parameter_supplied() cannot tell a request from the default.
    float_default_map["spectral_slope_min_wavelength_metres"] = 0.0f;
    help_map["spectral_slope_min_wavelength_metres"] = {"float","0",
        "Shortest wavelength (m) of an optional spectral-slope fit over a band; unset = no band fit.",
        "Set together with spectral_slope_max_wavelength_metres to fit beta = "
        "-(slope of log10 PSD against log10 frequency) over the log-binned "
        "observed radial spectrum (the rows of _radial_spectrum.csv) whose "
        "wavelength lies in [min, max], ends included. The fitted beta, its "
        "standard error, r^2, the number of bins and the frequency and "
        "wavelength range they cover are printed, recorded in the run summary "
        "and written as # lines of _significant_frequencies.csv, with the Hurst "
        "exponent H = (beta - 2)/2 and fractal dimension D_f = 3 - H (valid for "
        "a self-affine surface, 2 < beta < 4; reported as computed outside it). "
        "Use it to compare the spectral slope with the Holder exponent over the "
        "same scales: the Holder windows span radii (pixels) times the cell "
        "size. 0 (the default) means unset; both 0 = no band fit. Otherwise "
        "both must be set, finite and > 0, with the minimum less than the "
        "maximum; one set and the other 0 is refused. Fewer than 3 bins in the "
        "band gives a warning and NaN values, not an error.",
        "Spectral options", "param", ""};

    float_default_map["spectral_slope_max_wavelength_metres"] = 0.0f;
    help_map["spectral_slope_max_wavelength_metres"] = {"float","0",
        "Longest wavelength (m) of an optional spectral-slope fit over a band; unset = no band fit.",
        "See spectral_slope_min_wavelength_metres. 0 (the default) means "
        "unset; when set, must be finite, > 0 and greater than the minimum.",
        "Spectral options", "param", ""};

    // --- Output toggles ---
    bool_default_map["write_2d_spectrum_rasters"] = true;
    help_map["write_2d_spectrum_rasters"] = {"bool","true",
        "Write the 2D observed and background PSD rasters.",
        "Writes _psd_2d.<ext> and _background_psd_2d.<ext> in frequency space; "
        "write_output_format selects the extension.",
        "Output toggles", "switch", ""};

    bool_default_map["write_radial_spectrum"] = false;
    help_map["write_radial_spectrum"] = {"bool","false",
        "Write the log-binned radial spectrum as a CSV.",
        "Writes _radial_spectrum.csv with columns: "
        "frequency, wavelength, psd, background_psd, normalised_psd, "
        "beta_by_bin, r_sq_by_bin, hurst_exponent_by_bin, "
        "fractal_dimension_by_bin (H = (beta - 2)/2 and D_f = 3 - H from "
        "beta_by_bin; valid for a self-affine surface, 2 < beta < 4).",
        "Output toggles", "switch", ""};

    bool_default_map["run_valley_spacing"] = false;
    help_map["run_valley_spacing"] = {"bool","false",
        "Measure characteristic valley spacing (Perron 2008 / Bonetti 2020).",
        "Reports three independent measures because each fails differently: the "
        "POWER-WEIGHTED mean of spectral peaks (Perron et al. 2008 -- weighted, "
        "not the argmax, because spacing occupies a band); the CONVEX HALF-WIDTH, "
        "the mean run of convex cells across the valleys, which uses thousands of "
        "samples and so survives a domain too small for a spectral peak; and the "
        "small-scale spectral exponent alpha, predicted to be 2m-3 (Bonetti et al. "
        "2020, Hooshyar et al. 2021). Writes _valley_spacing.csv and, with the "
        "spectrum, _valley_spacing_spectrum.csv.",
        "Valley spacing", "switch", ""};

    string_default_map["valley_spacing_axis"] = "rows";
    help_map["valley_spacing_axis"] = {"string","rows",
        "Axis the spacing is measured ALONG: rows or columns.",
        "Valleys run in the flow direction, so a landscape draining north-south "
        "has its spacing measured east-west, i.e. along rows.",
        "Valley spacing", "param", ""};

    int_default_map["valley_spacing_margin"] = 20;
    help_map["valley_spacing_margin"] = {"int","20",
        "Cells dropped at each end of the FLOW direction before measuring.",
        "Base level pins elevation there, so those lines carry the boundary's "
        "imprint rather than the landscape's own scale.",
        "Valley spacing", "param", ""};

    float_default_map["valley_spacing_K"] = 0.0f;
    help_map["valley_spacing_K"] = {"float","0",
        "Erodibility K, for the Bonetti channelization index. 0 = skip CI.",
        "CI = K l^(m+n) / (D^n U^(1-n)); for n = 1 it is independent of U. "
        "CI_c ~ 32-37 marks first channelization, so reporting CI beside the "
        "measured spacing is what makes a result comparable to the literature.",
        "Valley spacing", "param", ""};

    float_default_map["valley_spacing_D"] = 0.0f;
    help_map["valley_spacing_D"] = {"float","0",
        "Hillslope diffusivity D, for the channelization index.",
        "See valley_spacing_K.", "Valley spacing", "param", ""};

    float_default_map["valley_spacing_U"] = 0.0f;
    help_map["valley_spacing_U"] = {"float","0",
        "Uplift rate U, for the channelization index (unused when n = 1).",
        "See valley_spacing_K.", "Valley spacing", "param", ""};

    float_default_map["valley_spacing_area_exponent"] = 0.45f;
    help_map["valley_spacing_area_exponent"] = {"float","0.45",
        "Drainage-area exponent m, for CI and for the alpha = 2m-3 prediction.",
        "See valley_spacing_K.", "Valley spacing", "param", ""};

    float_default_map["valley_spacing_n"] = 1.0f;
    help_map["valley_spacing_n"] = {"float","1.0",
        "Slope exponent n, for the channelization index.",
        "See valley_spacing_K.", "Valley spacing", "param", ""};

    bool_default_map["write_significant_frequencies"] = true;
    help_map["write_significant_frequencies"] = {"bool","true",
        "Write a CSV of frequencies with significant spectral power.",
        "Writes _significant_frequencies.csv. A frequency is significant if "
        "its normalised PSD exceeds the chi-squared 95% CI threshold (2.9955). "
        "Lines starting with # give the rollover summary, the threshold and "
        "n_significant_frequencies, then the Hurst exponent and fractal "
        "dimension from the rollover and sub-rollover beta, where the "
        "sub-rollover beta came from (sub_rollover_fit, or a fallback: "
        "rollover_beta or default_value), and the band fit when "
        "spectral_slope_min/max_wavelength_metres are set; when "
        "n_significant_frequencies is 0 a line under the column header says no "
        "significant frequencies were found.",
        "Output toggles", "switch", ""};

    bool_default_map["write_significant_frequencies_2d"] = true;
    help_map["write_significant_frequencies_2d"] = {"bool","true",
        "Write a CSV of individual 2D spectrum cells with significant power, with bearings.",
        "Writes _significant_frequencies_2d.csv with columns bearing_rad, "
        "bearing_deg, frequency_cycles_per_m, wavelength_m, normalised_psd. "
        "The bearing is the direction of the wave vector, clockwise from grid "
        "north (from true north with bearings_relative_to_true_north, converted "
        "with the convergence at the grid centre, since the spectrum belongs to "
        "the whole raster); the crests run perpendicular to it. The spectrum of a real surface is "
        "point-symmetric, so each significant frequency appears twice, at "
        "bearings theta and theta + 180, except cells on the Nyquist edges of "
        "the padded grid (wavelengths near two cells), whose twin is at "
        "360 - theta (first row) or 180 - theta (first column), or which "
        "appear once. Equivalent to the legacy "
        "_significant_freq.csv. The threshold is set by "
        "significant_frequencies_2d_confidence. Lines starting with # record the "
        "confidence, threshold, seed, iterations and n_significant_frequencies; "
        "when that is 0 a line under the column header says no significant "
        "frequencies were found, so an empty table is never mistaken for a "
        "failed run. Read with pandas.read_csv(path, comment='#').",
        "Output toggles", "switch", ""};

    float_default_map["significant_frequencies_2d_confidence"] = 0.9999f;
    help_map["significant_frequencies_2d_confidence"] = {"float","0.9999",
        "Confidence level for a 2D spectrum cell to be written as significant.",
        "A cell is significant when its normalised PSD exceeds -ln(1 - confidence), "
        "the chi-squared (2 DOF) quantile divided by 2 (Perron et al. 2008, eq. 9). "
        "0.9999 gives 9.2103, as in the legacy LSDTopoTools output; 0.95 gives "
        "2.9957. Must lie strictly between 0 and 1. The spectrum has thousands of "
        "cells, so at 0.95 hundreds pass by chance alone.",
        "Spectral options", "param", ""};

    // --- Hölder exponent ---
    bool_default_map["run_holder_exponent"] = false;
    help_map["run_holder_exponent"] = {"bool","false",
        "Compute the pointwise Holder exponent alpha.",
        "With the default oscillation estimator, O = max z - min z over square "
        "windows of half-width delta (pixels, or metres converted to pixels: "
        "holder_min_window_radius_metres) at several scales, and alpha is "
        "the least-squares slope of log O against log delta (Kolwankar and Levy "
        "Vehel 2002; Keylock et al.). Any surface with a gradient at the window "
        "scale (planar, convex or concave) gives alpha near 1; cliffs, "
        "knickpoints, sharp crests and grid-scale roughness give alpha below 1; "
        "stationary points (summits, pits, saddles, flat crests and floors) give "
        "alpha near 2. A scale is skipped at a cell when its window crosses a "
        "non-periodic edge, contains nodata, or has O <= "
        "holder_min_oscillation_metres; cells with fewer than "
        "holder_min_valid_scales usable scales are nodata. "
        "holder_estimator_algorithm_choice selects the second-difference "
        "estimator instead.",
        "Holder exponent", "switch", ""};

    // The shared Hölder options (radii in pixels or metres, scales, floor,
    // estimator), declared once for every CLI that computes alpha.
    lsdtt::declare_holder_exponent_parameters(
        int_default_map, float_default_map, string_default_map, help_map);

    bool_default_map["write_holder_exponent_raster"] = true;
    help_map["write_holder_exponent_raster"] = {"bool","true",
        "Write the Holder exponent raster (with run_holder_exponent).",
        "Writes _holder_exponent.<ext>; write_output_format selects the extension.",
        "Holder exponent", "switch", ""};

    bool_default_map["write_holder_fit_r2_raster"] = false;
    help_map["write_holder_fit_r2_raster"] = {"bool","false",
        "Write the r^2 of each cell's log O against log delta fit.",
        "Writes _holder_fit_r2.<ext>, to see where the scaling is poor; nodata "
        "where alpha is nodata.",
        "Holder exponent", "switch", ""};

    bool_default_map["write_holder_planar_mask_raster"] = false;
    help_map["write_holder_planar_mask_raster"] = {"bool","false",
        "Write a 0/1 raster of cells whose alpha is nodata only because of the floor.",
        "Writes _holder_planar_mask.<ext> (byte; 255 = nodata where the DEM is "
        "nodata). 1 where at least holder_min_valid_scales scales are free of "
        "edges and nodata but fewer than that many exceed "
        "holder_min_oscillation_metres: planar cells under second_difference "
        "(D = 0 on any plane), flat windows under oscillation. 0 at every other "
        "cell with data, so nodata alpha from an edge or from nodata in the DEM "
        "reads 0. The count is printed and recorded either way.",
        "Holder exponent", "switch", ""};

    // --- Hölder-conditioned hypsometry (needs run_holder_exponent) ---
    bool_default_map["run_holder_hypsometry"] = false;
    help_map["run_holder_hypsometry"] = {"bool","false",
        "Compute Holder-conditioned hypsometry over the whole DEM (needs run_holder_exponent).",
        "After Keylock et al. (2020). Uses every cell with both an elevation and "
        "an alpha. z and alpha are normalised to z* and alpha* in [0, 1] "
        "(holder_hypsometry_normalisation_choice), then split into equal-count "
        "bands (holder_hypsometry_n_bands). I_hyp = mean z* (the hypsometric "
        "integral), I_alpha = mean alpha*. The profile I_hyp|alpha* is the mean "
        "z* in each alpha* band, at the band's median alpha*; I_alpha|z* is the "
        "mean alpha* in each z* band. For each profile the residuals (band mean "
        "minus the integral, each band weighted equally) give a standard "
        "deviation, skewness and excess kurtosis, and theta is the least-squares "
        "slope of band mean against band median. Cells tied on a band edge "
        "(including the tails clamped to 0 and 1) are split between the bands by "
        "cell order. Writes _holder_hypsometry.csv (one summary row). Exits with "
        "an error if fewer than 3 cells are usable or either variable has equal "
        "lower and upper bounds.",
        "Holder hypsometry", "switch", ""};

    lsdtt::declare_holder_hypsometry_parameters(
        int_default_map, float_default_map, string_default_map, help_map);

    bool_default_map["write_holder_hypsometry_profiles_csv"] = false;
    help_map["write_holder_hypsometry_profiles_csv"] = {"bool","false",
        "Write both conditional profiles, one row per band (with run_holder_hypsometry).",
        "Writes _holder_hypsometry_profiles.csv in long format with columns "
        "profile (hyp_given_alpha or alpha_given_z), band_index, band_median, "
        "band_mean, n_cells.",
        "Holder hypsometry", "switch", ""};

    bool_default_map["write_holder_joint_histogram_csv"] = false;
    help_map["write_holder_joint_histogram_csv"] = {"bool","false",
        "Write the 50 x 50 joint histogram of (alpha*, z*) (with run_holder_hypsometry).",
        "Writes _holder_joint_histogram.csv in long format, every bin including "
        "empty ones, with columns alpha_bin_index, z_bin_index, alpha_star_lower, "
        "alpha_star_upper, z_star_lower, z_star_upper, n_cells. Bins are equal "
        "width on [0, 1]; a value of exactly 1 is in the last bin.",
        "Holder hypsometry", "switch", ""};

    lsdtt::declare_true_north_bearing_parameters(bool_default_map, help_map);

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
        {"write_2d_spectrum", "write_2d_spectrum_rasters"},
        {"compute_valley_spacing", "run_valley_spacing"},
        {"valley_spacing_m", "valley_spacing_area_exponent"} });
    pp.parse_all_parameters(
        float_default_map,
        int_default_map,
        bool_default_map,
        string_default_map
    );

    std::map<std::string, bool>        bf  = pp.get_bool_parameters();
    std::map<std::string, float>       ff  = pp.get_float_parameters();
    std::map<std::string, int>         ifs = pp.get_int_parameters();
    std::map<std::string, std::string> sf  = pp.get_string_parameters();

    const lsdtt::raster_output_format out_fmt =
        lsdtt::resolve_raster_output_format(sf["write_output_format"]);

    // The output extension follows the output format: png outputs get a .png
    // extension, same_as_input inherits the extension of the input raster.
    std::string output_ext = ".tif";
    if (out_fmt == lsdtt::raster_output_format::png)
    {
        output_ext = ".png";
    }
    else if (out_fmt == lsdtt::raster_output_format::same_as_input)
    {
        output_ext = pp.get_read_ext().empty() ? ".tif" : pp.get_read_ext();
    }

    // Validate the 2D confidence level before the (expensive) analysis runs.
    // The parameter is read as a float, which stores 0.9999 as 0.99989998;
    // rounding to 7 decimals restores the value the user typed.
    const double sig2d_confidence = std::round(
        static_cast<double>(ff["significant_frequencies_2d_confidence"]) * 1.0e7) / 1.0e7;
    double sig2d_threshold = 0.0;
    if (bf["write_significant_frequencies_2d"])
    {
        try
        {
            sig2d_threshold =
                lsdtt::spectral_normalised_psd_threshold(sig2d_confidence);
        }
        catch (const std::exception& e)
        {
            std::cerr << "\nFATAL: significant_frequencies_2d_confidence: "
                      << e.what() << "\n";
            return 1;
        }
    }

    // Float options typed as decimals: rounding to 7 decimals restores the
    // value the user typed (0.1, not 0.100000001), as for the 2D confidence.
    const auto typed_value = [](float v)
    { return std::round(static_cast<double>(v) * 1.0e7) / 1.0e7; };

    // Validate the boundary conditions and Hölder options before any analysis.
    lsdtt::lsdtt_holder_exponent_options hopts;
    hopts.boundary_conditions      = sf["boundary_conditions"];
    hopts.min_window_radius_pixels = ifs["holder_min_window_radius_pixels"];
    hopts.max_window_radius_pixels = ifs["holder_max_window_radius_pixels"];
    hopts.n_window_scales          = ifs["holder_n_window_scales"];
    hopts.min_valid_scales         = ifs["holder_min_valid_scales"];
    hopts.min_oscillation_metres   =
        static_cast<double>(ff["holder_min_oscillation_metres"]);
    hopts.compute_fit_r2           = bf["write_holder_fit_r2_raster"];
    hopts.compute_below_floor_mask = bf["write_holder_planar_mask_raster"];
    hopts.n_threads                = ifs["n_threads"];
    // Window radii in metres: 0 = unset, as for the spectral-slope band.
    const double holder_min_radius_metres =
        typed_value(ff["holder_min_window_radius_metres"]);
    const double holder_max_radius_metres =
        typed_value(ff["holder_max_window_radius_metres"]);
    bool holder_radii_in_metres = false;
    try
    {
        hopts.estimator_choice = lsdtt::holder_estimator_from_name(
            lsdtt::to_lower_ascii(sf["holder_estimator_algorithm_choice"]));
        (void)lsdtt::nested_extrema_wrap_from_boundary_conditions(
            hopts.boundary_conditions);
        if (bf["run_holder_exponent"])
        {
            holder_radii_in_metres = lsdtt::validate_holder_window_radius_metres_options(
                hopts.min_window_radius_pixels, hopts.max_window_radius_pixels,
                hopts.n_window_scales, holder_min_radius_metres,
                holder_max_radius_metres);
            // With radii in metres the pixel options are at their defaults
            // (1 to 16, room for any 2 to 16 scales), so this checks the other
            // options; the radii themselves are checked once the DEM is read.
            (void)lsdtt::validate_holder_exponent_options(hopts);
        }
    }
    catch (const std::exception& e)
    {
        std::cerr << "\nFATAL: " << e.what() << "\n";
        return 1;
    }

    // Hölder-conditioned hypsometry options, validated before any analysis.
    // The percentiles are read as floats; rounding to 7 decimals restores the
    // value the user typed (0.1, not 0.100000001), as for the 2D confidence.
    lsdtt::lsdtt_holder_hypsometry_options hyopts;
    hyopts.min_percentile =
        typed_value(ff["holder_hypsometry_normalisation_min_percentile"]);
    hyopts.max_percentile =
        typed_value(ff["holder_hypsometry_normalisation_max_percentile"]);
    hyopts.n_bands                 = ifs["holder_hypsometry_n_bands"];
    hyopts.compute_profiles        = bf["write_holder_hypsometry_profiles_csv"];
    hyopts.compute_joint_histogram = bf["write_holder_joint_histogram_csv"];
    hyopts.n_threads               = ifs["n_threads"];
    if (bf["run_holder_hypsometry"] && !bf["run_holder_exponent"])
    {
        std::cerr << "\nFATAL: run_holder_hypsometry requires run_holder_exponent: true\n";
        return 1;
    }
    // As for the Holder estimator: the choice is always checked, the numeric
    // options only when the stage runs.
    try
    {
        hyopts.normalisation_choice = lsdtt::holder_hypsometry_normalisation_from_name(
            lsdtt::to_lower_ascii(sf["holder_hypsometry_normalisation_choice"]));
        if (bf["run_holder_hypsometry"])
            lsdtt::validate_holder_hypsometry_options(hyopts);
    }
    catch (const std::exception& e)
    {
        std::cerr << "\nFATAL: " << e.what() << "\n";
        return 1;
    }

    // Validate the optional spectral-slope band before any analysis. 0 (the
    // default) means unset: both 0 = no band fit; one 0 and the other not is
    // refused; when both are set they must form a valid band. Anything not 0
    // (negative, NaN) counts as set and is then refused by the validation.
    const double band_min_wavelength =
        static_cast<double>(ff["spectral_slope_min_wavelength_metres"]);
    const double band_max_wavelength =
        static_cast<double>(ff["spectral_slope_max_wavelength_metres"]);
    const bool band_min_set = (band_min_wavelength != 0.0);
    const bool band_max_set = (band_max_wavelength != 0.0);
    const bool run_band_fit = band_min_set || band_max_set;
    if (band_min_set != band_max_set)
    {
        std::cerr << "\nFATAL: spectral_slope_min_wavelength_metres and "
                     "spectral_slope_max_wavelength_metres must be set together: both > 0 "
                     "for a band fit, or both 0 (unset) for none (got "
                  << band_min_wavelength << " and " << band_max_wavelength << ")\n";
        return 1;
    }
    if (run_band_fit)
    {
        try
        {
            lsdtt::validate_spectral_slope_band(band_min_wavelength, band_max_wavelength);
        }
        catch (const std::exception& e)
        {
            std::cerr << "\nFATAL: " << e.what() << "\n";
            return 1;
        }
    }

    // Without the spectral analysis there must be something else to do, and the
    // band fit (which reads the observed spectrum) cannot run.
    if (!bf["run_spectral_analysis"])
    {
        if (run_band_fit)
        {
            std::cerr << "\nFATAL: spectral_slope_min_wavelength_metres and "
                         "spectral_slope_max_wavelength_metres need "
                         "run_spectral_analysis: true\n";
            return 1;
        }
        if (!bf["run_holder_exponent"] && !bf["run_valley_spacing"])
        {
            std::cerr << "\nFATAL: run_spectral_analysis is false and no other "
                         "analysis is switched on (run_holder_exponent, "
                         "run_valley_spacing)\n";
            return 1;
        }
    }

    std::cout << "Output format       : " << sf["write_output_format"] << "\n";
    std::cout << "Log bin width       : " << ff["spectral_log_bin_width"] << "\n";
    std::cout << "Background iterations: " << ifs["n_background_iterations"] << "\n";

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

    // 2D spectrum bearings: grid-relative unless bearings_relative_to_true_north.
    std::unique_ptr<lsdtt::lsdtt_grid_convergence> true_north;
    try
    {
        true_north = lsdtt::start_true_north_bearings(
            dem.get_meta(), bf["bearings_relative_to_true_north"], std::cout);
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: bearings_relative_to_true_north: " << e.what() << "\n";
        return 1;
    }

    // -------------------------------------------------------------------------
    // Hölder window radii in metres -> pixels. An exception to validating every
    // option before the DEM is read: the conversion needs the DEM's cell size
    // (x cell size; x and y must agree to 1e-4 relative). It runs before any
    // analysis, so a refusal leaves no outputs.
    // -------------------------------------------------------------------------
    double holder_cell_size = std::fabs(dem.get_meta().cell_size);
    if (bf["run_holder_exponent"] && holder_radii_in_metres)
    {
        try
        {
            holder_cell_size = lsdtt::holder_cell_size_metres(dem.get_meta());
            hopts.window_radii_pixels = lsdtt::holder_window_radii_from_metres(
                holder_min_radius_metres, holder_max_radius_metres,
                hopts.n_window_scales, holder_cell_size);
            (void)lsdtt::validate_holder_exponent_options(hopts);
        }
        catch (const std::exception& e)
        {
            std::cerr << "\nFATAL: " << e.what() << "\n";
            return 1;
        }
    }

    // -------------------------------------------------------------------------
    // Run spectral analysis
    // -------------------------------------------------------------------------
    std::cout << "\n--- Spectral analysis ---\n";

    lsdtt::lsdtt_spectral_analysis_options opts;
    opts.log_bin_width           = static_cast<double>(ff["spectral_log_bin_width"]);
    opts.n_background_iterations = ifs["n_background_iterations"];
    opts.background_seed         = ifs["background_seed"];
    opts.n_threads               = ifs["n_threads"];

    // -------------------------------------------------------------------------
    // Valley spacing. Independent of the full spectral analysis below, and cheap,
    // so it runs first and reports even if that fails.
    // -------------------------------------------------------------------------
    if (bf["run_valley_spacing"])
    {
        lsdtt::lsdtt_valley_spacing_options vopts;
        vopts.axis = (sf["valley_spacing_axis"] == "columns")
            ? lsdtt::lsdtt_valley_spacing_options::measurement_axis::along_columns
            : lsdtt::lsdtt_valley_spacing_options::measurement_axis::along_rows;
        vopts.margin_cells = ifs["valley_spacing_margin"];
        vopts.K = ff["valley_spacing_K"];
        vopts.D = ff["valley_spacing_D"];
        vopts.U = ff["valley_spacing_U"];
        vopts.m = ff["valley_spacing_area_exponent"];
        vopts.n = ff["valley_spacing_n"];
        vopts.n_threads = ifs["n_threads"];

        const lsdtt::lsdtt_valley_spacing_result vr =
            lsdtt::compute_valley_spacing(dem, vopts);

        std::cout << "\n--- Valley spacing ---\n";
        std::cout << "  Hillslope length (p90)  : " << vr.hillslope_length_p90_m
                  << " m   [mean " << vr.hillslope_length_mean_m
                  << " m ~ L/2, median " << vr.hillslope_length_median_m
                  << " m; " << vr.n_hillslope_cells
                  << " cells, distance transform]\n";
        std::cout << "  Convex half-width      : " << vr.convex_halfwidth_m
                  << " m  (wavelength " << vr.convex_wavelength_m << " m, from "
                  << vr.n_convex_runs << " runs)\n";
        std::cout << "  Spectral, power-weighted: " << vr.perron_wavelength_m
                  << " m  (" << vr.n_spectral_peaks << " peaks)\n";
        std::cout << "  Spectral, strongest peak: " << vr.peak_wavelength_m << " m\n";
        std::cout << "  Spectral exponent alpha : " << vr.spectral_exponent
                  << "  (predicted 2m-3 = " << vr.spectral_exponent_predicted << ")\n";
        std::cout << "  Valleys across domain   : " << vr.valleys_in_domain << "\n";
        if (vr.channelization_index > 0.0)
            std::cout << "  Channelization index CI : " << vr.channelization_index
                      << "  (critical "
                      << lsdtt::k_channelization_index_critical_low << "-"
                      << lsdtt::k_channelization_index_critical_high << ")\n";
        if (!vr.warning.empty())
            std::cerr << "\nWARNING: " << vr.warning << "\n\n";

        const std::string vpath = pp.make_output_path("_valley_spacing", ".csv");
        std::ofstream vf(vpath);
        if (vf)
        {
            vf << "quantity,value,units\n"
               << "hillslope_length," << vr.hillslope_length_p90_m << ",m\n"
               << "hillslope_length_mean," << vr.hillslope_length_mean_m << ",m\n"
               << "hillslope_length_median," << vr.hillslope_length_median_m << ",m\n"
               << "hillslope_length_p90," << vr.hillslope_length_p90_m << ",m\n"
               << "n_hillslope_cells," << vr.n_hillslope_cells << ",count\n"
               << "convex_halfwidth," << vr.convex_halfwidth_m << ",m\n"
               << "convex_wavelength," << vr.convex_wavelength_m << ",m\n"
               << "n_convex_runs," << vr.n_convex_runs << ",count\n"
               << "spectral_wavelength_power_weighted," << vr.perron_wavelength_m << ",m\n"
               << "spectral_wavelength_peak," << vr.peak_wavelength_m << ",m\n"
               << "n_spectral_peaks," << vr.n_spectral_peaks << ",count\n"
               << "spectral_exponent_alpha," << vr.spectral_exponent << ",-\n"
               << "spectral_exponent_predicted," << vr.spectral_exponent_predicted << ",-\n"
               << "channelization_index," << vr.channelization_index << ",-\n"
               << "valleys_in_domain," << vr.valleys_in_domain << ",count\n"
               << "domain_length," << vr.domain_length_m << ",m\n"
               << "spectrum_under_sampled," << (vr.spectrum_under_sampled ? 1 : 0) << ",bool\n";
            std::cout << "Wrote: " << vpath << "\n";
        }

        const std::string spath =
            pp.make_output_path("_valley_spacing_spectrum", ".csv");
        std::ofstream sfh(spath);
        if (sfh)
        {
            sfh << "frequency_cycles_per_m,wavelength_m,power\n";
            for (std::size_t k = 1; k < vr.frequency_cycles_per_m.size(); ++k)
                sfh << vr.frequency_cycles_per_m[k] << ","
                    << 1.0 / vr.frequency_cycles_per_m[k] << ","
                    << vr.power[k] << "\n";
            std::cout << "Wrote: " << spath << "\n";
        }
    }

    // -------------------------------------------------------------------------
    // Hölder exponent. Independent of the spectral analysis below, so it runs
    // first and reports even if that fails.
    // -------------------------------------------------------------------------
    if (bf["run_holder_exponent"])
    {
        const std::string estimator_name =
            lsdtt::holder_estimator_name(hopts.estimator_choice);
        std::cout << "\n--- Holder exponent (" << estimator_name << " estimator) ---\n";
        lsdtt::lsdtt_holder_exponent_result hr;
        try
        {
            hr = lsdtt::compute_holder_exponent(dem, hopts);
        }
        catch (const std::exception& e)
        {
            std::cerr << "Error computing the Holder exponent: " << e.what() << "\n";
            return 1;
        }

        const lsdtt::lsdtt_holder_exponent_diagnostics& hd = hr.diagnostics;
        // Radii in pixels and in metres (radius x the x cell size): comma
        // separated for the console and run summary, ';' separated for the CSV.
        std::ostringstream radii_text, radii_metres_text;
        std::ostringstream radii_csv, radii_metres_csv;
        for (std::size_t k = 0; k < hd.radii_pixels.size(); ++k)
        {
            const std::string metres = lsdtt::csv_number(
                static_cast<double>(hd.radii_pixels[k]) * holder_cell_size);
            radii_text        << (k ? "," : "") << hd.radii_pixels[k];
            radii_metres_text << (k ? "," : "") << metres;
            radii_csv         << (k ? ";" : "") << hd.radii_pixels[k];
            radii_metres_csv  << (k ? ";" : "") << metres;
        }
        std::ostringstream chain_text;
        for (std::size_t k = 0; k < hd.chain_radii_pixels.size(); ++k)
            chain_text << (k ? "," : "") << hd.chain_radii_pixels[k];

        std::cout << "  Window radii (pixels)   : " << radii_text.str() << "\n";
        std::cout << "  Window radii (metres)   : " << radii_metres_text.str() << "\n";
        if (holder_radii_in_metres)
            std::cout << "  Radii from              : holder_min/max_window_radius_metres ("
                      << lsdtt::csv_number(holder_min_radius_metres) << " to "
                      << lsdtt::csv_number(holder_max_radius_metres)
                      << " m at cell size " << lsdtt::csv_number(holder_cell_size)
                      << " m)\n";
        else
            std::cout << "  Radii from              : holder_min/max_window_radius_pixels\n";
        if (hd.chain_radii_pixels.size() != hd.radii_pixels.size())
            std::cout << "  Dilation chain (pixels) : " << chain_text.str()
                      << "  (intermediate radii not fitted)\n";
        std::cout << "  Boundary conditions     : " << hopts.boundary_conditions << "\n";
        std::cout << "  Cells with data         : " << hd.n_input_valid_cells << "\n";
        std::cout << "  Cells given alpha       : " << hd.n_alpha_cells
                  << "  (" << hd.n_full_mask_cells << " with all scales usable)\n";
        std::cout << "  Cells below the floor   : " << hd.n_below_floor_cells
                  << (hopts.estimator_choice ==
                              lsdtt::lsdtt_holder_exponent_options::estimator::second_difference
                          ? "  (planar: D <= floor at too many scales)\n"
                          : "  (flat: O <= floor at too many scales)\n");
        std::cout << "  Wall time               : " << hd.total_seconds << " s\n";

        lsdtt::lsdtt_run_record::add_provenance("holder_estimator_algorithm_choice",
                                                estimator_name);
        lsdtt::lsdtt_run_record::add_provenance("holder_window_radii_pixels",
                                                radii_text.str());
        lsdtt::lsdtt_run_record::add_provenance("holder_window_radii_metres",
                                                radii_metres_text.str());
        if (holder_radii_in_metres)
        {
            lsdtt::lsdtt_run_record::add_provenance(
                "holder_min_window_radius_metres",
                lsdtt::csv_number(holder_min_radius_metres));
            lsdtt::lsdtt_run_record::add_provenance(
                "holder_max_window_radius_metres",
                lsdtt::csv_number(holder_max_radius_metres));
        }
        lsdtt::lsdtt_run_record::add_provenance("holder_n_alpha_cells",
                                                std::to_string(hd.n_alpha_cells));
        lsdtt::lsdtt_run_record::add_provenance("holder_n_below_floor_cells",
                                                std::to_string(hd.n_below_floor_cells));

        if (bf["write_holder_exponent_raster"])
        {
            const std::string o = pp.make_output_path("_holder_exponent" + output_ext);
            std::cout << "Writing: " << o << "\n";
            try
            {
                loader.write_full(hr.holder_exponent.get_data(),
                                  hr.holder_exponent.get_meta(), o, out_fmt);
            }
            catch (const std::exception& e)
            {
                std::cerr << "Error writing " << o << ": " << e.what() << "\n";
                return 1;
            }
        }
        if (bf["write_holder_fit_r2_raster"])
        {
            const std::string o = pp.make_output_path("_holder_fit_r2" + output_ext);
            std::cout << "Writing: " << o << "\n";
            try
            {
                loader.write_full(hr.fit_r2.get_data(), hr.fit_r2.get_meta(),
                                  o, out_fmt);
            }
            catch (const std::exception& e)
            {
                std::cerr << "Error writing " << o << ": " << e.what() << "\n";
                return 1;
            }
        }
        if (bf["write_holder_planar_mask_raster"])
        {
            // Byte raster: 0/1, with 255 as nodata where the DEM is nodata.
            lsdtt::lsdtt_raster_meta pm_meta = hr.below_floor_mask.get_meta();
            pm_meta.no_data_value = 255.0;
            std::vector<float> pm(hr.below_floor_mask.get_data());
            const std::vector<std::uint8_t>& pm_mask = hr.below_floor_mask.get_mask();
            for (std::size_t i = 0; i < pm.size(); ++i)
                if (pm_mask[i] == 0) pm[i] = 255.0f;
            const std::string o = pp.make_output_path("_holder_planar_mask" + output_ext);
            std::cout << "Writing: " << o << "\n";
            try
            {
                loader.write_full(pm, pm_meta, o, out_fmt,
                                  lsdtt::lsdtt_pixel_type::uint8);
            }
            catch (const std::exception& e)
            {
                std::cerr << "Error writing " << o << ": " << e.what() << "\n";
                return 1;
            }
        }

        // ---------------------------------------------------------------------
        // Hölder-conditioned hypsometry over the whole DEM, from the alpha
        // raster just computed.
        // ---------------------------------------------------------------------
        if (bf["run_holder_hypsometry"])
        {
            const std::string norm_name =
                lsdtt::holder_hypsometry_normalisation_name(hyopts.normalisation_choice);
            const bool percentile_norm = hyopts.normalisation_choice ==
                lsdtt::lsdtt_holder_hypsometry_options::normalisation::percentile;
            std::cout << "\n--- Holder-conditioned hypsometry ---\n";
            lsdtt::lsdtt_holder_hypsometry_result hy;
            try
            {
                hy = lsdtt::compute_holder_hypsometry(dem, hr.holder_exponent, {}, hyopts);
            }
            catch (const std::exception& e)
            {
                std::cerr << "Error computing the Holder hypsometry: " << e.what() << "\n";
                return 1;
            }

            // Every below-floor cell has data and a nodata alpha, so it is among
            // the alpha exclusions; the rest are edge or nodata windows.
            const std::int64_t n_below_floor = hd.n_below_floor_cells;
            const std::int64_t n_alpha_other = hy.n_excluded_alpha_invalid - n_below_floor;
            const char* floor_kind =
                (hopts.estimator_choice ==
                 lsdtt::lsdtt_holder_exponent_options::estimator::second_difference)
                    ? "planar" : "flat";

            std::cout << "  Cells used              : " << hy.n_cells << "\n";
            std::cout << "  Excluded, DEM nodata    : " << hy.n_excluded_z_invalid << "\n";
            std::cout << "  Excluded, alpha below the floor (" << floor_kind << "): "
                      << n_below_floor << "\n";
            std::cout << "  Excluded, alpha nodata (edge or nodata windows): "
                      << n_alpha_other << "\n";
            if (!hy.valid)
            {
                std::cerr << "\nError: Holder hypsometry cannot be computed on this DEM: "
                          << hy.message << "\n";
                return 1;
            }
            std::cout << "  Normalisation           : " << norm_name;
            if (percentile_norm)
                std::cout << " (percentiles " << hyopts.min_percentile << " to "
                          << hyopts.max_percentile << ")";
            std::cout << "\n";
            std::cout << "  z bounds                : " << hy.z_lower_bound << " to "
                      << hy.z_upper_bound << "\n";
            std::cout << "  alpha bounds            : " << hy.alpha_lower_bound << " to "
                      << hy.alpha_upper_bound << "\n";
            std::cout << "  Bands                   : " << hy.n_bands
                      << (hy.n_bands_automatic ? "  (automatic)" : "") << "\n";
            std::cout << "  I_hyp, I_alpha          : " << hy.I_hyp << ", " << hy.I_alpha << "\n";
            const auto print_profile = [](const char* label,
                                          const lsdtt::lsdtt_holder_hypsometry_profile& p)
            {
                std::cout << "  " << label << " residual sd " << p.residual_sd
                          << ", skewness " << p.residual_skewness
                          << ", excess kurtosis " << p.residual_excess_kurtosis
                          << ", theta " << p.theta
                          << "; single-value bands " << p.n_single_value_bands << "\n";
            };
            print_profile("I_hyp|alpha*  :", hy.hyp_given_alpha);
            print_profile("I_alpha|z*    :", hy.alpha_given_z);
            std::cout << "  Wall time               : " << hy.total_seconds << " s\n";

            using lsdtt::csv_number;
            lsdtt::lsdtt_run_record::add_provenance("holder_hypsometry_normalisation_choice",
                                                    norm_name);
            lsdtt::lsdtt_run_record::add_provenance("holder_hypsometry_n_cells",
                                                    std::to_string(hy.n_cells));
            lsdtt::lsdtt_run_record::add_provenance("holder_hypsometry_n_bands",
                                                    std::to_string(hy.n_bands));
            lsdtt::lsdtt_run_record::add_provenance("holder_hypsometry_I_hyp",
                                                    csv_number(hy.I_hyp));
            lsdtt::lsdtt_run_record::add_provenance("holder_hypsometry_I_alpha",
                                                    csv_number(hy.I_alpha));
            lsdtt::lsdtt_run_record::add_provenance("holder_hypsometry_hyp_residual_sd",
                                                    csv_number(hy.hyp_given_alpha.residual_sd));
            lsdtt::lsdtt_run_record::add_provenance("holder_hypsometry_hyp_theta",
                                                    csv_number(hy.hyp_given_alpha.theta));
            lsdtt::lsdtt_run_record::add_provenance("holder_hypsometry_alpha_residual_sd",
                                                    csv_number(hy.alpha_given_z.residual_sd));
            lsdtt::lsdtt_run_record::add_provenance("holder_hypsometry_alpha_theta",
                                                    csv_number(hy.alpha_given_z.theta));

            // Summary: header and one row.
            {
                const std::string o = pp.make_output_path("_holder_hypsometry", ".csv");
                std::ofstream f(o);
                if (!f)
                {
                    std::cerr << "Error writing " << o << "\n";
                    return 1;
                }
                const auto& ha = hy.hyp_given_alpha;
                const auto& az = hy.alpha_given_z;
                f << "estimator,normalisation_choice,min_percentile,max_percentile,"
                     "z_lower_bound,z_upper_bound,alpha_lower_bound,alpha_upper_bound,"
                     "n_cells,n_excluded_dem_nodata,n_excluded_alpha_below_floor,"
                     "n_excluded_alpha_other,n_bands,I_hyp,I_alpha,"
                     "hyp_residual_sd,hyp_residual_skewness,hyp_residual_excess_kurtosis,"
                     "hyp_theta,alpha_residual_sd,alpha_residual_skewness,"
                     "alpha_residual_excess_kurtosis,alpha_theta,"
                     "n_single_value_alpha_bands,n_single_value_z_bands,"
                     "holder_window_radii_pixels,holder_window_radii_metres\n";
                f << estimator_name << "," << norm_name << ","
                  << (percentile_norm ? csv_number(hyopts.min_percentile) : "") << ","
                  << (percentile_norm ? csv_number(hyopts.max_percentile) : "") << ","
                  << csv_number(hy.z_lower_bound) << "," << csv_number(hy.z_upper_bound) << ","
                  << csv_number(hy.alpha_lower_bound) << ","
                  << csv_number(hy.alpha_upper_bound) << ","
                  << hy.n_cells << "," << hy.n_excluded_z_invalid << ","
                  << n_below_floor << "," << n_alpha_other << "," << hy.n_bands << ","
                  << csv_number(hy.I_hyp) << "," << csv_number(hy.I_alpha) << ","
                  << csv_number(ha.residual_sd) << "," << csv_number(ha.residual_skewness) << ","
                  << csv_number(ha.residual_excess_kurtosis) << "," << csv_number(ha.theta) << ","
                  << csv_number(az.residual_sd) << "," << csv_number(az.residual_skewness) << ","
                  << csv_number(az.residual_excess_kurtosis) << "," << csv_number(az.theta) << ","
                  << ha.n_single_value_bands << "," << az.n_single_value_bands << ","
                  << radii_csv.str() << "," << radii_metres_csv.str() << "\n";
                std::cout << "Wrote: " << o << "\n";
            }

            if (bf["write_holder_hypsometry_profiles_csv"])
            {
                const std::string o =
                    pp.make_output_path("_holder_hypsometry_profiles", ".csv");
                std::ofstream f(o);
                if (!f)
                {
                    std::cerr << "Error writing " << o << "\n";
                    return 1;
                }
                f << "profile,band_index,band_median,band_mean,n_cells\n";
                const auto write_profile = [&f](const char* name,
                                                const lsdtt::lsdtt_holder_hypsometry_profile& p)
                {
                    for (std::size_t b = 0; b < p.band_mean.size(); ++b)
                        f << name << "," << b << "," << csv_number(p.band_median[b]) << ","
                          << csv_number(p.band_mean[b]) << "," << p.band_n_cells[b] << "\n";
                };
                write_profile("hyp_given_alpha", hy.hyp_given_alpha);
                write_profile("alpha_given_z", hy.alpha_given_z);
                std::cout << "Wrote: " << o << "\n";
            }

            if (bf["write_holder_joint_histogram_csv"])
            {
                const std::string o = pp.make_output_path("_holder_joint_histogram", ".csv");
                std::ofstream f(o);
                if (!f)
                {
                    std::cerr << "Error writing " << o << "\n";
                    return 1;
                }
                f << "alpha_bin_index,z_bin_index,alpha_star_lower,alpha_star_upper,"
                     "z_star_lower,z_star_upper,n_cells\n";
                const std::size_t nbin = static_cast<std::size_t>(hy.joint_histogram_bins);
                for (std::size_t ia = 0; ia < nbin; ++ia)
                    for (std::size_t iz = 0; iz < nbin; ++iz)
                        f << ia << "," << iz << ","
                          << csv_number(hy.joint_alpha_edges[ia]) << ","
                          << csv_number(hy.joint_alpha_edges[ia + 1]) << ","
                          << csv_number(hy.joint_z_edges[iz]) << ","
                          << csv_number(hy.joint_z_edges[iz + 1]) << ","
                          << hy.joint_counts[ia * nbin + iz] << "\n";
                std::cout << "Wrote: " << o << "\n";
            }
        }
    }

    if (!bf["run_spectral_analysis"])
    {
        std::cout << "\nrun_spectral_analysis is false: periodogram, background "
                     "spectrum and spectral outputs skipped.\n";
        lsdtt::lsdtt_run_record::add_provenance("run_spectral_analysis", "false");
        return run_record.succeed();
    }

    lsdtt::lsdtt_spectral_analysis_result result;
    try
    {
        result = lsdtt::full_spectral_analysis(dem, opts);
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error running spectral analysis: " << e.what() << "\n";
        return 1;
    }

    std::cout << "Rollover frequency : " << result.rollover_frequency << " cycles/m\n";
    if (result.rollover_frequency > 0.0)
    {
        std::cout << "Rollover wavelength: "
                  << 1.0 / result.rollover_frequency << " m\n";
    }
    std::cout << "Rollover beta      : " << result.rollover_beta << "\n";
    std::cout << "Sub-rollover beta  : " << result.sub_rollover_beta << "\n";

    // H and D_f from each beta (self-affine surface: H = (beta - 2)/2,
    // D_f = 3 - H), reported as computed; values outside H in (0, 1) say the
    // spectrum is not self-affine over the fitted range. sub_rollover_beta is
    // the background exponent, which falls back to rollover_beta or 2 when the
    // sub-rollover fit is unusable; the source says which.
    const double rollover_hurst =
        lsdtt::spectral_hurst_from_beta(result.rollover_beta);
    const double rollover_fractal_dimension =
        lsdtt::spectral_fractal_dimension_from_beta(result.rollover_beta);
    const double sub_rollover_hurst =
        lsdtt::spectral_hurst_from_beta(result.sub_rollover_beta);
    const double sub_rollover_fractal_dimension =
        lsdtt::spectral_fractal_dimension_from_beta(result.sub_rollover_beta);
    const std::string sub_rollover_source =
        lsdtt::spectral_sub_rollover_beta_source_name(result.sub_rollover_beta_source);
    std::cout << "Sub-rollover beta source: " << sub_rollover_source << "\n";
    std::cout << "Rollover H, D_f    : " << rollover_hurst << ", "
              << rollover_fractal_dimension
              << "  (self-affine: H = (beta - 2)/2, D_f = 3 - H)\n";
    std::cout << "Sub-rollover H, D_f: " << sub_rollover_hurst << ", "
              << sub_rollover_fractal_dimension << "\n";

    // Numbers are formatted as in the CSV outputs, so the run summary and
    // _significant_frequencies.csv carry the same text.
    const auto num_text = [](double v)
    {
        std::ostringstream os;
        os << v;
        return os.str();
    };
    lsdtt::lsdtt_run_record::add_provenance("rollover_beta", num_text(result.rollover_beta));
    lsdtt::lsdtt_run_record::add_provenance("rollover_hurst_exponent", num_text(rollover_hurst));
    lsdtt::lsdtt_run_record::add_provenance("rollover_fractal_dimension",
                                            num_text(rollover_fractal_dimension));
    lsdtt::lsdtt_run_record::add_provenance("sub_rollover_beta", num_text(result.sub_rollover_beta));
    lsdtt::lsdtt_run_record::add_provenance("sub_rollover_beta_source", sub_rollover_source);
    lsdtt::lsdtt_run_record::add_provenance("sub_rollover_hurst_exponent",
                                            num_text(sub_rollover_hurst));
    lsdtt::lsdtt_run_record::add_provenance("sub_rollover_fractal_dimension",
                                            num_text(sub_rollover_fractal_dimension));

    // Optional spectral-slope fit over a wavelength band, on the log-binned
    // observed radial PSD (the rows of _radial_spectrum.csv).
    lsdtt::lsdtt_spectral_band_fit_result band_fit;
    std::vector<std::pair<std::string, std::string>> band_fit_items;
    if (run_band_fit)
    {
        band_fit = lsdtt::fit_spectral_slope_in_wavelength_band(
            result.binned, band_min_wavelength, band_max_wavelength);

        std::cout << "\n--- Spectral slope over a wavelength band ---\n";
        std::cout << "  Band requested      : " << band_fit.min_wavelength_metres
                  << " to " << band_fit.max_wavelength_metres << " m\n";
        std::cout << "  Bins in band        : " << band_fit.n_bins << "\n";
        std::cout << "  Wavelengths covered : " << band_fit.min_wavelength_used
                  << " to " << band_fit.max_wavelength_used << " m\n";
        std::cout << "  Frequencies covered : " << band_fit.min_frequency_used
                  << " to " << band_fit.max_frequency_used << " cycles/m\n";
        std::cout << "  Band beta           : " << band_fit.beta
                  << " +- " << band_fit.beta_standard_error
                  << " (standard error), r^2 " << band_fit.r_squared << "\n";
        std::cout << "  Band H, D_f         : " << band_fit.hurst_exponent << ", "
                  << band_fit.fractal_dimension << "\n";
        if (band_fit.n_bins < lsdtt::k_spectral_band_fit_min_bins)
        {
            std::cerr << "\nWARNING: only " << band_fit.n_bins
                      << " radial-spectrum bin(s) have a wavelength between "
                      << band_fit.min_wavelength_metres << " and "
                      << band_fit.max_wavelength_metres << " m; the band fit needs "
                      << lsdtt::k_spectral_band_fit_min_bins
                      << ", so its values are NaN. Widen the band or reduce "
                         "spectral_log_bin_width.\n\n";
        }

        band_fit_items = {
            {"spectral_slope_min_wavelength_metres", num_text(band_fit.min_wavelength_metres)},
            {"spectral_slope_max_wavelength_metres", num_text(band_fit.max_wavelength_metres)},
            {"spectral_slope_band_n_bins", std::to_string(band_fit.n_bins)},
            {"spectral_slope_band_min_wavelength_used_m", num_text(band_fit.min_wavelength_used)},
            {"spectral_slope_band_max_wavelength_used_m", num_text(band_fit.max_wavelength_used)},
            {"spectral_slope_band_min_frequency_used_cycles_per_m", num_text(band_fit.min_frequency_used)},
            {"spectral_slope_band_max_frequency_used_cycles_per_m", num_text(band_fit.max_frequency_used)},
            {"spectral_slope_band_beta", num_text(band_fit.beta)},
            {"spectral_slope_band_beta_standard_error", num_text(band_fit.beta_standard_error)},
            {"spectral_slope_band_r_squared", num_text(band_fit.r_squared)},
            {"spectral_slope_band_hurst_exponent", num_text(band_fit.hurst_exponent)},
            {"spectral_slope_band_fractal_dimension", num_text(band_fit.fractal_dimension)},
        };
        for (const auto& item : band_fit_items)
            lsdtt::lsdtt_run_record::add_provenance(item.first, item.second);
    }

    // -------------------------------------------------------------------------
    // Step 1 - 2D PSD rasters
    //
    // The 2D PSD is stored fftshift-ed: zero frequency (DC) is at
    // row = padded_rows/2, col = padded_cols/2 (integer division).
    //
    // Coordinate convention:
    //   - Raster pixel width = dfx and height = dfy (cycles/m); they differ
    //     when the padded grid is not square.
    //   - Origin is set so that the DC pixel centre is at (0, 0) in the
    //     output coordinate system (units: cycles/m).
    //   - x increases to the right  (positive = eastward spatial frequency).
    //   - y increases upward (positive = northward spatial frequency). Row 0
    //     of the fftshift-ed array has the most negative ROW-direction
    //     frequency; rows run southward, so that is the most NORTHWARD
    //     frequency, and GDAL draws row 0 at the top. The raster is therefore
    //     north-up as written, consistent with the bearings in
    //     _significant_frequencies_2d.csv (checked on real tiles, 2026-10-21).
    //
    // To confirm the origin is correct: the DC pixel should appear at
    // coordinate (0, 0) when opened in a GIS tool.
    // -------------------------------------------------------------------------
    if (bf["write_2d_spectrum_rasters"])
    {
        std::cout << "\n--- Writing 2D spectrum ---\n";
        std::cout << "  Units: cycles/m (both axes). DC centred at (0, 0).\n";

        // Pixel width dfx and height dfy (cycles/m). The padding rounds each
        // axis to its own power of two, so when padded_rows != padded_cols
        // the two spacings differ even though the input pixels are square
        // (dfy = dfx * padded_cols / padded_rows). The raster is written with
        // a separate pixel height (cell_size_y), so both axes are exact.
        const double cell_x = result.dfx;
        const double cell_y = result.dfy;

        // Origin so that the DC pixel centre (row padded_rows/2, col
        // padded_cols/2) maps to coordinate (0, 0).
        // Derivation: pixel centre at row r = y_min + (n_rows - r - 0.5)*dfy
        // Setting r = padded_rows/2 -> y_min = (padded_rows/2 + 0.5 - padded_rows)*dfy
        lsdtt::lsdtt_raster_meta freq_meta;
        freq_meta.n_rows        = result.padded_rows;
        freq_meta.n_cols        = result.padded_cols;
        freq_meta.cell_size     = cell_x;
        freq_meta.cell_size_y   = cell_y;
        freq_meta.x_min         = -(result.padded_cols / 2 + 0.5) * cell_x;
        freq_meta.y_min         = (result.padded_rows / 2 + 0.5 - result.padded_rows)
                                   * cell_y;
        freq_meta.no_data_value = -9999.0;

        try
        {
            const std::string o = pp.make_output_path( "_psd_2d" + output_ext);
            std::cout << "Writing: " << o << "\n";
            loader.write_full(
                result.psd_2d.get_vector(),
                freq_meta,
                o,
                out_fmt
            );
        }
        catch (const std::exception& e)
        {
            std::cerr << "Warning: failed to write _psd_2d" << output_ext
                      << ": " << e.what() << "\n";
        }

        try
        {
            const std::string o = pp.make_output_path( "_background_psd_2d" + output_ext);
            std::cout << "Writing: " << o << "\n";
            loader.write_full(
                result.background_psd_2d.get_vector(),
                freq_meta,
                o,
                out_fmt
            );
        }
        catch (const std::exception& e)
        {
            std::cerr << "Warning: failed to write _background_psd_2d"
                      << output_ext << ": " << e.what() << "\n";
        }
    }

    // -------------------------------------------------------------------------
    // Step 2 - Radial spectrum CSV
    // -------------------------------------------------------------------------
    if (bf["write_radial_spectrum"])
    {
        std::cout << "\n--- Writing radial spectrum ---\n";

        try
        {
            const std::string o = pp.make_output_path( "_radial_spectrum.csv");
            std::cout << "Writing: " << o << "\n";

            std::ofstream ofs(o);
            if (!ofs)
            {
                throw std::runtime_error("Cannot open file for writing: " + o);
            }

            // frequency: cycles/m   wavelength: m
            // psd/background_psd: input units^2 per DFT cell (m^2 for elevation)
            // normalised_psd: dimensionless (psd / background_psd)
            // beta_by_bin: spectral slope estimate from rollover-fit suffix regression
            // r_sq_by_bin: R^2 of that regression
            // hurst_exponent_by_bin, fractal_dimension_by_bin: H = (beta - 2)/2
            //   and D_f = 3 - H from beta_by_bin (self-affine surface)
            ofs << "frequency_cycles_per_m,wavelength_m,psd,background_psd,"
                   "normalised_psd,beta_by_bin,r_sq_by_bin,"
                   "hurst_exponent_by_bin,fractal_dimension_by_bin\n";

            const std::size_t n = result.binned.frequency.size();
            for (std::size_t i = 0; i < n; ++i)
            {
                ofs << result.binned.frequency[i]      << ","
                    << result.binned.wavelength[i]     << ","
                    << result.binned.psd[i]            << ","
                    << result.binned.background_psd[i] << ","
                    << result.binned.normalised_psd[i] << ","
                    << result.binned.beta_by_bin[i]    << ","
                    << result.binned.r_sq_by_bin[i]    << ","
                    << lsdtt::spectral_hurst_from_beta(result.binned.beta_by_bin[i]) << ","
                    << lsdtt::spectral_fractal_dimension_from_beta(
                           result.binned.beta_by_bin[i]) << "\n";
            }
        }
        catch (const std::exception& e)
        {
            std::cerr << "Warning: failed to write radial spectrum: "
                      << e.what() << "\n";
        }
    }

    // -------------------------------------------------------------------------
    // Step 3 - Significant frequencies CSV
    // -------------------------------------------------------------------------
    if (bf["write_significant_frequencies"])
    {
        std::cout << "\n--- Writing significant frequencies ---\n";

        try
        {
            const std::string o = pp.make_output_path( "_significant_frequencies.csv");
            std::cout << "Writing: " << o << "\n";

            std::ofstream ofs(o);
            if (!ofs)
            {
                throw std::runtime_error("Cannot open file for writing: " + o);
            }

            // Rollover summary header
            // rollover_frequency: cycles/m   rollover_beta: spectral slope
            ofs << "# rollover_frequency_cycles_per_m," << result.rollover_frequency << "\n";
            ofs << "# rollover_wavelength_m,";
            if (result.rollover_frequency > 0.0)
                ofs << 1.0 / result.rollover_frequency;
            else
                ofs << "inf";
            ofs << "\n";
            ofs << "# rollover_beta," << result.rollover_beta << "\n";
            ofs << "# sub_rollover_beta," << result.sub_rollover_beta << "\n";

            // Chi-squared 95% CI threshold (constant, = 0.5 * 5.991)
            static const double norm_ci95 = 2.9955;

            std::vector<std::size_t> significant;
            for (std::size_t i = 0; i < result.binned.frequency.size(); ++i)
            {
                if (result.binned.normalised_psd[i] > norm_ci95)
                    significant.push_back(i);
            }
            ofs << "# normalised_psd_threshold," << norm_ci95 << "\n";
            ofs << "# n_significant_frequencies," << significant.size() << "\n";

            // H and D_f from the rollover and sub-rollover beta, where the
            // sub-rollover beta came from, and the optional band fit. Added
            // after the original lines so their text and order are unchanged.
            ofs << "# rollover_hurst_exponent," << rollover_hurst << "\n";
            ofs << "# rollover_fractal_dimension," << rollover_fractal_dimension << "\n";
            ofs << "# sub_rollover_beta_source," << sub_rollover_source << "\n";
            ofs << "# sub_rollover_hurst_exponent," << sub_rollover_hurst << "\n";
            ofs << "# sub_rollover_fractal_dimension,"
                << sub_rollover_fractal_dimension << "\n";
            for (const auto& item : band_fit_items)
                ofs << "# " << item.first << "," << item.second << "\n";

            // frequency: cycles/m   wavelength: m
            ofs << "frequency_cycles_per_m,wavelength_m,normalised_psd\n";
            for (const std::size_t i : significant)
            {
                ofs << result.binned.frequency[i]      << ","
                    << result.binned.wavelength[i]     << ","
                    << result.binned.normalised_psd[i] << "\n";
            }
            // Say so explicitly: an empty table otherwise looks like a failed run.
            if (significant.empty())
            {
                ofs << "# No significant frequencies were found in this raster: no bin of "
                       "the radial spectrum exceeded the normalised PSD threshold of "
                    << norm_ci95 << " (95% confidence). This is a valid result, not an error.\n";
            }
            std::cout << "  " << significant.size()
                      << " radial bins above normalised PSD " << norm_ci95 << "\n";
        }
        catch (const std::exception& e)
        {
            std::cerr << "Warning: failed to write significant frequencies: "
                      << e.what() << "\n";
        }
    }

    // -------------------------------------------------------------------------
    // Step 4 - Significant 2D spectrum cells, with bearings
    // -------------------------------------------------------------------------
    if (bf["write_significant_frequencies_2d"])
    {
        std::cout << "\n--- Writing significant 2D frequencies ---\n";

        try
        {
            const double confidence = sig2d_confidence;
            const double threshold  = sig2d_threshold;
            const lsdtt::lsdtt_spectral_significant_2d sig =
                lsdtt::find_significant_frequencies_2d(result, threshold);

            const std::string o =
                pp.make_output_path("_significant_frequencies_2d.csv");
            std::cout << "Writing: " << o << "  (" << sig.frequency.size()
                      << " cells above normalised PSD " << threshold << ")\n";

            std::ofstream ofs(o);
            if (!ofs)
            {
                throw std::runtime_error("Cannot open file for writing: " + o);
            }

            ofs << "# confidence," << confidence << "\n";
            ofs << "# normalised_psd_threshold," << threshold << "\n";
            ofs << "# background_seed,"
                << (ifs["background_seed"] >= 0 ? ifs["background_seed"] : 1000)
                << "\n";
            ofs << "# n_background_iterations," << ifs["n_background_iterations"] << "\n";
            ofs << "# n_significant_frequencies," << sig.frequency.size() << "\n";

            // The spectrum has no location: one convergence, at the grid centre.
            double convergence = 0.0;
            if (true_north)
            {
                const lsdtt::lsdtt_raster_meta& m = dem.get_meta();
                convergence = true_north->degrees_at(0.5 * (m.x_min + m.x_max()),
                                                     0.5 * (m.y_min + m.y_max()));
                ofs << "# bearings_relative_to_true_north,true\n";
                ofs << "# grid_convergence_deg_at_grid_centre," << convergence << "\n";
            }

            // bearing: wave-vector direction clockwise from grid north (true
            // north when converted)
            // frequency: cycles/m   wavelength: m
            ofs << "bearing_rad,bearing_deg,frequency_cycles_per_m,wavelength_m,"
                   "normalised_psd\n";
            for (std::size_t i = 0; i < sig.frequency.size(); ++i)
            {
                const double b_rad = true_north
                    ? lsdtt::grid_angle_to_true_north(
                          sig.bearing_rad[i], lsdtt::lsdtt_angle_kind::bearing_radians, convergence)
                    : sig.bearing_rad[i];
                const double b_deg = true_north
                    ? lsdtt::grid_angle_to_true_north(
                          sig.bearing_deg[i], lsdtt::lsdtt_angle_kind::bearing_degrees, convergence)
                    : sig.bearing_deg[i];
                ofs << b_rad    << ","
                    << b_deg    << ","
                    << sig.frequency[i]      << ","
                    << sig.wavelength[i]     << ","
                    << sig.normalised_psd[i] << "\n";
            }
            // Say so explicitly: an empty table otherwise looks like a failed run.
            if (sig.frequency.empty())
            {
                ofs << "# No significant frequencies were found in this raster: no cell of "
                       "the 2D spectrum exceeded the normalised PSD threshold of "
                    << threshold << " (confidence " << confidence
                    << "). This is a valid result, not an error.\n";
            }
        }
        catch (const std::exception& e)
        {
            std::cerr << "Warning: failed to write significant 2D frequencies: "
                      << e.what() << "\n";
        }
    }

    std::cout << "\nDone.\n";
    pp.print_help(help_map, pp.get_write_fname() + "_README",
                  k_status, k_citation);
    pp.print_parameters();
    return run_record.succeed();
}
