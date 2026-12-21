// lsdtt_chi_steady_state_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Steady-state score of a basin's channel network in chi-elevation space,
// across an m/n sweep (the gauged-basin survey, lsdtt-chi-analysis).
//
// CRITERION. A basin at steady state under uniform uplift and erodibility has
// its WHOLE channel network, trunk and tributaries, on one straight line
//
//   z = z_outlet + k_sn chi,      chi = 0 at the outlet.
//
// The score is the R^2 of that line. There is no disorder metric, no
// bootstrap and no inversion: a transient or lithologically mixed basin is
// meant to score low, not to be explained.
//
// PER m/n (the sweep table, one row per basin x m/n). Chi comes from
// get_chi_from_outlet_zero_base_threshold (lsdtt_chi_extraction_cpu), so it
// is the same trapezoidal integral, A0 and channel set as every other chi
// output. Nodes: every channel node of the basin (contributing pixels >=
// the threshold), the outlet included. Elevations from the routed DEM.
//
//   r2_linear, k_sn_linear  least squares THROUGH THE OUTLET,
//                           z - z_outlet = k_sn chi
//                           (compute_linear_regression_through_origin).
//                           R^2 = 1 - SS_res / SS_tot with SS_tot about the
//                           mean of z - z_outlet: the definition of
//                           chi_z_r_squared in the erodibility calibration, so
//                           the two agree at a shared m/n. It can be negative;
//                           it is kept.
//   r2_free_intercept       ordinary least squares z = a + k chi
//                           (compute_linear_regression), written alongside.
//   r2_linear_upper         the UPPER NETWORK: the nodes with
//                           chi > upper_network_fraction * chi_max (default
//                           0.1: the lowest 10 % of the chi range removed, plan
//                           D8), scored with the FREE-INTERCEPT fit. A line
//                           through the outlet makes no sense once the reach
//                           next to the outlet is dropped: the upper network's
//                           own base is not at z_outlet. (Orchestrator decision
//                           2026-12-10, flagged to Simon.) The column keeps the
//                           name r2_linear_upper because it is the upper
//                           network's linearity score.
//
// PER BASIN (the summary):
//
//   mn_best                 the m/n of the highest r2_linear; ties go to the
//                           lower m/n. NaN r2 values are skipped.
//   r2_linear_best, ksn_best, rmse_linear_best at mn_best.
//   nrmse_linear_best       rmse / channel relief, relief = max z - z_outlet
//                           over the channel nodes.
//   mn_near_best_min/max    the smallest and largest m/n whose r2_linear >=
//                           r2_linear_best - near_best_tolerance (default
//                           0.01). The set need not be contiguous; its count
//                           is n_mn_near_best.
//   mn_at_sweep_edge        mn_best is the smallest or largest m/n swept.
//   r2_linear_at_reference_mn  r2_linear at reference_m_over_n (0.45),
//                           computed with one extra extraction when that
//                           value is not in the sweep.
//   r2_free_intercept_at_mn_best
//   max_abs_residual_over_relief  largest |residual| of the through-outlet
//                           fit at mn_best / relief (no fit parameter: a
//                           detector-free knickpoint check).
//   mn_best_upper, r2_linear_best_upper, ksn_best_upper  the same selection
//                           on r2_linear_upper.
//   n_channel_nodes, n_sources (channel heads: nodes no other channel node
//                           drains into).
//
// SHAPE OF THE MISFIT (at mn_best, residuals of the through-outlet fit). R^2
// says how large the misfit is, not whether the profile is bent or only lumpy.
// The residuals are averaged in misfit_bins bins of equal chi width over
// [0, chi_max]; empty bins are skipped.
//
//   durbin_watson           Durbin-Watson statistic of the bin means, minus
//                           their average, taken in order of chi. Low: the
//                           misfit changes smoothly along chi (a bend).
//                           Higher: it goes up and down (lumps). Computed on
//                           bins because neighbouring channel pixels have
//                           almost equal residuals, so the pixel-by-pixel
//                           statistic is near 0 for every basin.
//   durbin_watson_trunk     the same on the trunk's nodes alone, same bins.
//   bend_share              the fraction (0 to 1) of the residual variance that
//                           the whole network shares at the same chi: the
//                           node-weighted variance of the bin means over the
//                           variance of the residuals (eta^2). Low when
//                           tributaries scatter about a straight average; high
//                           when trunk and tributaries bend together. It does
//                           not separate lumps from tributaries that fan out
//                           at different steepnesses: R^2 falls for the latter.
//
// All three are NaN with fewer than 3 occupied bins or no misfit. They are
// reported, not judged: no threshold is applied here.
//
// TRUNK. From the outlet upstream, the donor channel node with the most
// contributing pixels (ties: the lower flat index).
//
// NETWORK POINTS (keep_network_points = true). Every channel node at mn_best
// with its elevation, the fitted line and the residual, and the binned means,
// for chi-elevation and residual plots.
//
// NO SEGMENT FITTING AND NO KNICKPOINT DETECTION (plan D31). A knickpoint, a
// lithological contrast or a transient wave shows up only as a low r2_linear
// (and in max_abs_residual_over_relief); the score does not try to locate or
// explain it.
//
// Rows are keyed by basin_index (the position in the outlet list) and
// outlet_flat; the CLI joins them to sample ids. A basin that cannot be scored
// (outlet below the threshold, fewer than 2 channel nodes, a DEM value that is
// not finite, ...) gets a summary row with a status other than "ok", NaN
// scores and no sweep rows; it never throws. Bad options, or a DEM not on the
// flow grid, throw
// std::invalid_argument.
//
// GDAL-free; the CSV writers use std::ofstream.
// -----------------------------------------------------------------------------

#pragma once

#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <limits>
#include <string>
#include <vector>

#include "../core/lsdtt_flow_base.hpp"
#include "lsdtt_raster_cpu.hpp"

namespace lsdtt
{

// The D20 sweep: 0.1 to 1.0 in steps of 0.025 (37 values), each computed as
// (100 + 25 i) / 1000 so 0.45 and 0.5 equal the literals exactly.
[[nodiscard]] std::vector<double> chi_steady_state_default_m_over_n_values();

struct lsdtt_chi_steady_state_options
{
    std::vector<double> m_over_n_values = chi_steady_state_default_m_over_n_values();
    double A_0 = 1.0;                              // m^2 (D20)
    double near_best_tolerance = 0.01;             // on r2_linear
    double upper_network_fraction = 0.1;           // of chi_max (D8)
    double reference_m_over_n = 0.45;
    int    misfit_bins = 20;                       // equal chi bins for the misfit shape, >= 3
    bool   keep_network_points = false;            // fill lsdtt_chi_steady_state_result::networks
};

// -----------------------------------------------------------------------------
// Pure fit (unit-testable on hand-built arrays)
// -----------------------------------------------------------------------------
inline constexpr double k_chi_ss_nan = std::numeric_limits<double>::quiet_NaN();

struct lsdtt_chi_linearity_fit
{
    std::size_t n_nodes = 0;
    double chi_max = k_chi_ss_nan;
    double relief = k_chi_ss_nan;                    // max(z) - z_outlet

    // through the outlet: z - z_outlet = k_sn chi
    double k_sn_linear = k_chi_ss_nan;
    double r2_linear = k_chi_ss_nan;
    double rmse_linear = k_chi_ss_nan;
    double max_abs_residual_linear = k_chi_ss_nan;

    // free intercept: z = a + k chi
    double k_sn_free_intercept = k_chi_ss_nan;
    double intercept_free_intercept = k_chi_ss_nan;
    double r2_free_intercept = k_chi_ss_nan;

    // upper network (chi > fraction * chi_max), free intercept
    std::size_t n_nodes_upper = 0;
    double k_sn_upper = k_chi_ss_nan;
    double r2_linear_upper = k_chi_ss_nan;
};

// The upper-network mask: 1 where mask[i] (empty mask = every node) and
// chi[i] > fraction * chi_max, chi_max the largest chi over the masked nodes.
[[nodiscard]] std::vector<std::uint8_t> chi_upper_network_mask(
    const std::vector<double>&       chi,
    const std::vector<std::uint8_t>& mask,
    double                           fraction
);

// Fit the nodes with mask[i] != 0 (empty mask = every node). z_outlet is the
// elevation at chi = 0. Throws std::invalid_argument on mismatched sizes or a
// fraction outside [0, 1).
[[nodiscard]] lsdtt_chi_linearity_fit fit_chi_linearity(
    const std::vector<double>&       chi,
    const std::vector<double>&       z,
    double                           z_outlet,
    const std::vector<std::uint8_t>& mask = {},
    double                           upper_network_fraction = 0.1
);

// Pick the best m/n from a sweep: the highest finite r2 (ties to the lower
// m/n), the near-best range (r2 >= best - tolerance), and whether the best is
// the smallest or largest m/n of the sweep. m_over_n need not be sorted.
// best_index = -1 (and NaN values) when no r2 is finite.
struct lsdtt_chi_mn_selection
{
    int    best_index = -1;
    double mn_best = k_chi_ss_nan;
    double r2_best = k_chi_ss_nan;
    double mn_near_best_min = k_chi_ss_nan;
    double mn_near_best_max = k_chi_ss_nan;
    int    n_near_best = 0;
    bool   at_sweep_edge = false;
};

[[nodiscard]] lsdtt_chi_mn_selection select_chi_best_m_over_n(
    const std::vector<double>& m_over_n,
    const std::vector<double>& r2,
    double                     near_best_tolerance
);

// The misfit averaged in equal chi bins, and its shape (see the header notes).
struct lsdtt_chi_misfit_bin
{
    int         bin = 0;                             // 0-based, from the outlet
    double      chi_centre = k_chi_ss_nan;
    std::size_t n_nodes = 0;
    double      mean_residual = k_chi_ss_nan;
    std::size_t n_trunk_nodes = 0;
    double      mean_residual_trunk = k_chi_ss_nan;  // NaN with no trunk node
};

struct lsdtt_chi_misfit_shape
{
    std::vector<lsdtt_chi_misfit_bin> bins;          // occupied bins, ascending chi
    double durbin_watson = k_chi_ss_nan;
    double durbin_watson_trunk = k_chi_ss_nan;
    double bend_share = k_chi_ss_nan;
};

// chi >= 0, residual and is_trunk (empty = no trunk) one per node. Throws
// std::invalid_argument on mismatched sizes or n_bins < 3.
[[nodiscard]] lsdtt_chi_misfit_shape compute_chi_misfit_shape(
    const std::vector<double>&       chi,
    const std::vector<double>&       residual,
    const std::vector<std::uint8_t>& is_trunk,
    int                              n_bins
);

// -----------------------------------------------------------------------------
// Basin level
// -----------------------------------------------------------------------------
struct lsdtt_chi_steady_state_sweep_row
{
    std::int32_t basin_index = -1;
    std::int64_t outlet_flat = -1;
    double m_over_n = k_chi_ss_nan;
    lsdtt_chi_linearity_fit fit;
};

struct lsdtt_chi_steady_state_basin_summary
{
    std::int32_t basin_index = -1;
    std::int64_t outlet_flat = -1;
    std::string status = "ok";

    std::int64_t n_channel_nodes = 0;
    std::int32_t n_sources = 0;
    double z_outlet = k_chi_ss_nan;
    double channel_relief = k_chi_ss_nan;

    double mn_best = k_chi_ss_nan;
    double r2_linear_best = k_chi_ss_nan;
    double ksn_best = k_chi_ss_nan;
    double rmse_linear_best = k_chi_ss_nan;
    double nrmse_linear_best = k_chi_ss_nan;
    double mn_near_best_min = k_chi_ss_nan;
    double mn_near_best_max = k_chi_ss_nan;
    std::int32_t n_mn_near_best = 0;
    bool mn_at_sweep_edge = false;
    double reference_m_over_n = k_chi_ss_nan;
    double r2_linear_at_reference_mn = k_chi_ss_nan;
    double r2_free_intercept_at_mn_best = k_chi_ss_nan;
    double max_abs_residual_over_relief = k_chi_ss_nan;

    double mn_best_upper = k_chi_ss_nan;
    double r2_linear_best_upper = k_chi_ss_nan;
    double ksn_best_upper = k_chi_ss_nan;
    bool mn_upper_at_sweep_edge = false;

    std::int32_t misfit_bins = 0;                    // occupied bins at mn_best
    double durbin_watson = k_chi_ss_nan;
    double durbin_watson_trunk = k_chi_ss_nan;
    double bend_share = k_chi_ss_nan;
};

// One basin's channel nodes at mn_best, outlet first, with the fitted line
// z_outlet + k_sn chi.
struct lsdtt_chi_steady_state_network
{
    std::int32_t basin_index = -1;
    std::int64_t outlet_flat = -1;
    double m_over_n = k_chi_ss_nan;
    std::vector<std::int64_t> flats;
    std::vector<double> chi;
    std::vector<double> elevation;
    std::vector<double> fitted_elevation;
    std::vector<double> residual;                    // elevation - fitted_elevation
    std::vector<std::uint8_t> is_trunk;
    std::vector<lsdtt_chi_misfit_bin> bins;
};

struct lsdtt_chi_steady_state_result
{
    std::vector<lsdtt_chi_steady_state_sweep_row> sweep;       // basin x m/n
    std::vector<lsdtt_chi_steady_state_basin_summary> basins;  // one per outlet
    std::vector<lsdtt_chi_steady_state_network> networks;      // scored basins, keep_network_points only
};

// Throws std::invalid_argument on bad options: an empty or non-positive m/n
// list, A_0 <= 0, a negative tolerance, a fraction outside [0, 1), a
// non-positive reference m/n, fewer than 3 misfit bins.
void validate_chi_steady_state_options(const lsdtt_chi_steady_state_options& options);

// One basin. The sweep is run in ascending m/n (duplicates removed).
// basin_index labels the rows.
[[nodiscard]] lsdtt_chi_steady_state_result score_chi_steady_state_basin(
    const lsdtt_flow_base&                flow,
    const lsdtt_raster_cpu&               routed_dem,
    std::int64_t                          outlet_flat,
    int                                   threshold_contributing_pixels,
    const lsdtt_chi_steady_state_options& options,
    std::int32_t                          basin_index = 0
);

// Every outlet, each in its own call (basin_index = position in the list).
[[nodiscard]] lsdtt_chi_steady_state_result score_chi_steady_state_basins(
    const lsdtt_flow_base&                flow,
    const lsdtt_raster_cpu&               routed_dem,
    const std::vector<std::int64_t>&      outlet_flats,
    int                                   threshold_contributing_pixels,
    const lsdtt_chi_steady_state_options& options
);

// The column names after basin_index,outlet_flat (no trailing newline), and
// one row's matching fields, for writers that key rows another way (the
// sample-basin tables of lsdtt-chi-analysis key them by sample id).
[[nodiscard]] std::string chi_steady_state_sweep_csv_columns();
void write_chi_steady_state_sweep_csv_fields(std::ostream& out, const lsdtt_chi_steady_state_sweep_row& row);
[[nodiscard]] std::string chi_steady_state_summary_csv_columns();
void write_chi_steady_state_summary_csv_fields(std::ostream& out,
                                               const lsdtt_chi_steady_state_basin_summary& row);

// The network points (one row per channel node) and the binned misfit (one row
// per occupied bin), as column names and the fields of row i.
[[nodiscard]] std::string chi_steady_state_points_csv_columns();
void write_chi_steady_state_points_csv_fields(std::ostream& out, const lsdtt_chi_steady_state_network& n,
                                              std::size_t i);
[[nodiscard]] std::string chi_steady_state_misfit_bins_csv_columns();
void write_chi_steady_state_misfit_bins_csv_fields(std::ostream& out, const lsdtt_chi_steady_state_network& n,
                                                   std::size_t i);

void write_chi_steady_state_sweep_csv(
    const std::string&                                    filename,
    const std::vector<lsdtt_chi_steady_state_sweep_row>&  rows
);

void write_chi_steady_state_summary_csv(
    const std::string&                                        filename,
    const std::vector<lsdtt_chi_steady_state_basin_summary>&  rows
);

} // namespace lsdtt
