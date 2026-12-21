// lsdtt_sample_basins_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Sample basins: the per-sample basin machinery shared by the erodibility
// calibration (erosion_rate_fname) and the sample-basin table
// (sample_points_fname) of lsdtt-chi-analysis.
//
// A sample is a point (a basin outlet: a gauge, a cosmogenic sample, ...) with
// an optional reported drainage area. Per sample, m/n independent:
//   1. snapping to the channel network (contributing pixels >= the channel
//      threshold) with one of reported_area, expanding_square, downstream,
//      largest_area or none; reported_area takes the nearest channel cell whose
//      drainage area is within the area tolerance of the reported one (else
//      the one closest in area), and falls back to expanding_square when the
//      sample has no reported area;
//   2. the basin of the snapped outlet, its DEM area and completeness (a basin
//      that reaches an open DEM edge or nodata is incomplete);
//   3. the DEM-vs-reported area check: area_check = ok when
//      |ln(A_dem / A_reported)| <= ln(tolerance), else mismatch;
//      no_reported_area without one;
//   4. nesting among the samples kept: b is nested in a when b's outlet is
//      upslope of a's (and the outlets differ); samples on one outlet are
//      duplicates. Nesting groups are the connected components of "nested in
//      or duplicate of" over the samples still kept after the nesting policy
//      (keep, outermost: drop samples nested in another, innermost: drop
//      samples holding another);
//   5. with a lithology map, the composition of every complete basin: area
//      and channel length (D8 steps of the channel pixels) per unit, the
//      dominant mapped unit by area, its area and channel-length fractions and
//      the unmapped area fraction.
//
// Snap radius per sample (coarse coordinates). With coarse_coordinate_decimals
// >= 0, a sample whose latitude OR longitude, as written in a CSV, has at most
// that many decimal places is snapped within coarse_snap_max_distance_m; every
// other sample (and every sample of a vector layer, whose text precision is
// unknown) within snap_max_distance_m. A radius in metres becomes
// ceil(radius / cell size) pixels.
//
// Status of a sample (first that applies). Sample-points path
// (delineate_sample_basins): outside_dem, too_small_for_dem (the reported area
// is below channel_threshold_pixels x the pixel area, so the sample cannot sit
// on a channel cell; it is not snapped, keeps its reported area and has no DEM
// area), snap_failed, incomplete_basin, area_mismatch (only when
// area_mismatch_excludes), nested_excluded, ok. The erosion-rate path
// (delineate_erosion_rate_basins, lsdtt_erodibility_calibration_cpu) has no
// too_small_for_dem and leaves kept samples with an empty status.
//
// Nothing here prints.
// -----------------------------------------------------------------------------

#pragma once

#include <cstdint>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>

#include "../core/lsdtt_flow_base.hpp"
#include "../core/lsdtt_point_input.hpp"
#include "../core/lsdtt_raster_meta.hpp"
#include "../core/lsdtt_data_loader.hpp"
#include "lsdtt_chi_steady_state_cpu.hpp"
#include "lsdtt_flow_snapping_cpu.hpp"
#include "lsdtt_lithology_map_cpu.hpp"
#include "lsdtt_outlet_resolution_cpu.hpp"

namespace lsdtt
{

struct lsdtt_basin_dams;   // lsdtt_sample_basin_dams_cpu.hpp

// ---------------------------------------------------------------------------
// Samples
// ---------------------------------------------------------------------------
struct lsdtt_basin_sample
{
    static constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    int input_row = 0;                    // 1-based data row (feature) number
    std::string sample_id;                // label: the id values joined by ":"; row_<n> when all blank
    std::vector<std::string> id_values;   // one per id column, verbatim (sample-points input)
    std::vector<std::string> passthrough_values;   // one per passthrough column, verbatim
    lsdtt_input_point point;              // in the raster CRS, with its status
    double reported_area_m2 = nan;        // NaN = none
    int coordinate_decimals = -1;         // fewest decimals of the lat/lon text; -1 unknown
    std::string status;
    std::string status_detail;
};

// Pointers to the base part of every sample of `v` (lsdtt_basin_sample or a
// type derived from it), in order.
template <typename Sample>
[[nodiscard]] std::vector<lsdtt_basin_sample*> basin_sample_pointers(std::vector<Sample>& v)
{
    static_assert(std::is_base_of_v<lsdtt_basin_sample, Sample>, "Sample must derive from lsdtt_basin_sample");
    std::vector<lsdtt_basin_sample*> out;
    out.reserve(v.size());
    for (auto& s : v) out.push_back(&s);
    return out;
}
template <typename Sample>
[[nodiscard]] std::vector<const lsdtt_basin_sample*> basin_sample_pointers(const std::vector<Sample>& v)
{
    static_assert(std::is_base_of_v<lsdtt_basin_sample, Sample>, "Sample must derive from lsdtt_basin_sample");
    std::vector<const lsdtt_basin_sample*> out;
    out.reserve(v.size());
    for (const auto& s : v) out.push_back(&s);
    return out;
}

// ---------------------------------------------------------------------------
// Reading a point layer of samples
// ---------------------------------------------------------------------------

// The number of decimal places of a coordinate written as text ("45.10" -> 2,
// "7" -> 0, "-7.123456" -> 6); -1 for text that is not a plain decimal number
// (empty, an exponent, letters).
[[nodiscard]] int coordinate_text_decimals(const std::string& text);

struct lsdtt_sample_point_layer
{
    lsdtt_point_attribute_read_result read;   // every field, every row, input order
    std::vector<int> coordinate_decimals;     // per record; -1 unknown (vector input)
};

// Every row of `path` (a CSV with latitude / longitude in EPSG:4326 or any OGR
// point layer) into the raster CRS of `meta`, points outside the DEM kept with
// status outside_raster_extent (load_point_layer_with_attributes). For a CSV
// in latitude / longitude, coordinate_decimals is the smaller of the two
// columns' decimal places as written; otherwise -1.
[[nodiscard]] lsdtt_sample_point_layer read_sample_point_layer(const std::string& path,
                                                               const lsdtt_raster_meta& meta,
                                                               const std::string& layer_name,
                                                               const std::string& latitude_column,
                                                               const std::string& longitude_column);

// The attribute of a record whose key equals `column` ignoring case and
// surrounding whitespace; nullptr when there is none.
[[nodiscard]] const lsdtt_point_attribute_value* find_sample_attribute(
    const lsdtt_input_point_with_attributes& rec, const std::string& column);
// `column` is in `columns`, ignoring case and surrounding whitespace.
[[nodiscard]] bool sample_layer_has_column(const std::vector<std::string>& columns,
                                           const std::string& column);
// "a, b, c", or "(none)".
[[nodiscard]] std::string join_sample_layer_columns(const std::vector<std::string>& columns);
// The value as a number; NaN when absent or not a number.
[[nodiscard]] double sample_attribute_number(const lsdtt_point_attribute_value* v);

// The sample-points input (sample_points_fname).
struct lsdtt_sample_points_input_options
{
    std::string path;
    std::string layer_name;                                  // vector input only
    std::vector<std::string> id_columns{"sample_id"};        // at least one
    std::string latitude_column = "latitude";                // CSV only
    std::string longitude_column = "longitude";              // CSV only
    std::string reported_area_column = "reported_area_km2"; // "" = none
    std::vector<std::string> passthrough_columns;
};

struct lsdtt_sample_points_read_result
{
    std::vector<lsdtt_basin_sample> samples;   // input order
    std::vector<std::string> id_columns;       // as given
    std::vector<std::string> passthrough_columns;
    bool has_reported_area = false;            // the area column is in the file
    std::vector<std::string> columns;          // every attribute column found
};

// Reads every row of opts.path. Each id and passthrough column is read as
// text, verbatim (a CSV keeps leading zeros). The reported area (km^2 in the
// file) is stored in m^2, NaN when the column is absent or the value is blank
// or <= 0. Throws std::invalid_argument for a missing file ("sample_points_fname
// does not exist: <path>"), no id column, or an id or passthrough column that
// is not in the file (naming the parameter and listing the columns found);
// dataset-level read errors propagate as std::runtime_error.
[[nodiscard]] lsdtt_sample_points_read_result read_sample_points(
    const lsdtt_raster_meta& meta, const lsdtt_sample_points_input_options& opts);

// Splits a comma list, trimming each item and dropping empty ones.
[[nodiscard]] std::vector<std::string> split_sample_column_list(const std::string& list);

// ---------------------------------------------------------------------------
// Basins (m/n independent)
// ---------------------------------------------------------------------------
struct lsdtt_sample_basin_options
{
    std::string snapping_method = "reported_area";   // reported_area | expanding_square | downstream | largest_area | none
    double snap_max_distance_m = 300.0;               // converted to pixels, rounded up
    // >= 0: the snap radius in pixels, used instead of snap_max_distance_m
    // (the basin_outlet_* family is in pixels, plan D3). -1 = off.
    int snap_max_distance_pixels = -1;
    int coarse_coordinate_decimals = -1;              // -1 = off
    double coarse_snap_max_distance_m = 2000.0;       // used only when coarse_coordinate_decimals >= 0
    std::uint64_t channel_threshold_pixels = 1000;    // snapping candidates
    // First ring of the expanding-square search (0 = the sample's own pixel).
    // Not a user parameter: it exists so callers that start at ring 1 today
    // (lsdtt-cosmo-tool, -prediction, -storage) keep their behaviour until
    // plan_sample_basin_consolidation D4 moves every caller to 0.
    int snap_min_search_radius_pixels = 0;
    double area_ratio_tolerance = 1.25;               // > 1
    bool area_mismatch_excludes = true;               // false = flag only
    std::string nested_policy = "keep";               // keep | outermost | innermost
};

struct lsdtt_sample_basin_unit
{
    std::int32_t code = -1;            // -1 unmapped
    double area_m2 = 0.0;
    double channel_length_m = 0.0;     // D8 steps of the channel pixels in the unit
};

struct lsdtt_sample_basin              // one per sample, in input order
{
    static constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    std::string snapping_method;               // the method used for this sample ("" when none ran)
    lsdtt_snap_result snap;                    // the snapper's full answer (radius, steps, contributing pixels)
    double snap_max_search_radius_m = nan;     // the radius this sample was snapped within
    int snap_max_search_radius_pixels = -1;
    std::int64_t outlet_flat = -1;
    int outlet_row = -1, outlet_col = -1;
    double snapped_x = nan, snapped_y = nan;   // outlet pixel centre, raster CRS
    double snapped_latitude = nan, snapped_longitude = nan;   // fill_sample_basin_lonlat
    double input_latitude = nan, input_longitude = nan;       // fill_sample_basin_lonlat
    double snap_distance_m = nan;
    double dem_area_m2 = nan, area_ratio = nan;
    std::string area_check;                    // ok | mismatch | no_reported_area | "" (no basin)
    bool complete = false;                     // set by check_sample_basin_completeness
    // Taken out by a stage (outside_dem, too_small_for_dem, snap_failed,
    // incomplete_basin, an excluding status on entry, area_mismatch,
    // nested_excluded); later stages skip it.
    bool excluded = false;
    int nesting_group = -1;
    std::vector<int> nested_in;                // samples whose basin holds this outlet
    std::vector<int> duplicates;               // other samples on this outlet
    int n_samples_inside = 0;                  // samples (other outlets) inside this basin
    std::vector<lsdtt_sample_basin_unit> units;   // with a map; codes ascending, unmapped first
    double channel_length_m = 0.0;
    std::int32_t dominant_code = -1;
    double dominant_area_fraction = nan, dominant_channel_length_fraction = nan;
    double unmapped_area_fraction = nan;
};

struct lsdtt_sample_basins_result
{
    lsdtt_sample_basin_options options;
    int search_radius_pixels = 0;              // snap_max_distance_m in pixels
    int coarse_search_radius_pixels = -1;      // coarse_snap_max_distance_m in pixels; -1 off
    bool has_lithology = false;
    bool completeness_checked = false;         // check_sample_basin_completeness has run
    std::vector<lsdtt_sample_basin> basins;    // one per sample
    std::vector<std::int64_t> outlets;         // distinct outlets of the samples kept, first appearance
    std::size_t n_outside = 0, n_too_small = 0, n_snap_failed = 0, n_incomplete = 0;
    std::size_t n_bad_rate = 0;                // arrived with an excluding status (erosion rates: bad_rate)
    std::size_t n_area_mismatch = 0, n_area_flagged = 0, n_no_reported_area = 0;
    std::size_t n_nested = 0, n_duplicates = 0, n_nested_excluded = 0, n_groups = 0;
    std::size_t n_coarse_radius = 0;           // samples snapped within the coarse radius
};

// How one caller's samples enter delineate_sample_basin_pointers.
struct lsdtt_sample_basin_pass
{
    // Do not snap a sample whose reported area is below the channel threshold
    // area; status too_small_for_dem.
    bool mark_too_small_for_dem = false;
    // A sample that arrives with a non-empty status is delineated but kept out
    // of the nesting (counted in n_bad_rate) unless its status is listed here.
    std::vector<std::string> statuses_kept_on_entry;
    // The status set on every sample still kept at the end ("" leaves it).
    std::string kept_status;
};

// Validates the options; throws std::invalid_argument naming the
// sample_basin_* parameter for a bad method, policy, tolerance or radius.
void check_sample_basin_options(const lsdtt_sample_basin_options& o);

// ---------------------------------------------------------------------------
// The stages. snap_sample_basin_outlets is the only one every caller needs; the
// others are opt-in and act, in this order, on the samples still in (snapped
// and not excluded by an earlier stage). Each sets statuses and counts on the
// result, and throws std::invalid_argument if `samples` is not the vector the
// result was built from.
//
//   snap_sample_basin_outlets           outside_dem, too_small_for_dem (with
//                                       pass.mark_too_small_for_dem),
//                                       snap_failed; the outlet, the snap
//                                       distance and the basin area
//   check_sample_basin_completeness     incomplete_basin (the basin reaches the
//                                       DEM edge or nodata)
//   exclude_sample_basins_by_entry_status  a sample that arrived with a status
//                                       not in pass.statuses_kept_on_entry is
//                                       kept out of the rest (n_bad_rate); its
//                                       status is left as it was
//   check_sample_basin_areas            area_ratio and area_check for every
//                                       snapped basin; area_mismatch (if the
//                                       options exclude) for a sample still in
//   nest_sample_basins                  duplicates, nesting, the nesting
//                                       policy (nested_excluded), nesting
//                                       groups, the distinct outlets, and
//                                       pass.kept_status on the samples left
//   add_sample_basin_lithology          the composition of every complete
//                                       basin (needs the completeness stage)
// ---------------------------------------------------------------------------
[[nodiscard]] lsdtt_sample_basins_result snap_sample_basin_outlets(
    const lsdtt_flow_base& flow, const std::vector<lsdtt_basin_sample*>& samples,
    const lsdtt_sample_basin_options& opts, const lsdtt_sample_basin_pass& pass);
void check_sample_basin_completeness(const lsdtt_flow_base& flow, const std::vector<lsdtt_basin_sample*>& samples,
                                     lsdtt_sample_basins_result& res);
// The snap options of the sample_basin_* parameters for callers that snap
// already-loaded points with snap_outlet_points and keep their own sample
// records (the cosmo CLIs). Their samples have no reported area, so
// reported_area is expanding_square, exactly the fallback of
// snap_sample_basin_outlets. The radius is max_radius_m converted to pixels
// and rounded up, as in snap_sample_basin_outlets, unless max_radius_pixels
// >= 0 (a deprecated pixel key), which is used as it is. The search starts at
// the point's own pixel (ring 0). Throws std::invalid_argument for an unknown
// method or a negative radius.
[[nodiscard]] outlet_resolution_options sample_basin_point_snap_options(const std::string& method,
                                                                       double max_radius_m,
                                                                       int max_radius_pixels,
                                                                       double cell_size,
                                                                       std::uint64_t channel_threshold_pixels);

// The completeness test of check_sample_basin_completeness for one outlet:
// false when the basin reaches an open DEM edge or nodata. For callers that
// keep their own sample records (the cosmo CLIs).
[[nodiscard]] bool sample_basin_is_complete(const lsdtt_flow_base& flow, std::int64_t outlet_flat);
void exclude_sample_basins_by_entry_status(const std::vector<lsdtt_basin_sample*>& samples,
                                           lsdtt_sample_basins_result& res, const lsdtt_sample_basin_pass& pass);
void check_sample_basin_areas(const std::vector<lsdtt_basin_sample*>& samples, lsdtt_sample_basins_result& res);
void nest_sample_basins(const lsdtt_flow_base& flow, const std::vector<lsdtt_basin_sample*>& samples,
                        lsdtt_sample_basins_result& res, const lsdtt_sample_basin_pass& pass);
void add_sample_basin_lithology(const lsdtt_flow_base& flow, const std::vector<lsdtt_basin_sample*>& samples,
                                lsdtt_sample_basins_result& res, const lsdtt_lithology_units_on_grid& units);

// All the stages in order (`units` may be null: no composition).
[[nodiscard]] lsdtt_sample_basins_result delineate_sample_basin_pointers(
    const lsdtt_flow_base& flow, const std::vector<lsdtt_basin_sample*>& samples,
    const lsdtt_sample_basin_options& opts, const lsdtt_lithology_units_on_grid* units,
    const lsdtt_sample_basin_pass& pass);

// The sample-points path: too_small_for_dem on, kept samples become "ok".
[[nodiscard]] lsdtt_sample_basins_result delineate_sample_basins(
    const lsdtt_flow_base& flow, std::vector<lsdtt_basin_sample>& samples,
    const lsdtt_sample_basin_options& opts, const lsdtt_lithology_units_on_grid* units);

// Latitude / longitude (WGS84) of each sample's input point (its original
// coordinates when they were latitude / longitude) and snapped outlet.
// Leaves NaN where the CRS cannot be transformed.
void fill_sample_basin_lonlat(lsdtt_sample_basins_result& basins,
                              const std::vector<const lsdtt_basin_sample*>& samples,
                              const std::string& raster_crs_wkt);

// ---------------------------------------------------------------------------
// Basin k_sn record (per m/n; computed by compute_erosion_rate_basin_ksn in
// lsdtt_erodibility_calibration_cpu)
// ---------------------------------------------------------------------------
struct lsdtt_sample_basin_ksn                 // one per fitted outlet
{
    static constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    std::int64_t outlet_flat = -1;
    double k_sn = nan, ci_low = nan, ci_high = nan, sigma_ln_k = nan;   // the chosen statistic
    double reach_median = nan, iqr_over_median = nan;
    std::size_t n_reaches = 0, n_reaches_qualifying = 0;
    double chi_z_slope = nan, chi_z_r_squared = nan;
    double segment_median = nan, chi_weighted_mean = nan;
    std::vector<double> replicate_k;           // bootstrap replicates of the chosen statistic
};

// ---------------------------------------------------------------------------
// Writers (sample-points path)
// ---------------------------------------------------------------------------

// <write_fname>_sample_basins.csv: one row per sample, input order. Columns:
// the id columns, the passthrough columns, input_row, input_latitude,
// input_longitude, coordinate_decimals, snap_max_search_radius_m,
// snapped_latitude, snapped_longitude, snapping_method, snap_distance_m,
// outlet_flat, status, status_detail, reported_area_km2, dem_area_km2,
// area_ratio, area_check, nesting_group, nested_in, n_samples_inside,
// duplicate_outlet_of and, with `units`, dominant_lith_code,
// dominant_lith_name, dominant_area_fraction,
// dominant_channel_length_fraction, unmapped_area_fraction. nested_in and
// duplicate_outlet_of list sample labels separated by ";". With `dams` (one per
// sample, measure_sample_basin_dams): n_dams, n_dams_unmatched,
// n_dams_unknown_capacity, n_dams_unknown_year, dam_storage_mm,
// max_dam_capacity_mcm, max_dam_dor_pc, dammed_area_fraction, first_dam_year,
// last_dam_year; nan where the basin is incomplete or nothing is known.
void write_sample_basins_csv(const std::string& path, const std::vector<lsdtt_basin_sample>& samples,
                             const lsdtt_sample_basins_result& basins,
                             const std::vector<std::string>& id_columns,
                             const std::vector<std::string>& passthrough_columns,
                             const lsdtt_lithology_units_on_grid* units,
                             const std::vector<lsdtt_basin_dams>* dams = nullptr);

// <write_fname>_sample_basins_nesting.csv: one row per sample with a snapped
// outlet. The next sample downstream is the enclosing sample (in nested_in)
// with the smallest DEM area, ties to the first in input order. Columns: the
// id columns, downstream_<id column> for each, relation (nested | none),
// duplicate_of, dem_area_km2, reported_area_km2, downstream_dem_area_km2,
// downstream_reported_area_km2, nesting_group.
void write_sample_basins_nesting_csv(const std::string& path,
                                     const std::vector<lsdtt_basin_sample>& samples,
                                     const lsdtt_sample_basins_result& basins,
                                     const std::vector<std::string>& id_columns);

// The next sample downstream of sample i (see above); -1 when none.
[[nodiscard]] int next_downstream_sample(const lsdtt_sample_basins_result& basins, std::size_t i);

// <write_fname>_sample_basins_ksn_mn_*.csv: one row per ok sample, input
// order. Columns: the id columns, m_over_n, A_0, k_sn (reach median; no
// bootstrap interval), n_reaches,
// n_reaches_qualifying, k_sn_reach_iqr_over_median, k_sn_chi_z_slope,
// chi_z_r_squared, k_sn_segment_median, k_sn_chi_weighted_mean.
void write_sample_basins_ksn_csv(const std::string& path, const std::vector<lsdtt_basin_sample>& samples,
                                 const lsdtt_sample_basins_result& basins,
                                 const std::vector<lsdtt_sample_basin_ksn>& ksn,
                                 const std::vector<std::string>& id_columns, double m_over_n,
                                 double A_0);

// <write_fname>_sample_basins_chi_steady_state.csv: one row per ok sample,
// input order. Columns: the id columns, A_0, then the steady-state summary of
// its outlet (chi_steady_state_summary_csv_columns: status, mn_best,
// r2_linear_best, ...). Samples on one outlet share its scores. An ok sample
// whose outlet is not in `scores` gets status not_scored and NaN scores.
void write_sample_basins_chi_steady_state_csv(const std::string& path,
                                              const std::vector<lsdtt_basin_sample>& samples,
                                              const lsdtt_sample_basins_result& basins,
                                              const lsdtt_chi_steady_state_result& scores,
                                              const std::vector<std::string>& id_columns, double A_0);

// <write_fname>_sample_basins_chi_steady_state_sweep.csv: one row per ok
// sample per m/n swept, input order then ascending m/n. Columns: the id
// columns, A_0, then chi_steady_state_sweep_csv_columns (m_over_n, r2_linear,
// k_sn_linear, ...). A sample whose outlet was not scored has no rows.
void write_sample_basins_chi_steady_state_sweep_csv(const std::string& path,
                                                    const std::vector<lsdtt_basin_sample>& samples,
                                                    const lsdtt_sample_basins_result& basins,
                                                    const lsdtt_chi_steady_state_result& scores,
                                                    const std::vector<std::string>& id_columns, double A_0);

// <write_fname>_sample_basins_chi_steady_state_points.csv and _misfit_bins.csv:
// for every ok sample whose outlet has a network in `scores`
// (keep_network_points), one row per channel node at its best m/n (id columns,
// A_0, chi_steady_state_points_csv_columns) and one row per occupied chi bin
// (id columns, A_0, chi_steady_state_misfit_bins_csv_columns). Input order,
// then the node order of the network or ascending chi.
void write_sample_basins_chi_steady_state_points_csv(const std::string& path,
                                                     const std::vector<lsdtt_basin_sample>& samples,
                                                     const lsdtt_sample_basins_result& basins,
                                                     const lsdtt_chi_steady_state_result& scores,
                                                     const std::vector<std::string>& id_columns, double A_0);
void write_sample_basins_chi_steady_state_misfit_bins_csv(const std::string& path,
                                                          const std::vector<lsdtt_basin_sample>& samples,
                                                          const lsdtt_sample_basins_result& basins,
                                                          const lsdtt_chi_steady_state_result& scores,
                                                          const std::vector<std::string>& id_columns, double A_0);

// Basin polygons (raster CRS) of every sample with a complete basin, as layer
// `layer_name`: sample_id (the label), status ("kept" for an empty status),
// nesting_group, dem_area_km2, reported_area_km2, area_ratio. Returns the
// number written.
std::size_t write_sample_basin_polygons(const std::string& path, const lsdtt_flow_base& flow,
                                        const std::vector<const lsdtt_basin_sample*>& samples,
                                        const lsdtt_sample_basins_result& basins,
                                        const std::string& crs_wkt, vector_output_format format,
                                        const std::string& layer_name);

// The name of a lithologic unit code ("unmapped" for -1, "" when unknown).
[[nodiscard]] std::string sample_basin_unit_name(const lsdtt_lithology_units_on_grid* units,
                                                 std::int32_t code);

// "used", "ok", ...: counts by status.
[[nodiscard]] std::size_t count_basin_samples_with_status(
    const std::vector<const lsdtt_basin_sample*>& samples, const std::string& status);

} // namespace lsdtt
