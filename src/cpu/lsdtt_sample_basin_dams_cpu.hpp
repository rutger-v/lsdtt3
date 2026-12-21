// lsdtt_sample_basin_dams_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Dams upstream of sample basins (lsdtt_sample_basins_cpu): how many, how much
// water they can store and how much of the basin drains through them.
// Measurements only; what counts as too many or too large is the user's choice.
//
// Built for the barrier points of the Global Dam Watch database v1.0 (GDW;
// doi:10.6084/m9.figshare.25988293), but any point file with a catchment area
// and a capacity will do. These GDW fields are used when the file has them:
//   TIMELINE            a dam that is planned, under construction, removed,
//                       destroyed, replaced or subsumed is left out
//   YEAR_DAM, PRE_YEAR  the year built, else the year it existed by
//   DOR_PC              degree of regulation: storage / annual flow, percent
// In any numeric field a value <= 0 (GDW writes -99) is missing; DOR_PC may be 0.
//
// Where a dam is. GDW points lie on a 15 arc-second river network (about
// 460 m), so a dam near a divide or a confluence can fall in the wrong basin.
// Each dam is therefore moved to the nearest channel pixel whose drainage area
// is within area_ratio_tolerance of the dam's own catchment area: the snapping
// the samples get (snap_sample_basin_outlets, reported_area).
//   matched      there is such a pixel within snap_max_distance_m
//   by position  there is none, or the dam has no catchment area, or one below
//                the channel threshold: it stays where its point is
// A dam is in a basin when its pixel drains to the basin's outlet. One placed by
// position is not counted in a basin smaller than the dam's own catchment (by
// more than the tolerance): its point is on the wrong side of a divide.
//
// Nothing here prints.
// -----------------------------------------------------------------------------

#pragma once

#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include "lsdtt_sample_basins_cpu.hpp"

namespace lsdtt
{

struct lsdtt_dams_input_options
{
    std::string path;
    std::string layer_name;                          // vector input only; "" = the first layer
    std::string id_column = "GDW_ID";
    std::string catchment_area_column = "CATCH_SKM"; // km^2
    std::string capacity_column = "CAP_MCM";         // million m^3
    std::string latitude_column = "latitude";        // CSV only
    std::string longitude_column = "longitude";      // CSV only
};

// reported_area_m2 of the base is the dam's catchment area.
struct lsdtt_dam : lsdtt_basin_sample
{
    double capacity_mcm = nan;
    double degree_of_regulation_pc = nan;
    int year = 0;                                    // 0 = unknown
    // Set by measure_sample_basin_dams.
    std::int64_t flat = -1;                          // its pixel; -1 off the DEM
    bool matched = false;
    double dem_area_m2 = nan;                        // of the matched pixel
    double snap_distance_m = nan;                    // to the matched pixel
};

struct lsdtt_dams_read_result
{
    std::vector<lsdtt_dam> dams;                     // standing dams on the DEM
    std::size_t n_in_file = 0, n_outside_dem = 0, n_not_standing = 0;
};

// Throws std::invalid_argument for a missing file or a missing id, catchment
// area or capacity column, naming the dams_* parameter.
[[nodiscard]] lsdtt_dams_read_result read_dams(const lsdtt_raster_meta& meta, const lsdtt_dams_input_options& o);

struct lsdtt_dam_matching_options
{
    double snap_max_distance_m = 1000.0;
    double area_ratio_tolerance = 1.5;               // > 1
    std::uint64_t channel_threshold_pixels = 1000;
};

// Throws std::invalid_argument naming the dams_* parameter.
void check_dam_matching_options(const lsdtt_dam_matching_options& o);

struct lsdtt_basin_dams
{
    static constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    bool measured = false;                           // complete basins only
    std::vector<int> dams;                           // indices into the dam list
    int n_unmatched = 0;                             // of them, placed by position
    int n_unknown_capacity = 0, n_unknown_year = 0;
    double storage_mm = nan;                         // sum of the capacities / basin area
    double max_capacity_mcm = nan;                   // nan when no capacity is known
    double max_degree_of_regulation_pc = nan;
    double dammed_area_fraction = nan;               // drains through a matched dam; counted once
    int first_year = 0, last_year = 0;               // 0 = unknown
};

// One per sample. Needs check_sample_basin_completeness to have run on `basins`.
[[nodiscard]] std::vector<lsdtt_basin_dams> measure_sample_basin_dams(const lsdtt_flow_base& flow,
                                                                      const lsdtt_sample_basins_result& basins,
                                                                      std::vector<lsdtt_dam>& dams,
                                                                      const lsdtt_dam_matching_options& o);

// <write_fname>_sample_basins_dams.csv: one row per dam per basin, to check
// the totals against (defined with the other writers, lsdtt_sample_basins_cpu.cpp).
// Columns: the id columns, dam_id, dam_position (matched |
// by_position), snap_distance_m, dam_catchment_area_km2,
// dam_dem_area_km2, dam_capacity_mcm, dam_degree_of_regulation_pc, dam_year.
void write_sample_basins_dams_csv(const std::string& path, const std::vector<lsdtt_basin_sample>& samples,
                                  const std::vector<lsdtt_basin_dams>& basin_dams,
                                  const std::vector<lsdtt_dam>& dams, const std::vector<std::string>& id_columns);

} // namespace lsdtt
