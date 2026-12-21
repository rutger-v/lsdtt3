// lsdtt_cosmo_storage_benda_dunne_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Stochastic sediment supply from hollows by landsliding and debris flow, after
//   Benda, L. and Dunne, T. (1997a). Stochastic forcing of sediment supply to
//   channel networks from landsliding and debris flow. Water Resources
//   Research 33(12), 2849-2863. doi:10.1029/97WR02388
// The oregon_coast_range preset of the storage tracer (the values below are
// theirs for the North Fork Smith River unless marked PLACEHOLDER: the paper
// does not give them).
//
// STRUCTURE (their section 4.1). The basin is a grid of 1 km^2 cells. Each
// cell holds 100 bedrock hollows, 10 first-order and 3 second-order channel
// segments, not registered on a DEM. Every cell starts with the SAME 100
// hollows (gradient, friction angle, cohesion, dry unit weight and initial
// colluvium depth drawn from their normal distributions, curtailed at zero;
// only combinations stable when dry under mature forest are kept); depths
// then evolve separately. Each hollow has a fixed place in the hollow-channel
// network of their Figure 2b, which gives the transfer probabilities of their
// Table 1 exactly:
//   landslide into a first-order channel (3 side hollows x 10)        0.30
//   landslide into a second-order channel (6 x 3)                     0.18
//   landslide into a third- or higher-order channel                   0.12
//   debris flow through a first-order channel that joins a second-
//     order channel at a high angle: deposits there (4 head hollows x 2) 0.08
//   debris flow through a first-order channel joining a third- or
//     higher-order channel directly (4 x 2)                           0.08
//   debris flow through a first- and a second-order channel (acute
//     junctions) into a third- or higher-order channel (4 x 6)        0.24
// A debris flow scours all sediment stored in the channels it passes through.
//
// EACH YEAR, in this order:
//   1. Fires (section 4.5). The number of ignitions is Poisson with a rate set
//      so that a point burns on average once per fire_point_recurrence_yr. A
//      fire starts in a cell chosen with probability proportional to the
//      flammability of its forest age, takes an exponential size (mean
//      mean_fire_size_km2), spreads radially cell by cell (nearest first) and
//      leaves unburned_fraction of the cells it reaches as islands. Burned
//      cells' forest age (years since forest death) restarts at 0. Initial
//      ages are exponential with mean fire_point_recurrence_yr.
//   2. Creep. Hollow cross-section area grows by hollow_fill_rate_m2_yr;
//      depth along the axis is their eq. 2,
//        Z = (tan psi / 2) [ (w_b^2 + 4 cot psi V)^(1/2) - w_b ].
//      Channel segments gain 2 x channel_creep_m2_yr x length x (1 - fluvial
//      removal fraction) per year (their 32 cm^3 cm^-1 yr^-1 from each side,
//      net of 20-30 % fluvial removal).
//   3. Storm. storms_per_year storms with exponential intensity and duration
//      (eqs. 11-12); the largest by rain depth (PLACEHOLDER: "largest" is not
//      defined in the paper) sets the saturated thickness at radial distance
//      x in every hollow (eqs. 7-10), M = min(h / Z, 1).
//   4. Stability, eq. 1, with root cohesion (eqs. 3-6)
//        C_v + C_L = min(D + R, 1) [MVRC exp(-j Z) + MLRC],
//        D = exp(-k r^n), R = 1 / (a + b exp(-f r)) + c,
//      r the forest age. A hollow with FS < 1 fails: it is emptied, and a
//      landslide of landslide_volume_m3 (their fixed mean, 1200 m^3) follows
//      its pathway.
//   5. Forest ages increase by one year.
// Results: failures (with depth at failure and years since fire), debris
// flows (scour and volume at the channel mouth), fires, and the volume
// delivered to third- and higher-order channels in each cell each year.
//
// Gradients and angles: the paper gives hollow gradients, friction angles and
// scar side slopes as normal distributions / values in DEGREES; they are drawn
// in degrees as published and used as gradients (tan) and cos/sin internally.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_BENDA_DUNNE_CPU_HPP
#define LSDTT_COSMO_STORAGE_BENDA_DUNNE_CPU_HPP

#include <array>
#include <cstdint>
#include <random>
#include <vector>

namespace lsdtt
{
namespace cosmo_storage
{

enum class HollowPathway : std::uint8_t
{
    landslide_to_first,
    landslide_to_second,
    landslide_to_third,
    debris_flow_first_to_second,
    debris_flow_first_to_third,
    debris_flow_first_second_to_third
};

struct BendaDunneSupplyParams
{
    // Grid of 1 km^2 cells; cell_mask (rows x cols, nonzero = in the basin)
    // may be empty (every cell).
    int grid_rows = 15, grid_cols = 15;
    std::vector<std::uint8_t> cell_mask;

    // Hollow population (section 4.3; Pierson 1977, Benda 1988, Schroeder & Alto 1983).
    double hollow_angle_mean_deg = 38.4, hollow_angle_sd_deg = 4.6;
    double initial_depth_mean_m = 1.0, initial_depth_sd_m = 0.5;
    double friction_angle_mean_deg = 38.0, friction_angle_sd_deg = 3.0;
    double cohesion_mean_kpa = 0.5, cohesion_sd_kpa = 0.7;
    double dry_unit_weight_mean_kn_m3 = 11.5, dry_unit_weight_sd_kn_m3 = 0.6;
    double porosity = 0.4;                      // their untilled porosity (Hough 1957)
    double moist_volumetric_water = 0.2;        // PLACEHOLDER: gamma_m = gamma_d + this x gamma_w
    double water_unit_weight_kn_m3 = 9.81;
    double tree_surcharge_kpa = 2.0;            // PLACEHOLDER: T in eq. 1, not given
    // A hollow fails only when unstable AND at least this deep (0: no limit).
    // Not in the papers: Benda & Dunne fix every landslide at 1.5 m (1200 m^3)
    // and report a ~2500 yr mean interval; 1.3 m (Simon, 2026-12-09) gives a
    // 2540 yr interval and 1.42 m mean failure depth on North Fork Smith.
    double min_failure_depth_m = 1.3;
    int hollows_per_cell = 100;                 // fixed by the network structure

    // Colluvium supply (section 4.4; Reneau & Dietrich 1991).
    double hollow_fill_rate_m2_yr = 0.0031;     // 2 sin 29 deg x 32 cm^3 cm^-1 yr^-1
    double scar_bottom_width_m = 4.0;
    double scar_side_angle_deg = 35.0;

    // Root reinforcement (section 4.5; Burroughs & Thomas 1977, Sidle 1991, 1992).
    double total_root_cohesion_kpa = 14.0;
    double vertical_root_share = 0.3;           // MVRC = 30 %, MLRC = 70 % (Hammond et al. 1992)
    double vertical_root_decay_per_m = 2.0;     // j
    double decay_k = 0.5, decay_n = 0.73;
    double regrowth_a = 0.95, regrowth_b = 19.05, regrowth_c = -0.05, regrowth_f = 0.25;

    // Pore pressure (section 4.6; Dunne 1991).
    double hydraulic_conductivity_m_hr = 0.4;
    double drainable_porosity = 0.4;
    double hollow_cone_radius_m = 150.0;
    double stability_radial_distance_m = 50.0;
    int storms_per_year = 62;
    double mean_storm_intensity_mm_hr = 1.7;
    double mean_storm_duration_hr = 20.0;

    // Fire (section 4.5; Agee & Flewelling 1983, Teensma 1987, Benda 1994).
    double fire_point_recurrence_yr = 250.0;
    double mean_fire_size_km2 = 30.0;
    double unburned_fraction = 0.3;
    // Relative flammability by forest age (PLACEHOLDER values; the paper gives
    // only the order: highest < 20 yr, least 50-150 yr, higher > 150 yr).
    double flammability_under_20_yr = 3.0, flammability_20_50_yr = 1.5,
           flammability_50_150_yr = 1.0, flammability_over_150_yr = 2.0;

    // Routing (sections 4.7-4.8).
    double landslide_volume_m3 = 1200.0;
    double first_order_length_m = 250.0, second_order_length_m = 300.0;
    double channel_creep_m2_yr = 0.0032;        // per side
    double fluvial_removal_fraction = 0.25;     // their 20-30 %

    std::uint64_t seed = 1;
};

class BendaDunneSupply
{
public:
    explicit BendaDunneSupply(const BendaDunneSupplyParams& p);

    void step();   // one year
    int year() const { return year_; }

    struct Failure
    {
        int year, cell, slot;
        double depth_m, years_since_fire;
        HollowPathway path;
    };
    struct DebrisFlow
    {
        int year, cell;
        int first_order;           // channel index 0..9
        int second_order;          // 0..2, or -1 if it did not pass through one
        double scour_m3;           // from the channels it passed through
        double volume_m3;          // landslide + scour
        bool to_third;             // delivered to a third- or higher-order channel
    };
    struct Fire { int year, ignition_cell, cells_reached, cells_burned; };

    const std::vector<Failure>& failures() const { return failures_; }
    const std::vector<DebrisFlow>& debris_flows() const { return debris_flows_; }
    const std::vector<Fire>& fires() const { return fires_; }
    void clear_logs() { failures_.clear(); debris_flows_.clear(); fires_.clear(); }

    // Volume delivered to third- and higher-order channels this year, per cell.
    const std::vector<double>& delivered_m3() const { return delivered_; }

    int n_cells() const { return static_cast<int>(cells_.size()); }
    int cell_row(int cell) const { return cells_[cell].row; }
    int cell_col(int cell) const { return cells_[cell].col; }
    double forest_age(int cell) const { return cells_[cell].age; }
    double hollow_depth_m(int cell, int slot) const;
    HollowPathway pathway(int slot) const { return slot_path_[slot]; }
    // First-order channel (0..9) of a slot, or its second-order channel (0..2)
    // for landslide_to_second; -1 for landslide_to_third.
    int slot_channel(int slot) const { return slot_channel_[slot]; }
    double hollow_area_m2(int cell, int slot) const { return cells_[cell].area[slot]; }
    const BendaDunneSupplyParams& params() const { return p_; }
    double first_order_store_m3(int cell, int ch) const { return cells_[cell].first[ch]; }
    double second_order_store_m3(int cell, int ch) const { return cells_[cell].second[ch]; }
    double ignition_rate_per_yr() const { return ignition_rate_; }
    // Totals for the channel-store balance (m^3).
    double total_creep_to_channels_m3() const { return creep_in_; }
    double total_landslide_to_channels_m3() const { return slide_in_; }
    double total_scoured_m3() const { return scoured_; }
    double total_channel_store_m3() const;

    // The 100 hollows' fixed properties (the same in every cell).
    struct HollowProps
    {
        double tan_theta, sin_theta, cos_theta;
        double tan_phi, cohesion_kpa, gamma_d;
        double initial_depth_m;
    };
    const HollowProps& hollow(int slot) const { return props_[slot]; }

    // Model equations (public for testing).
    double depth_from_area(double area_m2) const;        // eq. 2
    double area_from_depth(double z_m) const;            // its inverse
    double root_fraction(double r_yr) const;             // min(D + R, 1), eqs. 4-5
    double root_cohesion_kpa(double r_yr, double z_m) const;   // eq. 6
    double saturated_ratio(const HollowProps& h, double z_m, double intensity_m_hr,
                           double duration_hr) const;    // M from eqs. 7-10
    double factor_of_safety(const HollowProps& h, double z_m, double m, double root_kpa) const;   // eq. 1

private:
    struct Cell
    {
        int row = 0, col = 0;
        double age = 0.0;
        std::vector<double> area;          // hollow cross-section area (m^2), per slot
        std::array<double, 10> first{};    // first-order stores (m^3)
        std::array<double, 3> second{};
    };
    double flammability(double age) const;
    void fires_this_year();
    void route(Cell& c, int ci, int slot);

    BendaDunneSupplyParams p_;
    std::mt19937_64 rng_;
    std::vector<Cell> cells_;
    std::vector<HollowProps> props_;
    std::vector<HollowPathway> slot_path_;
    std::vector<int> slot_channel_;        // first-order channel (0..9) or second-order (0..2), -1 none
    double gamma_w_ = 9.81, cot_psi_ = 0.0, tan_psi_ = 0.0;
    double ignition_rate_ = 0.0;
    int year_ = 0;
    std::vector<Failure> failures_;
    std::vector<DebrisFlow> debris_flows_;
    std::vector<Fire> fires_;
    std::vector<double> delivered_;
    double creep_in_ = 0.0, slide_in_ = 0.0, scoured_ = 0.0;
};

// First-order channel c of a cell: 0,1 and 3,4 and 6,7 join second-order
// channels 0, 1, 2 at acute angles; 2 and 5 join second-order 0 and 1 at high
// angles; 8 and 9 join third- or higher-order channels directly.
inline int bd_second_order_of_first(int c) { return c < 3 ? 0 : (c < 6 ? 1 : (c < 8 ? 2 : -1)); }
inline bool bd_first_is_high_angle(int c) { return c == 2 || c == 5; }

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif  // LSDTT_COSMO_STORAGE_BENDA_DUNNE_CPU_HPP
