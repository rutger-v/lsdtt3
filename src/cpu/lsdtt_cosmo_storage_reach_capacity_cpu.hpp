// lsdtt_cosmo_storage_reach_capacity_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// reach_capacity: event storage in the valley floor of each link.
//
// GEOMETRY. Channel width W_c = k A^b (A drainage area, m^2). The valley floor
// is valley_to_channel_width_ratio * W_c wide, so a link's floor area is the
// sum over its pixels of that width times the pixel's flow length (cell size,
// or its diagonal). Capacity = floor area * max_storage_thickness.
//
// FLOODS. Each year brings one flood, drawn from the Gumbel (extreme value
// type I) distribution of annual maxima. Gumbel (1941) introduced this
// distribution for the frequency analysis of annual flood peaks:
//   Gumbel, E. J. (1941). The return period of flood flows. Annals of
//   Mathematical Statistics 12(2), 163-190. doi:10.1214/aoms/1177731747
// A flood with return period T (annual exceedance probability 1/T) has the
// Gumbel reduced variate y = -ln(-ln(1 - 1/T)); the annual draw is
// y = -ln(-ln U) with U ~ U(0, 1).
//
// ASSUMPTION, not from the literature: the package a flood moves is linear
// in its Gumbel magnitude, L(y) = a + b y YEARS OF THE LINK'S MEAN SEDIMENT
// LOAD, fixed by two anchors (return period, years of load) set per system.
// Packages are in years of load, not metres, so that flood volumes track the
// sediment supply in any basin (a fixed thickness over a wide valley floor
// can demand more sediment than a slowly eroding basin supplies). The
// thickness, mass / (floor area * fill density), is capped at
// max_storage_thickness. With the defaults (10 yr, 0.5 yr of load) and
// (100 yr, 5 yr of load), floods below about the 7.8-yr flood move nothing.
// No study in hand gives deposit size as a function of return period, and
// studies of large lowland floodplains find flood duration matters more than
// peak magnitude, so L(y) is a parameter to test.
//
// flood_extent "basin" (default): one draw per year for the whole network,
// as in a regional storm. "link": each link draws its own flood (patchy,
// convective events). The draws come from GumbelFloodForcing, a stateless
// counter-based stream: the flood of (seed, year, link) is a hash of those
// three numbers, so it never depends on model state, on the order links are
// visited, or on which run (instantaneous, reference, full) asks for it.
//
// A flood of package mass M = L(y) * mean load at a link, by default, EITHER
// removes M from the top (most recent first, possibly through several
// deposits, at most the whole stack) OR deposits M over the whole floor
// (capped at the free space); the share of floods that erode is what the
// equilibrium controller adjusts. Alternatively every flood removes
// (removal_multiplier * M) and then deposits M. The deposited mass M = floor area * thickness * fill_density is taken from the flux leaving the link. When M exceeds
//     that year's flux the rest is EXTRA EVENT SUPPLY: it is created with the
//     flux's composition and recorded as a debt, repaid by withholding
//     withhold_fraction of the link's outflow in later years. The long-term
//     supply therefore still equals the erosion budget.
//
// EQUILIBRIUM. Every controller_window_yr the removal multiplier is adjusted
// so that the network's total stored mass moves towards target_fill_fraction
// of the total capacity. Links still gain and lose individually. In relaxed
// mode the target drifts by target_fill_drift_per_kyr after spin-up.
//
// ATOMS. Each link holds a StratigraphicStack with two classes: quartz (which
// carries the counted atoms, per gram of quartz) and the rest. Production in
// storage uses the link's own surface production (its elevation, latitude and
// shielding), supplied by the caller.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_REACH_CAPACITY_CPU_HPP
#define LSDTT_COSMO_STORAGE_REACH_CAPACITY_CPU_HPP

#include <array>
#include <cmath>
#include <cstdint>
#include <memory>
#include <random>
#include <vector>

#include "lsdtt_cosmo_storage_network_cpu.hpp"
#include "lsdtt_cosmo_storage_stratigraphy_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

struct ReachCapacityParams
{
    double width_coefficient = 1.1265e-3;        // m, with A in m^2
    double width_exponent = 0.4466;
    double valley_to_channel_width_ratio = 10.0;
    double max_storage_thickness_m = 2.0;
    double fill_density_kg_m3 = 1800.0;
    // Flood package L(y) = a + b y years of the link's mean load, through two
    // anchors (return period yr, years of load). Placeholders until set for a
    // system.
    double flood_anchor_return_period_1_yr = 10.0;
    double flood_anchor_load_years_1 = 0.5;
    double flood_anchor_return_period_2_yr = 100.0;
    double flood_anchor_load_years_2 = 5.0;
    bool basin_wide_floods = true;               // false: each link draws its own
    // false: every flood erodes (removal_multiplier * h) then deposits h.
    // true: at each link a flood EITHER erodes h OR deposits h; the share that
    // erode is what the equilibrium controller adjusts.
    bool flood_erodes_or_deposits = true;
    double target_fill_fraction = 0.5;
    double target_fill_drift_per_kyr = 0.0;      // relaxed mode (after spin-up)
    double withhold_fraction = 0.5;
    double controller_window_yr = 200.0;
    std::uint64_t seed = 1;
};

struct ReachCapacityTotals
{
    double deposited_g = 0.0, released_g = 0.0;
    double borrowed_g = 0.0, withheld_g = 0.0;
    long n_deposits = 0, n_removals = 0;
    long n_flood_years = 0;          // years with a flood big enough to move sediment
};

// Stateless Gumbel flood forcing (see above).
class GumbelFloodForcing
{
public:
    GumbelFloodForcing(std::uint64_t seed, bool basin_wide) : seed_(seed), basin_wide_(basin_wide) {}
    // U(0,1), open at both ends, for (year, key).
    double uniform(std::int64_t year, std::int64_t key) const;
    // Gumbel reduced variate of the flood at a link in a year (the same for
    // every link when basin-wide).
    double variate(std::int64_t year, std::int32_t link) const
    {
        const double U = uniform(year, basin_wide_ ? -1 : link);
        return -std::log(-std::log(U));
    }
    bool basin_wide() const { return basin_wide_; }
private:
    std::uint64_t seed_;
    bool basin_wide_;
};

class ReachCapacityModel : public StorageModel
{
public:
    // link_production[l]: surface production at link l (indexed by link id;
    // only links in net.links() are used). drainage_area_m2: per pixel.
    // flow_length_m: per pixel, the distance to its receiver.
    ReachCapacityModel(const StorageNetwork& net,
                       const NetworkSources& sources,
                       const std::vector<double>& drainage_area_m2,
                       const std::vector<double>& flow_length_m,
                       const std::vector<std::array<PathwayProduction, kNuclides>>& link_production,
                       const ReachCapacityParams& params);

    void begin_year(double t) override;
    void exchange(std::int32_t link, Flux& f, double t) override;
    void end_year(double t) override;

    // Start the relaxed drift (call at the end of spin-up).
    void start_relaxed(double t) { relaxed_start_ = t; }

    double channel_width_m(double area_m2) const;
    // Gumbel reduced variate of a return period, and the package (years of
    // mean load) a flood of reduced variate y moves (0 below the threshold).
    static double gumbel_reduced_variate(double return_period_yr);
    double flood_load_years(double y) const;
    double mean_load_g(std::int32_t link) const { return mean_load_g_[link]; }
    const GumbelFloodForcing& forcing() const { return forcing_; }
    // If set, every flood variate used at a link is appended (in visit order).
    void set_flood_log(std::vector<double>* log) { flood_log_ = log; }
    double floor_area_m2(std::int32_t link) const { return floor_area_[link]; }
    double capacity_g(std::int32_t link) const;
    double stored_g(std::int32_t link) const;
    double total_capacity_g() const { return total_capacity_g_; }
    double total_stored_g() const;
    double removal_multiplier() const { return removal_multiplier_; }
    double erosion_share() const { return 1.0 / (1.0 + std::exp(-erode_logit_)); }
    double target_fill_fraction(double t) const;
    const ReachCapacityTotals& totals() const { return totals_; }
    void reset_totals() { totals_ = {}; residence_.clear(); }
    // (mass g, time stored yr) of every piece released since reset_totals().
    const std::vector<std::pair<double, double>>& residence() const { return residence_; }
    const StratigraphicStack& stack(std::int32_t link) const { return *stacks_[link]; }

private:
    double g_cm2_from_m(double m) const { return m * params_.fill_density_kg_m3 / 10.0; }

    ReachCapacityParams params_;
    double weight_to_grams_;
    std::vector<double> floor_area_;                       // m^2, by link id
    std::vector<std::unique_ptr<StratigraphicStack>> stacks_;
    std::vector<std::mt19937_64> rng_;
    GumbelFloodForcing forcing_;
    std::int64_t year_ = 0;
    double basin_y_ = 0.0;
    std::vector<double>* flood_log_ = nullptr;
    double flood_a_ = 0.0, flood_b_ = 0.0;
    std::vector<double> debt_g_;
    std::vector<double> mean_load_g_;    // long-term mean bulk load leaving each link, g/yr
    std::vector<std::int32_t> links_;
    double total_capacity_g_ = 0.0;
    double removal_multiplier_ = 1.0;
    double erode_logit_ = 0.0;       // erode-or-deposit mode: logit of the erosion share
    double window_start_ = 0.0;
    double relaxed_start_ = -1.0;
    ReachCapacityTotals totals_;
    std::vector<std::pair<double, double>> residence_;
};

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif  // LSDTT_COSMO_STORAGE_REACH_CAPACITY_CPU_HPP
