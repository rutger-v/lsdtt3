// lsdtt_cosmo_storage_event_fill_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// event_fill: a valley-floor store filled only by events (debris flows,
// landslide fills) and emptied by a channel that incises and widens into it.
//
// HYBRID MODEL (D16). event_fill is not a published model; it combines:
//   * Benda & Dunne's debris-flow rules: debris flows scour first- and
//     second-order channels to bedrock and deposit where the channel gradient
//     falls below tan 3.5 deg = 0.061 (Benda, L. and Dunne, T. (1997a)
//     Stochastic forcing of sediment supply to channel networks from
//     landsliding and debris flow. Water Resources Research 33(12),
//     2849-2863; Benda, L. and Dunne, T. (1997b) Stochastic forcing of
//     sediment routing and storage in channel networks. Water Resources
//     Research 33(12), 2865-2880);
//   * the two removal phases of Croissant et al. (2017): a channel first
//     incises vertically through a fresh fill in a slot about 0.3 of the
//     valley width, then widens laterally into the remaining fill (Croissant,
//     T., Lague, D., Steer, P. and Davy, P. (2017) Rapid post-seismic
//     landslide evacuation boosted by dynamic river width. Nature Geoscience
//     10, 680-684, doi:10.1038/ngeo3005);
//   * the survivors of Lancaster & Casebeer (2007): fill outside a debris
//     flow's path survives the flow, so old valley fill persists beside young
//     fill (Lancaster, S. T. and Casebeer, N. E. (2007) Sediment storage and
//     evacuation in headwater valleys at the transition between debris-flow
//     and fluvial processes. Geology 35(11), 1027-1030);
//   * the hollow stores of this tracer as one event source (the hollows'
//     failures become debris flows).
//
// FLOOR. A link's valley floor (area F, mean width W = F / L) is divided into
// STRIPS across the valley, ordered from the channel side (x = 0) outward,
// each with a width fraction (they sum to 1) and a StratigraphicStack per unit
// area (two classes: quartz, which carries the counted atoms per gram of
// quartz, and the rest). A strip is split where an operation needs a
// boundary; neighbours merge when both are bare or their stacks are bitwise
// equal. Splits and merges are exact because the stacks are per unit area.
//
// ONE REMOVAL PRIMITIVE. cut_to_level(x, z) cuts every strip in [0, x) down to
// level z (g cm^-2 above bedrock), from the top, after splitting at x. A cut
// to 0 removes whole columns and delivers exactly their depth-integrated
// atoms (StratigraphicStack::column).
//
// ONE LINK (EventFillReach). The channel has a bed level z_c (g cm^-2 above
// bedrock) and occupies the slot [0, s) of the floor.
//   * Deposition: a sheet of uniform thickness over the whole floor. Then
//     z_c = thickness of strip 0 and s = s0. PLACEHOLDER rule: a sheet has
//     uniform thickness over the whole floor (it does not fill the slot
//     first). PLACEHOLDER rule: every new deposit resets the slot to s0, after
//     Croissant et al. (2017), whose channels in fresh fills narrow to about
//     0.3 of the valley width.
//   * Debris-flow scour: cut_to_level(p, max(0, z_c - d_s)) with p the path
//     fraction (at most 1 - sigma); then z_c = that level, s = max(s, p).
//     d_s = 0 scours to bedrock (Benda & Dunne 1997a).
//   * Flood flush: cut_to_level(s, max(0, z_c - d_f)).
//   * Croissant phase 1, slot incision at a prescribed rate r_i:
//     cut_to_level(s, max(0, z_c - r_i * 1 yr)).
//   * Croissant phase 2, only when z_c = 0: the slot widens by
//     2 r_b / W (two banks) up to 1 - sigma, either by cutting the nearest
//     fill to bedrock (nearest_first) or by removing the same share of every
//     fill strip's width as whole columns (proportional: Croissant's "random
//     lateral erosion" in expectation). PLACEHOLDER rule: phase 2 starts only
//     when the slot reaches bedrock (z_c = 0); Croissant et al. (2017) report
//     the vertical-to-lateral transition after about 50-70 % of a fill has
//     gone.
//   * The outer stranded fraction sigma of the floor is never touched
//     (Croissant et al. 2017: up to 0.1 in their extreme case).
//
// RESIDENCE. Every release carries (bulk g, time since deposition in this
// link) pieces; a redeposited grain is dated from its last deposition.
// residence_statistics summarises a set of pieces, mass weighted.
//
// THE NETWORK MODEL (EventFillModel). One EventFillReach per link, composed
// with the active bed as reach_capacity is: full run = hollows (if any) +
// active bed + event_fill; reference run = active bed. Only events put
// material into the floors, so with no events nothing is stored, exchange()
// returns without touching the flux, and the full run equals the reference
// bit for bit at every pixel.
//   * Valley width W_v = r_v k A^b per pixel (the reach_capacity width law);
//     floor area F = sum of W_v x flow length over the link, length L = sum
//     of the flow lengths, mean width W = F / L.
//   * Event sources: hollow failures (HollowModel's failure sink: the wedge
//     becomes a debris flow entering the hollow's first-order link), and
//     prescribed events by year and link (debris flows, or landslide fills: a
//     sheet in the link, no scour).
//   * Debris flows walk downstream in the year they start (links are visited
//     upstream first; a flow passed on waits in the receiving link's pending
//     flux). In a link of gradient g >= G_dep (0.061 = tan 3.5 deg, below
//     which Benda & Dunne (1997a) find debris flows deposit) the flow scours a
//     path of width w_path (fraction min(1 - sigma, w_path / W)) down to
//     max(0, z_c - d_s), d_s = 0 to bedrock (Benda & Dunne 1997a); the
//     scoured material joins the flow. With geometry sheet the whole flow
//     moves on; with geometry wedge a share 1 - exp(-L / l_w) is deposited in
//     the link and the rest moves on. In a link with g < G_dep the whole flow
//     is deposited, with no scour (PLACEHOLDER rule: a debris flow does not
//     scour the link it stops in). Past a network outlet the rest leaves with
//     that year's outlet flux.
//   * A debris-flow path narrower than the slot (w_path / W < s) leaves the
//     fill in [path, s) above the new z_c = 0; the next slot incision or
//     flush (cut_to_level(s, ...)) takes it in one cut, which in a link the
//     flow passes is the same year (steps 4-5 below). With no incision, no
//     flush and the proportional riser order it is never taken (it is inside
//     the slot, where proportional retreat does not act).
//   * Prescribed events are borrowed: their mass is created with the
//     composition of the link's lateral input (atoms per weight and quartz
//     share of StorageNetwork::link_lateral; PLACEHOLDER rule: prescribed
//     events carry the link's lateral-input composition) and repaid by
//     withholding withhold_fraction of the link's outflow in this and later
//     years, as in reach_capacity, so the long-term supply equals the erosion
//     budget.
//   * Floods come from GumbelFloodForcing seeded exactly as HollowModel seeds
//     its storms (the seed, no other mixing), basin-wide or per link, so
//     flushes fall in the hollows' storm years. event_fill draws nothing else.
//
// One year at link l (exchange, after the hollows and the active bed):
//   1. repay debt; 2. this year's prescribed landslide fills; 3. debris flows
//   arriving at l (hollow failures, prescribed, passed from upstream);
//   4. flood flush, if this year's flood reaches the flush return period;
//   5. slot incision (phase 1); 6. riser retreat once z_c = 0 (phase 2);
//   7. everything released in 4-6 joins the flux, marked as stored.
//
// Units: thickness and level g cm^-2 (metres * fill density / 10); area m^2;
// mass g; time yr. Gradients are dimensionless (m/m).
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_EVENT_FILL_CPU_HPP
#define LSDTT_COSMO_STORAGE_EVENT_FILL_CPU_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "lsdtt_cosmo_storage_hollow_cpu.hpp"
#include "lsdtt_cosmo_storage_network_cpu.hpp"
#include "lsdtt_cosmo_storage_reach_capacity_cpu.hpp"
#include "lsdtt_cosmo_storage_stratigraphy_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

// Classes in an event-fill stack: 0 quartz (atoms per gram of quartz), 1 the
// rest, as in ReachCapacityModel.
constexpr int kEventFillClasses = 2;

// Material leaving a floor: totals over the floor, not per unit area.
struct FloorRelease
{
    std::vector<double> mass_g;                              // per class, g
    std::vector<std::array<double, kNuclides>> atoms;        // per class, atoms
    std::vector<std::pair<double, double>> pieces;           // (bulk g, time stored yr)

    FloorRelease();
    double bulk_g() const;
    FloorRelease& operator+=(const FloorRelease& o);
};

// Adds a release to a flux: bulk, weight = mass_g[0] / weight_to_grams,
// atoms[n] += atoms[0][n] / weight_to_grams, stored += bulk.
void add_release(Flux& f, const FloorRelease& r, double weight_to_grams);

struct EventFillStrip
{
    double width_fraction;
    StratigraphicStack stack;    // per unit area
};

class EventFillFloor
{
public:
    // One bare strip of width 1. production: surface production at the store.
    EventFillFloor(double floor_area_m2,
                   const std::array<PathwayProduction, kNuclides>& production,
                   double t_start);

    // Puts a boundary at x (fraction of the floor width from the channel
    // side; snaps to an existing boundary within 1e-12) and returns the index
    // of the first strip at or after x (strips().size() at the far edge).
    std::size_t split_at(double x);

    // A sheet of `thickness` (g cm^-2) on every strip.
    void deposit_sheet(double t, double thickness,
                       const std::vector<double>& class_fractions,
                       const std::vector<std::array<double, kNuclides>>& class_conc);

    // Cuts every strip in [0, x) down to `level` (g cm^-2 above bedrock),
    // from the top; level 0 removes whole columns.
    FloorRelease cut_to_level(double t, double x, double level);

    // Every strip in [x0, x1) loses `share` of its width as whole columns; the
    // freed width becomes one bare strip at x0.
    FloorRelease remove_columns_proportional(double t, double x0, double x1, double share);

    // Turns `width` of bare floor, taken from the channel side, into a new
    // strip at the far side holding one deposit of `thickness`. Throws if
    // there is not enough bare floor. Returns the width placed (equal to
    // `width` except that a bare remainder narrower than 1e-12 is absorbed).
    double add_far_strip(double t, double width, double thickness,
                         const std::vector<double>& class_fractions,
                         const std::vector<std::array<double, kNuclides>>& class_conc);

    // Merges neighbours that are both bare, or whose stacks are bitwise equal
    // (same_column); drops strips of zero width.
    void merge_neighbours();

    // Exact update of every strip to time t (stacks are otherwise updated
    // lazily, only when an operation touches them).
    void advance_to(double t);

    const std::vector<EventFillStrip>& strips() const { return strips_; }
    double floor_area_m2() const { return area_m2_; }
    double stored_g() const;                       // bulk
    // Total atoms of class c, nuclide n, each strip at its last update.
    double atoms(int c, int n) const;
    double class_mass_g(int c) const;
    // (bulk g, age yr) of every deposit in every strip, age = t - t_deposited.
    void inventory(double t, std::vector<std::pair<double, double>>& out) const;
    // Width fraction of [x0, x1) covered by strips that hold material.
    double fill_width(double x0, double x1) const;
    // Thickness of the strip that contains x (g cm^-2).
    double thickness_at(double x) const;
    // Bulk mass above `level` in [x0, x1) (g), for terrace reporting.
    double mass_above(double x0, double x1, double level) const;

private:
    double strip_area_cm2(double width) const { return width * area_m2_ * 1.0e4; }
    void accumulate(const Released& r, double area_cm2, FloorRelease& out) const;
    StratigraphicStack bare(double t) const
    { return StratigraphicStack(prod_, kEventFillClasses, t); }

    double area_m2_;
    std::array<PathwayProduction, kNuclides> prod_;
    std::vector<EventFillStrip> strips_;
};

enum class RiserRetreatOrder { nearest_first, proportional };

// Library units: g cm^-2 and yr, except the riser rate (m yr^-1, compared
// with the valley width in m).
struct EventFillReachParams
{
    // Croissant et al. (2017): channels in fresh fills down to ~0.3 of the
    // valley width (their Fig. 1 and text).
    double slot_width_fraction = 0.3;
    // PLACEHOLDER: 0.2 m/yr at 1800 kg m^-3 = 36 g cm^-2 yr^-1; Benda & Dunne
    // (1997b, section 4.1) give the example of a 4.0 m deposit eroded in 20 yr.
    double incision_rate = 36.0;
    // PLACEHOLDER as a riser rate: 0.06 m/yr per bank, from the terrace bank
    // erosion of Benda & Dunne (1997b, section 3.2).
    double riser_retreat_rate_m_yr = 0.06;
    // PLACEHOLDER: nearest_first; proportional is the other choice.
    RiserRetreatOrder order = RiserRetreatOrder::nearest_first;
    // Croissant et al. (2017): up to 0.1 in their extreme case.
    double stranded_fraction = 0.0;
    // PLACEHOLDER: 0.5 m (90 g cm^-2 at 1800 kg m^-3), equal to Benda &
    // Dunne's (1997b) 0.5 m active layer; 0 = no flush.
    double flood_scour_depth = 90.0;
    // PLACEHOLDER: a flush in floods of return period >= 10 yr.
    double flood_return_period_yr = 10.0;
    // 0 = to bedrock: Benda & Dunne (1997a) scour first- and second-order
    // channels to bedrock; applied here to every link.
    double debris_flow_scour_depth = 0.0;
};

class EventFillReach
{
public:
    EventFillReach(double floor_area_m2, double length_m,
                   const std::array<PathwayProduction, kNuclides>& production,
                   const EventFillReachParams& p, double t_start);

    // A sheet of `thickness` (g cm^-2) over the floor; z_c = thickness of
    // strip 0, s = s0.
    void deposit(double t, double thickness,
                 const std::vector<double>& class_fractions,
                 const std::vector<std::array<double, kNuclides>>& class_conc);
    // Scour along a debris-flow path covering `path_fraction` of the floor
    // from the channel side (capped at 1 - sigma).
    FloorRelease debris_flow_scour(double t, double path_fraction);
    // Flood flush of the slot (call in flood years; see flood_flushes).
    FloorRelease flood_flush(double t);
    // One year of slot incision (Croissant phase 1) then, if the slot is at
    // bedrock, riser retreat (phase 2). If incised_g is given it receives the
    // bulk of the phase-1 part (the rest of the release is phase 2).
    FloorRelease evolve_year(double t, double* incised_g = nullptr);

    // True if a flood of Gumbel reduced variate y flushes the slot: y >= the
    // reduced variate of flood_return_period_yr.
    bool flood_flushes(double gumbel_variate) const { return gumbel_variate >= flush_variate_; }

    double mean_valley_width_m() const { return floor_.floor_area_m2() / length_m_; }
    double channel_level() const { return z_c_; }
    double slot_fraction() const { return s_; }
    // Fill above z_c outside the slot [0, s), g.
    double terrace_g() const;
    EventFillFloor& floor() { return floor_; }
    const EventFillFloor& floor() const { return floor_; }
    const EventFillReachParams& params() const { return p_; }

private:
    EventFillFloor floor_;
    double length_m_;
    EventFillReachParams p_;
    double flush_variate_;
    double z_c_ = 0.0;
    double s_;
};

struct ResidenceStatistics
{
    double mass_g = 0.0;
    double mean_yr, sd_yr, cv, median_yr, p90_yr, p90_over_median;
    double tail_slope, tail_min_yr;
    std::size_t n_pieces = 0;
};

// The n log-spaced times from tmin to tmax (the last is tmax exactly) at which
// residence_statistics evaluates the exceedance curve.
std::vector<double> residence_tail_grid(double tmin, double tmax, int n = 20);

// Mass-weighted statistics of (mass g, time yr) pieces. sd is the population
// (weighted) standard deviation. Quantiles by compute_weighted_quantile (lower
// weighted quantile). tail_slope = OLS slope (compute_linear_regression) of
// log10 P(T >= t) on log10 t at residence_tail_grid(tail_min_yr, largest t);
// NaN if the largest t is not above tail_min_yr. P(T >= t) rather than
// P(T > t) so the largest t has a finite logarithm.
ResidenceStatistics residence_statistics(const std::vector<std::pair<double, double>>& pieces,
                                         double tail_min_yr);

enum class EventFillGeometry { sheet, wedge };

// Library units except where named: the reach parameters in g cm^-2 and yr
// (the caller converts from metres with the fill density).
struct EventFillParams
{
    // Valley width W_v = r_v k A^b (A in m^2), as reach_capacity.
    double width_coefficient = 1.1265e-3;
    double width_exponent = 0.4466;
    double valley_to_channel_width_ratio = 10.0;
    double fill_density_kg_m3 = 1800.0;
    EventFillReachParams reach;
    // Benda & Dunne (1997a): debris flows deposit where the channel gradient
    // falls below 3.5 deg (tan 3.5 deg = 0.061, m/m).
    double deposition_gradient = 0.061;
    EventFillGeometry geometry = EventFillGeometry::wedge;
    // PLACEHOLDER: e-folding length of wedge deposition (m).
    double wedge_length_m = 1000.0;
    // PLACEHOLDER: width of a debris flow's scour path (m).
    double debris_flow_path_width_m = 5.0;
    bool basin_wide_floods = true;
    std::uint64_t seed = 1;                  // as HollowStoreParams::seed (no other mixing)
    double withhold_fraction = 0.5;          // (0, 1]
    double record_from_yr = 0.0;             // residence statistics from here (end of spin-up)
    double inventory_interval_yr = 500.0;    // whole years >= 1
};

struct EventFillEvent
{
    enum class Type { debris_flow, landslide };
    std::int64_t year = 0;
    std::int32_t link = -1;
    double volume_m3 = 0.0;
    Type type = Type::landslide;
};

// "debris_flow" or "landslide"; anything else throws std::invalid_argument.
EventFillEvent::Type event_fill_event_type(const std::string& name);

struct EventFillTotals
{
    double hollow_debris_flow_g = 0.0;   // hollow wedges received
    double prescribed_g = 0.0;           // prescribed events (= borrowed)
    double borrowed_g = 0.0, withheld_g = 0.0;
    // Atoms (network units) borrowed with prescribed events and withheld.
    std::array<double, kNuclides> borrowed_atoms{{0.0, 0.0, 0.0}}, withheld_atoms{{0.0, 0.0, 0.0}};
    double deposited_g = 0.0;            // all deposits (debris flows and landslides)
    double scoured_g = 0.0, flushed_g = 0.0, incised_g = 0.0, riser_g = 0.0;
    double debris_flow_exported_g = 0.0; // left past a network outlet
    long n_debris_flows = 0, n_landslides = 0, n_flush_link_years = 0;
};

// Per link, over the whole run.
struct EventFillLinkTotals
{
    long flows_in = 0;           // debris flows reaching the link
    long flows_scouring = 0;     // ... passing it with g >= G_dep
    long flows_depositing = 0;   // ... depositing in it (all, or a wedge share)
    long landslides = 0;
    long flush_years = 0;        // years a flush acted on fill
    double deposited_debris_flow_g = 0.0, deposited_landslide_g = 0.0;
    double scoured_g = 0.0, flushed_g = 0.0, incised_g = 0.0, riser_g = 0.0;
    double exported_g = 0.0;     // debris flow passed beyond a network outlet
};

struct EventFillPiece
{
    std::int32_t link;
    double mass_g;
    double time_yr;     // transit: time since deposition in the link; inventory: age
};

class EventFillModel : public StorageModel, public HollowFailureSink
{
public:
    // drainage_area_m2, flow_length_m: per pixel. link_gradient and
    // link_production: by link id (link_production may hold one entry for
    // every link). Throws std::invalid_argument on a bad parameter or event.
    EventFillModel(const StorageNetwork& net, const NetworkSources& sources,
                   const std::vector<double>& drainage_area_m2,
                   const std::vector<double>& flow_length_m,
                   const std::vector<double>& link_gradient,
                   const std::vector<std::array<PathwayProduction, kNuclides>>& link_production,
                   const std::vector<EventFillEvent>& events,
                   const EventFillParams& p);

    void begin_year(double t) override;
    void exchange(std::int32_t link, Flux& f, double t) override;
    void end_year(double t) override;
    void receive_failure(std::int32_t link, std::int64_t head, const Flux& wedge, double t) override;

    const EventFillReach& reach(std::int32_t link) const { return *reaches_.at(static_cast<std::size_t>(link)); }
    double link_length_m(std::int32_t link) const { return length_m_.at(static_cast<std::size_t>(link)); }
    double link_gradient(std::int32_t link) const { return gradient_.at(static_cast<std::size_t>(link)); }
    const EventFillTotals& totals() const { return totals_; }
    const EventFillLinkTotals& link_totals(std::int32_t link) const { return link_totals_.at(static_cast<std::size_t>(link)); }
    double total_stored_g() const;
    // Atoms held (the network's atom units: weight x concentration).
    double total_atoms(int n) const;
    double total_debt_g() const;
    double debt_g(std::int32_t link) const { return debt_.at(static_cast<std::size_t>(link)); }
    // Per class (0 quartz, 1 the rest): mass deposited, released and held.
    double class_deposited_g(int c) const { return class_deposited_[c]; }
    double class_released_g(int c) const { return class_released_[c]; }
    double class_stored_g(int c) const;
    const std::vector<EventFillPiece>& transit_pieces() const { return transit_; }
    const std::vector<EventFillPiece>& inventory_pieces() const { return inventory_; }
    // If set, the flood variate of every year is appended in begin_year: the
    // basin variate, or (flood_extent link) every link's, in link order.
    void set_flood_log(std::vector<double>* log) { flood_log_ = log; }
    const GumbelFloodForcing& forcing() const { return forcing_; }
    const EventFillParams& params() const { return p_; }

private:
    void deposit_flux(std::int32_t link, const Flux& d, double t, bool landslide);
    void record(std::int32_t link, const FloorRelease& r, double t);
    void count_release(const FloorRelease& r);
    Flux borrow(std::int32_t link, double mass_g);

    const StorageNetwork* net_;
    EventFillParams p_;
    double weight_to_grams_;
    GumbelFloodForcing forcing_;
    std::vector<std::unique_ptr<EventFillReach>> reaches_;   // by link id
    std::vector<double> length_m_, gradient_, path_fraction_, floor_cm2_;
    std::vector<double> debt_;
    std::vector<Flux> pending_;
    std::vector<long> pending_n_;
    std::vector<Flux> due_;              // this year's landslide fill per link
    std::vector<long> due_n_;
    std::vector<EventFillEvent> events_; // sorted by year
    std::size_t next_event_ = 0;
    std::int64_t year_ = 0;
    double basin_y_ = 0.0;
    std::vector<double>* flood_log_ = nullptr;
    EventFillTotals totals_;
    std::vector<EventFillLinkTotals> link_totals_;
    std::array<double, kEventFillClasses> class_deposited_{{0.0, 0.0}}, class_released_{{0.0, 0.0}};
    std::vector<EventFillPiece> transit_, inventory_;
};

// Mean channel gradient of every link (m/m), by link id: (z(head) -
// z(receiver of the outlet pixel)) / the sum of the link's flow lengths; at a
// network outlet the last pixel replaces the receiver and its own flow length
// is left out; 0 for a one-pixel link at a network outlet.
std::vector<double> link_mean_gradient(const StorageNetwork& net,
                                       const std::vector<double>& elevation_m,
                                       const std::vector<double>& flow_length_m);

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif  // LSDTT_COSMO_STORAGE_EVENT_FILL_CPU_HPP
