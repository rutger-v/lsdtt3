// lsdtt_cosmo_storage_hollow_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Hollows of the cosmogenic sand-storage tracer: where they are and how much
// they hold.
//
// PLACEMENT. One hollow at the head (upslope tip) of every first-order channel
// of the storage network: the head pixel of every link that no other link
// feeds. The number of hollows is therefore set by the channel-initiation
// threshold. The hollow traps from the sediment the head pixel receives from
// its upslope pixels (StorageNetwork::lateral at the head).
//
// CAPACITY, two end members:
//   prescribed  every hollow holds capacity_m3 over an area of
//               capacity_m3 / colluvium_depth_m.
//   geometric   the hollow is the PATCH of pixels upslope of the head that are
//               steeper than critical_gradient and connected to the head
//               through steep pixels along their D8 flow paths: a pixel is in
//               the patch if its gradient exceeds the critical value and its
//               D8 receiver is the head or is itself in the patch. Capacity =
//               patch area x colluvium_depth_m. A head with no steep donor has
//               no patch and no hollow.
// The gradient is any per-pixel gradient raster (m/m) on the flow grid; the
// CLI passes the 3x3 surface gradient. NaN / nodata pixels are never steep.
//
// THE STORE (HollowModel). Each hollow is a stratigraphic stack (1a) of the
// hollow's area. Every year it takes, from the lateral input of its head pixel
// (the sediment from the head's upslope pixels; StorageModel::exchange_head),
//     trapped = min(Q (1 - V / V_max), V_max - V)
// where Q is that input's bulk and V the mass already held; the rest passes
// on to the channel. With Q constant this is V_n = V_max (1 - (1 - Q/V_max)^n)
// after n years from empty: fast filling at first, slower as it fills (the
// continuous form is V_max (1 - exp(-Q t / V_max))). Trapped sediment keeps
// the composition of the head input (concentration and quartz share) and is
// gathered over packet_interval_yr, then laid as one deposit at the end of
// the packet; production at depth then acts on it, at the hollow's own
// surface production. A failure (evacuate) releases the whole wedge, pending
// packet included, as a flux marked as stored.
//
// FAILURE is storm-driven, on the flood stream of reach_capacity
// (GumbelFloodForcing, same seed): a year is a STORM year at a hollow when the
// Gumbel variate of that year (basin-wide, or of the hollow's first-order link
// when floods are per link) reaches that of the trigger return period T_s,
// which happens with probability 1/T_s. In a storm year each hollow fails with
// probability q = T_s / R, R the mean recurrence interval, drawn from the same
// counter-based hash keyed by (year, -2 - head pixel); so every hollow fails
// on average once in R years, failures cluster in storm years, and the
// failures never depend on model state, capacity or which run asks. A failing
// hollow is emptied first, then traps from that year's upslope supply (so it
// starts to refill at once), and its whole wedge joins what passes on to the
// channel head that year. R = 0: no failures.
// T_s and R are placeholders to be set per system (Benda & Dunne 1997a: hollow
// failure intervals 500-4000 yr, mean about 2500).
//
// FAILURE SINK. If a HollowFailureSink is set, a failed wedge goes to it (for
// example a valley-floor model that turns failures into debris flows) instead
// of joining the head flux; trapping and the failures themselves are
// unchanged. With no sink the model behaves exactly as above.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_HOLLOW_CPU_HPP
#define LSDTT_COSMO_STORAGE_HOLLOW_CPU_HPP

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

#include "lsdtt_cosmo_storage_network_cpu.hpp"
#include "lsdtt_cosmo_storage_reach_capacity_cpu.hpp"
#include "lsdtt_cosmo_storage_stratigraphy_cpu.hpp"

namespace lsdtt
{

class lsdtt_flow_base;
class lsdtt_raster_cpu;

namespace cosmo_storage
{

enum class HollowGeometry
{
    prescribed,
    geometric
};

struct HollowPlacementParams
{
    HollowGeometry geometry = HollowGeometry::prescribed;
    double capacity_m3 = 500.0;          // prescribed
    double critical_gradient = 0.4;      // geometric, m/m
    double colluvium_depth_m = 1.0;      // area = capacity / depth (prescribed); capacity = area x depth (geometric)
};

struct Hollow
{
    std::int64_t head = -1;              // flat index of the channel head pixel
    std::int32_t link = -1;              // the first-order link it feeds
    std::int64_t n_upslope = 0;          // pixels draining through the head, head included
    std::vector<std::int64_t> patch;     // geometric: patch pixels (flat), empty if prescribed
    double capacity_m3 = 0.0;
    double area_m2 = 0.0;
};

struct HollowSet
{
    std::vector<Hollow> hollows;         // in the order of the network's links
    std::int64_t n_first_order_heads = 0;
    std::int64_t n_heads_without_hollow = 0;   // geometric heads with no steep patch
};

// Throws std::invalid_argument if the flow has no s_vector, the gradient is
// missing (geometric) or not on the flow's grid, or a parameter is not
// positive and finite.
HollowSet place_hollows(const lsdtt_flow_base& flow,
                        const StorageNetwork& net,
                        const lsdtt_raster_cpu* gradient,
                        const HollowPlacementParams& p);

// Per pixel: index into set.hollows of the hollow whose patch holds it, -1
// elsewhere (geometric patches only).
std::vector<std::int32_t> hollow_patch_index(const HollowSet& set, std::int64_t n_pixels);

// Receives the wedge of every hollow failure when set on a HollowModel.
class HollowFailureSink
{
public:
    virtual ~HollowFailureSink() = default;
    // link: the hollow's first-order link; head: its head pixel (flat); wedge:
    // the released flux (marked stored); t: the model time.
    virtual void receive_failure(std::int32_t link, std::int64_t head, const Flux& wedge, double t) = 0;
};

struct HollowStoreParams
{
    double fill_density_kg_m3 = 1800.0;
    int packet_interval_yr = 10;         // years of trapped sediment per deposit
    // Failure (see above). The seed and basin_wide setting should be those of
    // the floods so that hollows fail in the flood stream's storms.
    double trigger_return_period_yr = 20.0;   // T_s >= 1
    double mean_recurrence_yr = 2500.0;       // R >= T_s; 0: hollows never fail
    std::uint64_t seed = 1;
    bool basin_wide_storms = true;
};

struct HollowTotals
{
    double supplied_g = 0.0;   // head input reaching the hollows
    double trapped_g = 0.0;
    double released_g = 0.0;   // by failures
    long n_deposits = 0, n_failures = 0;
};

class HollowModel : public StorageModel
{
public:
    // production[i]: surface production at hollow i (set.hollows order).
    // Throws std::invalid_argument on a size mismatch, a hollow not at the
    // head of a first-order link of net, or a bad parameter.
    HollowModel(const StorageNetwork& net,
                const NetworkSources& sources,
                const HollowSet& set,
                const std::vector<std::array<PathwayProduction, kNuclides>>& production,
                const HollowStoreParams& params);

    bool acts_on_heads() const override { return true; }
    void exchange_head(std::int32_t link, Flux& head_lateral, double t) override;

    // Releases hollow i's whole wedge (and pending packet) at time t; the
    // hollow restarts empty. The returned flux is marked as stored.
    Flux evacuate(std::size_t i, double t);

    // True if hollow i fails in year `year` (stateless; see FAILURE).
    bool fails(std::size_t i, std::int64_t year) const;
    bool storm(std::int32_t link, std::int64_t year) const
    {
        return forcing_.variate(year, link) >= storm_variate_;
    }
    // If set, every failure is appended as (year, hollow index, bulk g released).
    struct FailureRecord { std::int64_t year; std::int32_t hollow; double released_g; };
    void set_failure_log(std::vector<FailureRecord>* log) { failure_log_ = log; }
    // If set, failed wedges go to the sink instead of the head flux; null
    // (the default) restores the head flux.
    void set_failure_sink(HollowFailureSink* sink) { sink_ = sink; }

    std::size_t n_hollows() const { return hollows_.size(); }
    std::int32_t hollow_of_link(std::int32_t link) const
    {
        return link >= 0 && static_cast<std::size_t>(link) < hollow_of_link_.size() ? hollow_of_link_[link] : -1;
    }
    double capacity_g(std::size_t i) const { return hollows_[i].capacity_g; }
    double stored_g(std::size_t i) const;
    double total_stored_g() const;
    double total_capacity_g() const;
    // Atoms held (the network's atom units: weight x concentration), nuclide n.
    double atoms(std::size_t i, int n) const;
    const StratigraphicStack& stack(std::size_t i) const { return *hollows_[i].stack; }
    const Flux& pending(std::size_t i) const { return hollows_[i].pending; }
    const HollowTotals& totals() const { return totals_; }
    void reset_totals() { totals_ = {}; }

private:
    struct State
    {
        std::int64_t head = -1;
        std::int32_t link = -1;
        double area_cm2 = 0.0;
        double capacity_g = 0.0;
        std::unique_ptr<StratigraphicStack> stack;
        Flux pending;
        int packet_years = 0;
    };
    void lay_packet(State& h, double t);

    HollowStoreParams params_;
    GumbelFloodForcing forcing_;
    double storm_variate_ = 0.0;
    double fail_probability_ = 0.0;   // per hollow in a storm year
    std::vector<FailureRecord>* failure_log_ = nullptr;
    HollowFailureSink* sink_ = nullptr;
    double weight_to_grams_;
    std::vector<State> hollows_;
    std::vector<std::int32_t> hollow_of_link_;
    HollowTotals totals_;
};

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif
