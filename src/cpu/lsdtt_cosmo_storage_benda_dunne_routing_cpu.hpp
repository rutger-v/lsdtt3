// lsdtt_cosmo_storage_benda_dunne_routing_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// The oregon_coast_range preset of the storage tracer on a channel network:
// Benda & Dunne's stochastic supply (1997a; BendaDunneSupply) coupled to the
// tracer's sediment budget, and their bed-material routing,
//   Benda, L. and Dunne, T. (1997b). Stochastic forcing of sediment routing
//   and storage in channel networks. Water Resources Research 33(12),
//   2865-2880. doi:10.1029/97WR02387
// The network is the tracer's StorageNetwork. Its links stand for Benda &
// Dunne's third- and higher-order channels, so the channel-initiation
// threshold should be about the area of a third-order basin (their first- and
// second-order channels are inside the statistical cells).
//
// ============================== UPLAND (1997a) ===============================
// BendaDunneUplandModel. A grid of cell_size_m cells is laid over the DEM; a
// cell is in the supply model if any source pixel in it drains to the
// network. Every source pixel (its long-term erosion, with atoms) counts in
// the BUDGET of the cell it lies in, by its own location, not where its
// channel is; the budgets sum to the network's lateral input. Benda & Dunne's
// model sets only WHEN that budget reaches the network; mass is conserved
// against the erosion raster.
//
// The cell budget B_c (a Flux per year) is split between Benda & Dunne's
// supply paths in proportion to their own long-term rates (m^3/yr per cell):
//   hollows                 GEOMETRIC: each of the 100 hollows fills at their
//                           cross-section rate times hollow_length_m (m^3/yr),
//                           so a hollow holds its eq. 2 cross-section x its
//                           length (a 2 m deep hollow 20 m long: about 160 m^3;
//                           their fixed 1200 m^3 landslide is not used). This
//                           comes off the cell budget first (all of it at
//                           most); the rest is shared by
//   low-order channels      2 x channel_creep x (10 x first + 3 x second length)
//   toeslopes               2 x channel_creep x the network's channel length
//                           in the cell (delivered every year)
// in proportion to those rates. Large debris flows come only from many
// hollows' failures together and the scour of the low-order stores they pass.
// A share fluvial_removal_fraction of the low-order channel creep reaches the
// network every year (their 20-30 % chronic fluvial removal); the rest is held
// in that cell's 10 first- and 3 second-order channel stores.
//
// Every hollow gains B_c x (hollow share) / 100 a year. Benda & Dunne's hollow
// cross-section area grows at a constant rate from empty, so a hollow of area
// a has been filling for tau = a / hollow_fill_rate years and holds tau years
// of its supply. Its atoms are the inherited atoms of tau years of supply, with
// decay, plus production in the wedge: each year's supply is mixed through the
// wedge, whose depth Z(s) along the axis is their eq. 2, so the wedge produces
//   W(s) P_bar(Z(s))  atoms a year,  W(s) = weight held at s,
// with P_bar the production averaged over [0, Z]. A store that is only ever
// emptied whole holds exactly the atoms of this well-mixed form (production at
// depth does not care which grain is where), so this is exact for the hollow
// totals. tau and these integrals are tabulated per year once.
//
// The supply spin-up (supply_spinup_yr) takes the hollows away from their
// initial depths; the failure rate over its second half is reported.
//
// When the supply model fails hollow s of a cell, the hollow's content follows
// that slot's pathway as in BendaDunneSupply::route, with masses instead of
// volumes: into a first- or second-order store, straight to the network, or as
// a debris flow that scours the stores it passes and reaches the network (or
// deposits in a second-order store). Low-order stores are well mixed with
// production averaged over their thickness (mass / (length x
// low_order_channel_width_m)); they also drain by residence (below).
//
// Delivery to the network: a cell's delivery is shared between the links its
// source pixels drain to (StorageNetwork::drainage_link), in proportion to
// their part of the cell's budget, so a link gets the hollows of the cells its
// own hillslopes lie in.
// Debris-flow deliveries leave fan_fraction (their 60 %, fans at first- and
// second-order mouths) or, into a link whose head is a channel head (the head
// of a third-order channel), terrace_fraction (their 75 %) on fan and terrace
// stores of the link.
//
// FAN AND TERRACE RELEASE (fan_terrace_release):
//   bank_erosion (default; Benda & Dunne 1997b section 3.2). They release fans
//     by streambank erosion at a constant 0.02 m/yr and terraces at 0.06 m/yr,
//     values "chosen to maintain the storage reservoirs in long-term steady
//     state, based on the average frequency and volume of debris flows". The
//     papers give no bank heights or lengths, so the rates cannot be turned
//     into volumes here. What they state is the outcome: each store releases a
//     constant volume a year equal to its long-term mean input. Here each
//     link's store (one, well mixed, production averaged over
//     fan_terrace_thickness_m) releases min(content, R) a year, with R its
//     cumulative input over the years run so far (the running long-term mean,
//     constant once the run is long). Each year: input added, one year of
//     production and decay, then the release. bank_length_m() gives the
//     bank length implied by R at their rate (0.02 m/yr fans, 0.06 m/yr
//     terraces) over fan_terrace_thickness_m.
//   residence (not in the papers): as the low-order stores below.
//
// RESIDENCE (low-order channel stores, and fans and terraces under
// fan_terrace_release residence; not in the papers). Every deposit draws a
// residence time tau from a lognormal (median
// *_residence_yr, spread *_residence_log10_sd) and drains at V(t) / tau, so
// its release falls as it empties. A deposit is: each cell's fan / terrace
// share of a year's debris flows on a link; each year's creep packet in a
// low-order store; each landslide or debris flow deposited in one. tau is
// taken in kResidenceClasses equal-probability classes (the median of each,
// tau_c = median exp(sigma Phi^-1((c + 1/2) / K))), and every store keeps one
// linear reservoir per class: deposits with the same tau sum to one reservoir
// exactly, so drawing a class is drawing tau, at a fixed cost. Production is
// averaged over fan_terrace_thickness_m (fans) or the low-order store's whole
// thickness. Debris-flow scour still empties every class of the stores it
// passes. The low-order stores' release joins the cell's chronic delivery.
//
// START. Hollows start as the supply model leaves them after its spin-up
// (holding tau years of supply each); low-order channel, fan and terrace
// stores start empty and fill in about a thousand years of the tracer's own
// spin-up, during which delivery falls short of the budget.
//
// HOLLOW LENGTH: 125 m, Benda & Dunne 1997a section 4.7 (their 1200 m^3
// landslide = 1.5 m failure depth x the eq. 2 scar section x a 125 m scar).
//
// UNITS: Benda & Dunne route volumes and convert at 150 t = 140 m^3
// (1997b section 3.5), about 1.07 t/m^3; the CLI uses fill_density 1070 kg/m^3
// for hollow_network unless it is given.
//
// PLACEHOLDERS (not in the papers): fan_terrace_residence_yr,
// fan_terrace_thickness_m, low_order_channel_width_m, and the supply-model
// placeholders of BendaDunneSupplyParams.
//
// ============================== ROUTING (1997b) ==============================
// BendaDunneRoutingModel. Each link (their reach) is cut into segments whose
// length is about the mean annual bed-particle travel distance dx(A) (their
// eqs. 12-13): n = max(1, round(L / dx)), segment length L / n. Every year, in
// each segment k (their eqs. 1-8, 15):
//   eta    total transport under copious supply, lognormal with mean
//          transport_capacity_t_km2_yr x A (their 150 t/km^2/yr) and
//          transport_log10_sd (0.24 log units); one draw a year for the basin,
//          or per link (flood_extent link), from GumbelFloodForcing;
//   eps  = max(0, eta - Q_iw)            Q_iw wash load from upstream (eq. 2)
//   O_w  = eps V_w / V_t,  K_w = min(O_w, V_w)              (eqs. 3-4)
//   O_b  = eps V_b / V_t,  K_b = min(O_b, V_b)              (eqs. 6-7)
//   Q_wo = Q_iw + K_w + alpha dx K_b,  Q_bo = K_b (1 - alpha dx)   (eqs. 5, 8, 15)
// V_w, V_b the stored wash-load and bed-material masses and V_t their sum. The
// lateral input I (the upland delivery, spread over the link's segments by
// length) is split wash_load_fraction (< 0.25 mm: their 6 % silt-clay + 8 %
// fine sand) and bed material. Wash load leaves the basin the same year; bed
// material leaving segment k is stored in segment k + 1 (or the first segment
// of the next link) and moves on the next year, so it travels one segment a
// year. Their boulders (8 %) stay at depositional sites and weather to sand and
// gravel; here they count as bed material (PLACEHOLDER).
// Stored sediment depth (eq. 16): z = V_t / (rho w L_seg), w the channel width
// of the reach_capacity law (the high-order channel; it does not affect
// transport or mass). CAPACITY: a segment holds at most
// max_storage_thickness_m x w x L_seg, counting bed material that arrived
// from upstream this year; after the year's transport, what is
// above that passes on the same year to the next segment (into its stores,
// before its own transport) or, from the last segment, out of the link with
// its outflow (not in the papers). OVERFLOW MATERIAL (overflow_material):
// alluvium (default): what spills enters the next segment's alluvium (or
// leaves the link as bed load and wash load), so spilled colluvium becomes
// fluvial bed material; colluvium: spilled colluvium stays colluvium in the
// next segment, across link ends too (a deposit longer than its segment), and
// only spilled alluvium is fluvial. Benda & Dunne have no cap; their colluvial
// deposits are stationary until the stream erodes them. Segment stores are well mixed per class (the
// partition takes the same fraction of every part), with production averaged
// over z. Material from upstream (alluvium) is kept apart from local
// colluvium so that depths of fluvial bed material alone can be reported
// (their sediment-wave state: alluvial depth more than wave_threshold_m above
// its background, here its median).
//
// dx(A) is a power law through two anchors: their 140 m/yr at 10 km^2 and
// 100 m/yr at 50 km^2. Benda & Dunne computed dx from eq. 12 with gradient,
// width and roughness as smooth functions of drainage area, so their dx is a
// smooth function of area too; the anchors are the values they report.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_BENDA_DUNNE_ROUTING_CPU_HPP
#define LSDTT_COSMO_STORAGE_BENDA_DUNNE_ROUTING_CPU_HPP

#include <array>
#include <cstdint>
#include <memory>
#include <cmath>
#include <random>
#include <vector>

#include "lsdtt_cosmo_storage_benda_dunne_cpu.hpp"
#include "lsdtt_cosmo_storage_network_cpu.hpp"
#include "lsdtt_cosmo_storage_reach_capacity_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

enum class FanTerraceRelease { bank_erosion, residence };

// Benda & Dunne's bank erosion rates (1997b section 3.2).
constexpr double kFanBankErosion_m_yr = 0.02;
constexpr double kTerraceBankErosion_m_yr = 0.06;

struct BendaDunneUplandParams
{
    double cell_size_m = 1000.0;
    double fan_fraction = 0.6;
    double terrace_fraction = 0.75;
    FanTerraceRelease fan_terrace_release = FanTerraceRelease::bank_erosion;
    double fan_terrace_residence_yr = 500.0;     // PLACEHOLDER: lognormal median (residence release)
    double fan_terrace_residence_log10_sd = 0.3; // PLACEHOLDER
    double low_order_channel_residence_yr = 1000.0;      // PLACEHOLDER: lognormal median
    double low_order_channel_residence_log10_sd = 0.3;   // PLACEHOLDER
    double fan_terrace_thickness_m = 2.0;        // PLACEHOLDER
    double low_order_channel_width_m = 2.0;      // PLACEHOLDER
    double hollow_length_m = 125.0;              // Benda & Dunne 1997a section 4.7 scar length
    double fill_density_kg_m3 = 1800.0;
    int supply_spinup_yr = 4000;
    // Hollow population, fire, storms, creep: grid size and mask are set from
    // the network; the seed is used as given.
    BendaDunneSupplyParams supply;
};

constexpr int kResidenceClasses = 16;

struct BendaDunneUplandTotals
{
    double budget_g = 0.0;        // lateral budget entering the upland
    double delivered_g = 0.0;     // reaching the network
    double to_fans_g = 0.0, from_fans_g = 0.0;
    double from_low_order_g = 0.0;   // residence release of the low-order stores
    long n_failures = 0, n_debris_flows = 0;
    double failure_depth_sum_m = 0.0;   // mean failure depth = this / n_failures
};

class BendaDunneUplandModel : public StorageModel
{
public:
    // n_rows, n_cols, pixel_size_m: the flow grid. flow_length_m: per pixel.
    // cell_production: per grid cell of the supply grid (row-major, rows =
    // ceil(n_rows dx / cell), cols likewise), or one entry used everywhere;
    // link_production by link id (fans and terraces), or one entry.
    BendaDunneUplandModel(const StorageNetwork& net,
                          const NetworkSources& sources,
                          int n_rows, int n_cols, double pixel_size_m,
                          const std::vector<double>& flow_length_m,
                          const std::vector<std::array<PathwayProduction, kNuclides>>& cell_production,
                          const std::vector<std::array<PathwayProduction, kNuclides>>& link_production,
                          const BendaDunneUplandParams& params);

    bool needs_link_stepping() const override { return true; }
    void begin_year(double t) override;
    // Replaces the link's lateral input by this year's delivery.
    void enter_link(std::int32_t link, Flux& inflow, Flux& lateral, double t) override;

    static int grid_dim(int n_pixels, double pixel_size_m, double cell_size_m);
    int grid_rows() const { return grid_rows_; }
    int grid_cols() const { return grid_cols_; }

    const BendaDunneSupply& supply() const { return *supply_; }
    // Supply grid cell (row-major) of each supply cell.
    int grid_cell(int cell) const { return supply_->cell_row(cell) * grid_cols_ + supply_->cell_col(cell); }
    // Budget of a cell (per year) and its path shares (hollow share = the
    // hollows' geometric fill over the budget, at most 1).
    const Flux& cell_budget(int cell) const { return budget_[cell]; }
    double hollow_share(int cell) const { return share_h_[cell]; }
    double low_order_share(int cell) const { return share_lo_[cell]; }
    double toeslope_share(int cell) const { return share_toe_[cell]; }
    double failures_per_hollow_year() const { return fail_rate_; }
    // What a hollow of cell c holds after filling for tau years from empty.
    Flux hollow_content(int cell, double tau_yr) const;
    // Everything held: hollows, low-order channel stores, fans and terraces.
    Flux total_stock() const;
    // total_stock() when the tracer starts (after the supply spin-up).
    const Flux& initial_stock() const { return initial_stock_; }
    const Flux& delivery(std::int32_t link) const { return delivery_[link]; }
    // Residence time of class c (yr).
    double fan_residence_yr(int c) const { return fan_tau_[c]; }
    double low_order_residence_yr(int c) const { return low_tau_[c]; }
    // bank_erosion release: is the link's store a terrace (its head is a
    // channel head) rather than a fan; its constant release R (g/yr, the
    // running mean input); its content; the bank length (m) R implies at Benda
    // & Dunne's rate over fan_terrace_thickness_m.
    bool is_terrace(std::int32_t link) const { return net_->is_first_order(link); }
    double bank_release_g_yr(std::int32_t link) const;
    const Flux& bank_store(std::int32_t link) const { return bank_[link]; }
    double bank_length_m(std::int32_t link) const;
    const BendaDunneUplandTotals& totals() const { return totals_; }
    void reset_totals() { totals_ = {}; }

private:
public:
    struct CellLink { std::int32_t link; double beta; };
    // The links a cell's hillslopes drain to and each one's share of the cell's budget.
    const std::vector<CellLink>& cell_links(int cell) const { return cell_links_[cell]; }

private:
    void extend_tables(std::size_t n) const;

    const StorageNetwork* net_;
    BendaDunneUplandParams params_;
    std::unique_ptr<BendaDunneSupply> supply_;
    int grid_rows_ = 0, grid_cols_ = 0;
    std::vector<Flux> budget_;                                 // per supply cell
    std::vector<double> share_h_, share_lo_, share_toe_;
    std::vector<std::vector<CellLink>> cell_links_;
    std::vector<std::array<PathwayProduction, kNuclides>> cell_prod_;   // per supply cell
    std::vector<std::array<PathwayProduction, kNuclides>> link_prod_;   // by link id
    std::vector<std::array<double, kNuclides>> fan_p_;                // by link id
    int draw_class();
    // Per supply cell: (10 first + 3 second stores) x residence classes.
    std::vector<std::vector<Flux>> low_;
    std::vector<std::array<Flux, kResidenceClasses>> fan_, fan_in_;   // by link id
    std::vector<Flux> bank_;                                         // by link id (bank_erosion)
    std::vector<double> bank_in_g_;                                  // cumulative input, by link id
    long bank_years_ = 0;
    std::vector<Flux> delivery_;                                     // by link id
    std::array<double, kResidenceClasses> fan_tau_{}, low_tau_{};
    std::mt19937_64 res_rng_;
    std::array<double, kNuclides> lambda_{};
    double fail_rate_ = 0.0;
    double fill_rate_ = 0.0;
    // Hollow production tables at integer tau, per nuclide and pathway:
    // T[n][i][k] = int_0^k s g_i(Z(s)) e^{-lambda_n (k - s)} ds, g_i the
    // production of pathway i (unit surface rate) averaged over [0, Z].
    mutable std::array<std::array<std::vector<double>, 4>, kNuclides> table_;
    double rho_g_cm3_ = 1.8;
    BendaDunneUplandTotals totals_;
    Flux initial_stock_;
};

struct BendaDunneRoutingParams
{
    double transport_capacity_t_km2_yr = 150.0;
    double transport_log10_sd = 0.24;
    double wash_load_fraction = 0.14;
    double abrasion_per_km = 0.2;
    double travel_anchor_area_1_km2 = 10.0, travel_anchor_distance_1_m = 140.0;
    double travel_anchor_area_2_km2 = 50.0, travel_anchor_distance_2_m = 100.0;
    // Routing-channel width k A^b, A in m^2: 3 m at 3 km^2 (k = 3 / (3e6)^b).
    double width_coefficient = 3.0 / std::pow(3.0e6, 0.4466);
    double width_exponent = 0.4466;
    double fill_density_kg_m3 = 1800.0;
    double wave_threshold_m = 0.3;
    double max_storage_thickness_m = 2.0;       // segment capacity (not in the papers)
    enum class OverflowMaterial { alluvium, colluvium };
    OverflowMaterial overflow_material = OverflowMaterial::alluvium;
    std::uint64_t seed = 1;
    bool basin_wide = true;
};

struct BendaDunneRoutingTotals
{
    double lateral_g = 0.0;      // lateral input taken in
    double out_g = 0.0;          // leaving the network outlets
    double abraded_g = 0.0;
    double overflow_g = 0.0;     // passed on because a segment was full
};

class BendaDunneRoutingModel : public StorageModel
{
public:
    // drainage_area_m2, flow_length_m: per pixel; link_production by link id,
    // or one entry used everywhere.
    BendaDunneRoutingModel(const StorageNetwork& net,
                           const NetworkSources& sources,
                           const std::vector<double>& drainage_area_m2,
                           const std::vector<double>& flow_length_m,
                           const std::vector<std::array<PathwayProduction, kNuclides>>& link_production,
                           const BendaDunneRoutingParams& params);

    bool needs_link_stepping() const override { return true; }
    void begin_year(double t) override;
    void enter_link(std::int32_t link, Flux& inflow, Flux& lateral, double t) override;
    void exchange(std::int32_t link, Flux& f, double t) override;
    void end_year(double t) override;

    double travel_distance_m(double area_m2) const;
    double channel_width_m(double area_m2) const;
    // Transport under copious supply at a link in a year (g).
    double transport_g(std::int32_t link, std::int64_t year) const;

    struct Segment
    {
        std::int32_t link = -1;
        int index = 0;                 // in the link, upstream first
        double area_m2 = 0.0, length_m = 0.0, width_m = 0.0;
        Flux coll_wash, coll_bed, alluvium, arriving;
        double overflow_g = 0.0;       // cumulative mass spilled out of this segment
    };
    const std::vector<Segment>& segments() const { return seg_; }
    std::size_t first_segment(std::int32_t link) const { return seg_first_[link]; }
    int n_segments(std::int32_t link) const { return seg_n_[link]; }
    // Stored depths (m): everything, and fluvial bed material from upstream.
    double depth_m(std::size_t s) const;
    double alluvial_depth_m(std::size_t s) const;
    Flux total_stock() const;
    const BendaDunneRoutingTotals& totals() const { return totals_; }
    void reset_totals() { totals_ = {}; }

    // Depth records: per segment, every end_year at t >= t_from.
    void record_depths_from(double t_from) { record_ = true; record_from_ = t_from; }
    const std::vector<std::vector<float>>& depth_record() const { return rec_depth_; }
    const std::vector<std::vector<float>>& alluvial_record() const { return rec_alluvial_; }

private:
    double mass_depth(const Segment& s) const;

    const StorageNetwork* net_;
    BendaDunneRoutingParams params_;
    GumbelFloodForcing forcing_;
    std::vector<Segment> seg_;
    std::vector<std::size_t> seg_first_;
    std::vector<int> seg_n_;
    std::vector<double> link_area_km2_, seg_abrasion_;
    std::vector<std::vector<std::int32_t>> donors_;
    std::vector<Flux> lateral_, out_wash_, out_bed_, out_cw_, out_cb_;   // out_c*: spilled colluvium (colluvium mode)
    std::vector<std::array<PathwayProduction, kNuclides>> link_prod_;
    std::array<double, kNuclides> lambda_{};
    double travel_a_ = 0.0, travel_b_ = 0.0, sigma_ln_ = 0.0;
    std::int64_t year_ = 0;
    bool record_ = false;
    double record_from_ = 0.0;
    std::vector<std::vector<float>> rec_depth_, rec_alluvial_;
    BendaDunneRoutingTotals totals_;
};

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif  // LSDTT_COSMO_STORAGE_BENDA_DUNNE_ROUTING_CPU_HPP
