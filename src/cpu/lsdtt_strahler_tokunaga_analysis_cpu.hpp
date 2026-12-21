// lsdtt_strahler_tokunaga_analysis_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

// -----------------------------------------------------------------------------
// lsdtt_strahler_tokunaga_analysis_cpu
//
// CPU-side analysis of Strahler channels and Tokunaga self-similarity.
//
// IMPORTANT TERMINOLOGY
// ---------------------
// The junction network stores a compact channel graph made of "compact links".
// A compact link runs from a source or upstream junction to the next downstream
// junction or outlet.
//
// This module defines a different derived object:
//
//   Strahler channel
//
// A Strahler channel is a maximal downstream chain of one or more compact links
// that all share the same Strahler order. A Strahler channel may therefore
// contain several compact links stitched together end-to-end, provided the
// downstream continuation remains in the same order.
//
// This distinction is important:
//
//   compact link      !=   Strahler channel
//
// The junction-network object remains the source of topology. This module only
// derives same-order aggregated channels and computes statistics from them.
//
// TOKUNAGA TERMINOLOGY
// --------------------
// For a Strahler channel of order i that flows into a receiving Strahler
// channel of order j:
//
//   Tokunaga pair   = (i, j)
//   Tokunaga offset = j - i
//
// Tokunaga self-similarity is usually analysed as a function of offset rather
// than by treating each order pair independently.
//
// OUTPUT PRODUCTS
// ---------------
// This module supports two different vector/tabular views of the same derived
// Strahler-channel geometry:
//
// 1. Strahler channel output
//    - one record per Strahler channel
//    - attributes emphasise Strahler metrics such as:
//         strahler_order
//         total_length_metres
//         elevation_drop_metres
//         mean_slope
//
// 2. Tokunaga channel output
//    - one record per Strahler channel
//    - geometry is the same as the Strahler output
//    - attributes emphasise Tokunaga topology such as:
//         donor_order
//         receiver_order
//         tokunaga_offset
//         receiver_channel_id
//
// In other words, the Strahler and Tokunaga vector outputs use the same channel
// line geometry but expose different thematic attribute tables.
//
// DESIGN NOTES
// ------------
// - All routines here are CPU-side free functions and plain structs.
// - These routines operate on:
//     * lsdtt_flow_base
//     * lsdtt_junction_network_base
//     * lsdtt_raster_cpu   (for elevation drop calculations)
// - CSV and vector output are supported through lsdtt_data_loader.
// - Vector output writes one line feature per Strahler channel.
// -----------------------------------------------------------------------------



#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include "../core/lsdtt_data_loader.hpp"
#include "../core/lsdtt_flow_base.hpp"
#include "../core/lsdtt_junction_network_base.hpp"
#include "../core/lsdtt_types.hpp"
#include "lsdtt_raster_cpu.hpp"
#include "../utils/lsdtt_raster_geometry.hpp"

namespace lsdtt
{

// -----------------------------------------------------------------------------
// lsdtt_strahler_channel
//
// One aggregated Strahler channel.
//
// A Strahler channel is a maximal chain of one or more compact links that all
// have the same Strahler order. Geometry is stored as a full ordered pixel chain
// from the upstream endpoint to the downstream endpoint.
// -----------------------------------------------------------------------------
struct lsdtt_strahler_channel
{
    std::int32_t channel_id = -1;

    // Strahler order of this aggregated same-order channel.
    std::int32_t strahler_order = -1;

    // Endpoints of the aggregated channel.
    std::int32_t upstream_junction   = k_nodata_junction;
    std::int32_t downstream_junction = k_outlet_junction;

    std::int64_t upstream_flat   = -1;
    std::int64_t downstream_flat = -1;

    // Upstream compact-link junction ids merged into this Strahler channel.
    // Each entry identifies one compact link by its upstream junction.
    std::vector<std::int32_t> compact_link_upstream_junctions;

    // Full geometry from upstream to downstream.
    std::vector<std::int64_t> flats;
    std::vector<lsdtt_xy>     xy;
    std::vector<double>       cumulative_distance_from_upstream_metres;

    // Longitudinal metrics.
    double total_length_metres    = std::numeric_limits<double>::quiet_NaN();
    double elevation_drop_metres  = std::numeric_limits<double>::quiet_NaN();
    double mean_slope             = std::numeric_limits<double>::quiet_NaN();

    double upstream_elevation     = std::numeric_limits<double>::quiet_NaN();
    double downstream_elevation   = std::numeric_limits<double>::quiet_NaN();

    // Tokunaga receiver information.
    // receiver_channel_id < 0 means no receiving Strahler channel exists
    // (typically because this channel drains directly to the outlet).
    std::int32_t receiver_channel_id = -1;
    std::int32_t receiver_order      = -1;
    std::int32_t tokunaga_offset     = -1;

    // True when this channel joins its receiver as a side tributary; false
    // when it is one of the order j - 1 channels that create the order-j
    // receiver at its upstream junction, or when it has no receiver. Set by
    // assign_tokunaga_receiver_channels.
    bool side_tributary = false;

    // False when the basin draining to this channel's last own pixel touches
    // an open edge or nodata, so its order or side tributaries may be
    // truncated. Set by flag_strahler_channel_basin_completeness; true until
    // then.
    bool basin_complete = true;

    bool flows_to_outlet = false;

    bool empty() const noexcept
    {
        return channel_id < 0 || flats.empty();
    }

    std::size_t size() const noexcept
    {
        return flats.size();
    }
};

// -----------------------------------------------------------------------------
// lsdtt_strahler_channel_network
//
// Container for all derived Strahler channels in a network.
// channel_id_of_upstream_junction maps a compact-link upstream junction id to
// the Strahler channel id it belongs to. Entries for invalid / unused junctions
// are set to -1.
// -----------------------------------------------------------------------------
struct lsdtt_strahler_channel_network
{
    std::vector<lsdtt_strahler_channel> channels;

    std::vector<std::int32_t> channel_id_of_upstream_junction;

    std::size_t size() const noexcept
    {
        return channels.size();
    }

    bool empty() const noexcept
    {
        return channels.empty();
    }
};

// -----------------------------------------------------------------------------
// TOKUNAGA STATISTICS: DEFINITIONS (Tokunaga 1978; Peckham 1995; Zanardo,
// Zaliapin & Foufoula-Georgiou 2013)
//
// A Strahler channel of order i that ends at a junction on a Strahler channel
// of order j > i is either
//   - one of the channels that CREATE the order-j channel: it ends at the
//     order-j channel's upstream junction and i = j - 1 (two or more order
//     j - 1 channels meet there, which is what makes order j); or
//   - a SIDE TRIBUTARY of the order-j channel: any other case, including a
//     channel of order i < j - 1 that enters at that same upstream junction.
// Only side tributaries enter the Tokunaga counts.
//
//   N_j       number of order-j channels (receiving channels)
//   N_ij      number of order-i side tributaries of order-j channels (i < j)
//   T_ij      N_ij / N_j, the mean number of order-i side tributaries per
//             order-j channel
//   T_k       for offset k = j - i:
//               mean_t   = mean over j (k < j <= Omega, N_j > 0) of T_{j-k,j},
//                          zero T_ij included
//               pooled_t = sum_j N_{j-k,j} / sum_j N_j over the same j
//   Tokunaga law  T_k = a c^(k-1)
//
// Fits:
//   ols      least squares of log(mean_t) on k - 1, over offsets with
//            mean_t > 0 (a = exp(intercept), c = exp(slope)); slope standard
//            error from the residuals (needs 3 offsets).
//   poisson  maximum-likelihood Poisson GLM on the (i, j) cells:
//            N_ij ~ Poisson(N_j a c^(j-i-1)), log link with log N_j as the
//            offset, every cell with i < j and N_j > 0 (zeros included);
//            standard error of log c from the inverse Fisher information.
//
// BASIN COMPLETENESS (truncation by the DEM edge or nodata). A channel's order
// and its side-tributary counts are only known if nothing upstream of it was
// cut off. A channel is complete when no cell of the basin draining to its
// last own pixel (the pixel just above its downstream junction, which belongs
// to the receiving channel) touches an open ('o' / 'b') edge or a nodata cell
// (lsdtt_flow_base::is_influenced_by_invalid; 'n' edges are closed and count
// as complete, 'p' edges wrap). With reject_incomplete_channels, only complete
// channels count, as receivers (N_j) and as side tributaries (a side tributary
// of a complete channel is always complete: its basin is inside the
// receiver's).
// -----------------------------------------------------------------------------

struct lsdtt_tokunaga_options
{
    // Count only channels whose basin is complete (see above). Off: every
    // channel counts (right for a network known to be whole, e.g. a synthetic
    // domain whose edges and nodata are true boundaries).
    bool reject_incomplete_channels = true;
};

// -----------------------------------------------------------------------------
// lsdtt_tokunaga_order_count: channels of one Strahler order.
// -----------------------------------------------------------------------------
struct lsdtt_tokunaga_order_count
{
    std::int32_t order = -1;
    std::int64_t n_channels   = 0;   // all channels of this order
    std::int64_t n_incomplete = 0;   // of which basin_complete is false
    std::int64_t n_used       = 0;   // N_j: channels counted
};

// -----------------------------------------------------------------------------
// lsdtt_tokunaga_pair_count: one (i, j) cell, i < j, N_j > 0. Cells with no
// side tributaries are listed (n_side_tributaries = 0).
// -----------------------------------------------------------------------------
struct lsdtt_tokunaga_pair_count
{
    std::int32_t donor_order          = -1;   // i
    std::int32_t receiver_order       = -1;   // j
    std::int64_t n_side_tributaries   = 0;    // N_ij
    std::int64_t n_receiving_channels = 0;    // N_j
    double       t_ij = std::numeric_limits<double>::quiet_NaN();   // N_ij / N_j
};

// -----------------------------------------------------------------------------
// lsdtt_tokunaga_offset_stat: offset k = j - i.
// -----------------------------------------------------------------------------
struct lsdtt_tokunaga_offset_stat
{
    std::int32_t offset               = -1;
    std::int32_t n_receiver_orders    = 0;   // number of j averaged
    std::int64_t n_side_tributaries   = 0;   // sum_j N_{j-k,j}
    std::int64_t n_receiving_channels = 0;   // sum_j N_j
    double mean_t   = std::numeric_limits<double>::quiet_NaN();
    double pooled_t = std::numeric_limits<double>::quiet_NaN();
};

// -----------------------------------------------------------------------------
// lsdtt_tokunaga_fit: T_k = a c^(k-1), exponent = log c.
// -----------------------------------------------------------------------------
struct lsdtt_tokunaga_fit
{
    bool valid = false;
    double a         = std::numeric_limits<double>::quiet_NaN();
    double c         = std::numeric_limits<double>::quiet_NaN();
    double intercept = std::numeric_limits<double>::quiet_NaN();   // log a
    double exponent  = std::numeric_limits<double>::quiet_NaN();   // log c
    double exponent_se = std::numeric_limits<double>::quiet_NaN(); // SE of log c
    double r_squared = std::numeric_limits<double>::quiet_NaN();   // ols only
    std::size_t n_offsets_used = 0;
    std::size_t n_pairs_used   = 0;   // poisson: (i, j) cells; ols: 0
};

// -----------------------------------------------------------------------------
// lsdtt_tokunaga_self_similarity_test: the full summary.
// -----------------------------------------------------------------------------
struct lsdtt_tokunaga_self_similarity_test
{
    bool valid = false;
    bool rejected_incomplete_channels = true;
    std::vector<lsdtt_tokunaga_order_count> order_counts;
    std::vector<lsdtt_tokunaga_pair_count>  pair_counts;
    std::vector<lsdtt_tokunaga_offset_stat> offset_stats;
    std::int64_t n_creator_channels = 0;   // counted channels ending as creators
    lsdtt_tokunaga_fit fit;          // ols on log mean_t
    lsdtt_tokunaga_fit fit_poisson;  // Poisson GLM on the (i, j) cells
    double rmse_log_space = std::numeric_limits<double>::quiet_NaN();   // ols
};

// -----------------------------------------------------------------------------
// build_strahler_channel_network
//
// Build maximal same-order Strahler channels by merging consecutive compact
// links of the same Strahler order. Also calculates:
//   - total channel length
//   - upstream and downstream elevation
//   - elevation drop
//   - mean slope
//
// Requires an elevation raster because Strahler-channel drop is defined from the
// upstream-most and downstream-most pixels of the aggregated channel.
// -----------------------------------------------------------------------------
lsdtt_strahler_channel_network build_strahler_channel_network(
    const lsdtt_flow_base&             flow,
    const lsdtt_junction_network_base& network,
    const lsdtt_raster_cpu&            elevation
);

// -----------------------------------------------------------------------------
// assign_tokunaga_receiver_channels
//
// For each Strahler channel: receiver_channel_id, receiver_order,
// tokunaga_offset = receiver_order - strahler_order, and side_tributary
// (see TOKUNAGA STATISTICS above). Channels draining directly to an outlet keep
// receiver_channel_id < 0 and side_tributary false. Throws std::runtime_error
// if a receiver's order is not above its donor's (impossible under Strahler
// ordering, so a defect in the network).
// -----------------------------------------------------------------------------
void assign_tokunaga_receiver_channels(
    lsdtt_strahler_channel_network& strahler_network
);

// -----------------------------------------------------------------------------
// flag_strahler_channel_basin_completeness
//
// Sets basin_complete on every channel (see BASIN COMPLETENESS above). Cost:
// one neighbour test per cell, then a scan of each channel's basin; a cell lies
// in the basins of at most one channel per order along its flow path, so the
// total is O(N x the highest order). Needs the flow object's s-vector.
// -----------------------------------------------------------------------------
void flag_strahler_channel_basin_completeness(
    lsdtt_strahler_channel_network& strahler_network,
    const lsdtt_flow_base&          flow
);

// -----------------------------------------------------------------------------
// calculate_tokunaga_order_counts / _pair_counts / _offset_statistics
//
// The counts defined above. Pair counts list every (i, j) with 1 <= i < j and
// N_j > 0, in (j, i) ascending order. Receiver assignment must have run; with
// options.reject_incomplete_channels, so must
// flag_strahler_channel_basin_completeness.
// -----------------------------------------------------------------------------
std::vector<lsdtt_tokunaga_order_count> calculate_tokunaga_order_counts(
    const lsdtt_strahler_channel_network& strahler_network,
    const lsdtt_tokunaga_options&         options = lsdtt_tokunaga_options{}
);

std::vector<lsdtt_tokunaga_pair_count> calculate_tokunaga_pair_counts(
    const lsdtt_strahler_channel_network& strahler_network,
    const lsdtt_tokunaga_options&         options = lsdtt_tokunaga_options{}
);

std::vector<lsdtt_tokunaga_offset_stat> calculate_tokunaga_offset_statistics(
    const std::vector<lsdtt_tokunaga_pair_count>& pair_counts
);

// -----------------------------------------------------------------------------
// fit_tokunaga_law (ols) / fit_tokunaga_law_poisson (Poisson GLM); see above.
// Invalid (valid = false) when fewer than two offsets carry information.
// -----------------------------------------------------------------------------
lsdtt_tokunaga_fit fit_tokunaga_law(
    const std::vector<lsdtt_tokunaga_offset_stat>& offset_stats
);

lsdtt_tokunaga_fit fit_tokunaga_law_poisson(
    const std::vector<lsdtt_tokunaga_pair_count>& pair_counts
);

// -----------------------------------------------------------------------------
// analyse_tokunaga_self_similarity
//
// Order counts, pair counts, offset statistics and both fits. Receiver
// assignment (and, when rejecting incomplete channels, the completeness flags)
// must already be set.
// -----------------------------------------------------------------------------
lsdtt_tokunaga_self_similarity_test analyse_tokunaga_self_similarity(
    const lsdtt_strahler_channel_network& strahler_network,
    const lsdtt_tokunaga_options&         options = lsdtt_tokunaga_options{}
);

// -----------------------------------------------------------------------------
// write_strahler_channels
//
// Write one record per Strahler channel.
//
// This output is the Strahler-focused thematic view of the derived channel
// network. Geometry is one line feature per Strahler channel. Attributes
// emphasise longitudinal and order metrics such as:
//
//   - strahler_order
//   - total channel length
//   - elevation drop
//   - mean slope
//
// Output format behaviour:
//   - csv         : tabular output with endpoint coordinates in EPSG:4326
//   - gpkg / fgb  : one line feature per Strahler channel in raster CRS
//
// NOTE:
// The line geometry written here is the same aggregated Strahler-channel
// geometry that is also used by write_tokunaga_channels(). The difference
// between the two writers is the attribute schema, not the geometry.
// -----------------------------------------------------------------------------

void write_strahler_channels(
    const lsdtt_strahler_channel_network& strahler_network,
    const lsdtt_flow_base&                flow,
    const std::string&                    out_path,
    point_output_format                   format,
    const std::string&                    layer_name = "strahler_channels",
    bool                                  spatial_index = true
);

// -----------------------------------------------------------------------------
// write_tokunaga_channel_data
//
// Write one CSV row per Strahler channel containing its Tokunaga receiver
// information and longitudinal metrics.
// -----------------------------------------------------------------------------
void write_tokunaga_channel_data(
    const lsdtt_strahler_channel_network& strahler_network,
    const std::string&                    out_path
);

// -----------------------------------------------------------------------------
// write_tokunaga_summary_data
//
// Write Tokunaga pair counts, offset statistics, and fit results to CSV.
//
// This function is intended for downstream plotting / statistical analysis.
// -----------------------------------------------------------------------------
void write_tokunaga_summary_data(
    const lsdtt_tokunaga_self_similarity_test& tokunaga_result,
    const std::string&                         out_path
);


// -----------------------------------------------------------------------------
// write_tokunaga_channels
//
// Write one record per Strahler channel, but with Tokunaga-focused attributes.
//
// This output uses the same line geometry as write_strahler_channels(): one
// line feature per derived Strahler channel. The difference is that the
// attribute schema is focused on Tokunaga topology rather than on Strahler
// longitudinal metrics.
//
// Typical Tokunaga-focused attributes are:
//
//   - donor_order        : order of the current Strahler channel
//   - receiver_order     : order of the Strahler channel it flows into
//   - tokunaga_offset    : receiver_order - donor_order
//   - receiver_channel_id
//   - flows_to_outlet
//
// Output format behaviour:
//   - csv         : tabular output with endpoint coordinates in EPSG:4326
//   - gpkg / fgb  : one line feature per Strahler channel in raster CRS
//
// IMPORTANT:
// This writer does NOT create a different geometry from the Strahler writer.
// It is a different thematic view of the same Strahler-channel network, with
// Tokunaga-oriented attributes.
// -----------------------------------------------------------------------------

void write_tokunaga_channels(
    const lsdtt_strahler_channel_network& strahler_network,
    const lsdtt_flow_base&                flow,
    const std::string&                    out_path,
    point_output_format                   format,
    const std::string&                    layer_name = "tokunaga_channels",
    bool                                  spatial_index = true
);


// =============================================================================
// Junction drainage-area ratios
//
// A continuous, high-sample-count complement to order-binned Tokunaga analysis.
// At every interior confluence two (or more) channels merge; the ratio of the
// two largest incoming drainage areas r = A_trib / A_main in (0,1] is recorded
// at EVERY junction, giving far more samples than the few well-populated
// Strahler-order bins. The distribution of r encodes the network's
// area-accumulation self-similarity.
//
// CAVEATS:
//   - This measures area accumulation, NOT side-branching topology; it does not
//     uniquely recover Tokunaga (a,c). The c_equivalent below is a
//     model-dependent estimate (c ~= R_A^lambda), not a substitute for (a,c).
//   - Junctions are nested and hence autocorrelated; the naive summary here does
//     not branch-bootstrap, so the spread is informative but the CIs are not.
//   - Sensitive to the channel-extraction threshold (truncates the small-r tail)
//     and to the drainage-area definition (here: D8 contributing pixels).
// =============================================================================

// One record per interior confluence junction.
struct lsdtt_junction_area_ratio
{
    std::int32_t junction_id     = -1;
    double       x               = std::numeric_limits<double>::quiet_NaN();
    double       y               = std::numeric_limits<double>::quiet_NaN();
    double       area_main_cells = 0.0;  // A_main (larger tributary), pixels
    double       area_trib_cells = 0.0;  // A_trib (smaller tributary), pixels
    double       ratio           = std::numeric_limits<double>::quiet_NaN(); // A_trib/A_main
    double       area_down_cells = 0.0;  // contributing pixels at the confluence
    std::int32_t order_main      = -1;   // Strahler order of larger tributary
    std::int32_t order_trib      = -1;   // Strahler order of smaller tributary
    std::int32_t order_receiver  = -1;   // Strahler order of the confluence
    std::int32_t n_tributaries   = 0;    // number of channel tributaries merging

    // Branch label for branch-bootstrap resampling: the non-mainstem tributary
    // subtree this confluence belongs to. -1 means the sample is on the main
    // stem (always retained during resampling).
    std::int32_t branch_id       = -1;
};

// One row of the summary scalars; reused for the point estimate and for each
// bootstrap replicate.
struct lsdtt_area_ratio_summary
{
    double median_ratio = std::numeric_limits<double>::quiet_NaN();
    double lambda_all   = std::numeric_limits<double>::quiet_NaN();
    double lambda_tail  = std::numeric_limits<double>::quiet_NaN();
    double r_a          = std::numeric_limits<double>::quiet_NaN();
    double c_equivalent = std::numeric_limits<double>::quiet_NaN();
};

// One row of the area-decade collapse table: summary statistics restricted to
// confluences whose downstream area falls in [area_low, area_high). If the
// network is self-similar these rows collapse (similar median_ratio / lambda).
struct lsdtt_area_ratio_decade
{
    double       area_low     = std::numeric_limits<double>::quiet_NaN();
    double       area_high    = std::numeric_limits<double>::quiet_NaN();
    std::size_t  n            = 0;
    double       median_ratio = std::numeric_limits<double>::quiet_NaN();
    double       lambda_tail  = std::numeric_limits<double>::quiet_NaN();
};

struct lsdtt_junction_area_ratio_result
{
    std::vector<lsdtt_junction_area_ratio> junctions;

    std::size_t n_junctions   = 0;
    double mean_ratio         = std::numeric_limits<double>::quiet_NaN();
    double median_ratio       = std::numeric_limits<double>::quiet_NaN();

    // Exponential rate of x = -ln(r): lambda_all over all junctions, lambda_tail
    // over the small-r tail (x above its median). A power-law tail in r is an
    // exponential tail in x.
    double lambda_all         = std::numeric_limits<double>::quiet_NaN();
    double lambda_tail        = std::numeric_limits<double>::quiet_NaN();

    // Horton area ratio R_A from a per-order regression of mean downstream area,
    // and the model-dependent Tokunaga-equivalent c = R_A^lambda_tail.
    double r_a                = std::numeric_limits<double>::quiet_NaN();
    double c_equivalent       = std::numeric_limits<double>::quiet_NaN();

    // Branch-bootstrap 95% confidence intervals (2.5 / 97.5 percentiles). NaN if
    // bootstrapping was not requested. The main stem is always retained and
    // resampling is over non-mainstem tributary branches, the correct unit of
    // independence for nested (autocorrelated) junctions.
    std::int32_t n_bootstrap        = 0;
    std::int32_t n_branches         = 0;
    double median_ratio_ci_low  = std::numeric_limits<double>::quiet_NaN();
    double median_ratio_ci_high = std::numeric_limits<double>::quiet_NaN();
    double lambda_tail_ci_low   = std::numeric_limits<double>::quiet_NaN();
    double lambda_tail_ci_high  = std::numeric_limits<double>::quiet_NaN();
    double r_a_ci_low           = std::numeric_limits<double>::quiet_NaN();
    double r_a_ci_high          = std::numeric_limits<double>::quiet_NaN();
    double c_equivalent_ci_low  = std::numeric_limits<double>::quiet_NaN();
    double c_equivalent_ci_high = std::numeric_limits<double>::quiet_NaN();

    // Area-decade collapse table (one row per populated log10 area decade).
    std::vector<lsdtt_area_ratio_decade> decades;
};

// -----------------------------------------------------------------------------
// compute_junction_area_ratios
//
// Enumerates interior confluence junctions of the network. For each, the merging
// tributaries are the D8 channel-donors of the confluence node; their D8
// contributing-pixel counts give A_main / A_trib and r. Orders come from the
// junction governing each donor cell. Returns per-junction records plus summary
// statistics, the area-decade collapse table, and (if n_bootstrap > 0)
// branch-bootstrap confidence intervals. Requires a junction network with
// Strahler orders.
// -----------------------------------------------------------------------------
lsdtt_junction_area_ratio_result compute_junction_area_ratios(
    const lsdtt_flow_base&             flow,
    const lsdtt_junction_network_base& network,
    std::int32_t                       n_bootstrap = 0,
    std::uint64_t                      random_seed = 5489u
);

// Per-junction CSV (one row per confluence; includes branch_id).
void write_junction_area_ratio_data(
    const lsdtt_junction_area_ratio_result& result,
    const std::string&                      out_path
);

// Single-row summary CSV (distribution statistics, tail exponents, and CIs).
void write_junction_area_ratio_summary(
    const lsdtt_junction_area_ratio_result& result,
    const std::string&                      out_path
);

// Area-decade collapse CSV (one row per log10 area decade).
void write_junction_area_ratio_decades(
    const lsdtt_junction_area_ratio_result& result,
    const std::string&                      out_path
);

// -----------------------------------------------------------------------------
// Drainage-area exceedance scaling: P(A > a) ~ a^-beta
//
// The standard characterisation of how drainage area is PARTITIONED across a
// network, and the natural complement to the junction area ratios above: those
// describe how area splits at a single confluence, this describes the resulting
// distribution over the whole network.
//
// Reference values: beta ~ 0.43 +/- 0.02 for real river networks and ~0.45 for
// Optimal Channel Networks (Rodriguez-Iturbe et al. 1992, WRR 28:1095; Rigon et
// al. 1996, WRR 32:3367; Rodriguez-Iturbe & Rinaldo 1997, Fractal River
// Basins). Because OCNs have a published expected value, beta measured on a
// generated OCN doubles as a check that the generator still produces networks
// in the right class -- which is why unit_synthetic_networks asserts it.
//
// THE FIT MUST BE TWO-SIDED, AND THIS IS THE EASY THING TO GET WRONG
//   The power law holds only over an intermediate range, and BOTH ends must be
//   excluded -- which is the opposite of the usual heavy-tail recipe.
//
//   At the large-a end sits the finite-size rollover: no basin can exceed the
//   domain. Worse, for a complete single basin the endpoints PIN the full-range
//   slope at about -1 whatever the network, because N(>=a_min_possible) = N and
//   N(>=A_max) = 1. Measured on a 400x200 OCN: full-range slope -0.986, while
//   half-decade local slopes in the scaling regime give beta = 0.31-0.53. A
//   Clauset-style tail fit therefore measures the rollover, not the scaling, and
//   returns a confidently wrong number (0.76 on that same network).
//
//   At the small-a end the distribution describes hillslope pixels and pixel
//   discreteness rather than a network.
//
//   So: exclude `upper_exclude_decades` from the top, then select a_min over
//   what remains by minimising the Kolmogorov-Smirnov distance between the
//   empirical and fitted curves (Clauset, Shalizi & Newman 2009, SIAM Review
//   51:661). a_min, a_max, n_used and n_decades are all reported so a collapsed
//   fitting range is visible rather than hidden inside a single number.
//
//   `min_fit_decades` exists because KS selection alone FAVOURS SHORT RANGES: a
//   short segment of any smooth curve looks like a power law, so the search
//   happily returns r^2 = 0.999 over half a decade. Measured on a 400x200 OCN
//   without the guard, the chosen range collapsed to 0.53-1.10 decades and beta
//   swung 0.29-0.52 with it. Requiring at least 1.5 decades stabilises it: the
//   diamond-square control then gives beta = 0.50-0.53 whatever the top
//   exclusion, and the OCN 0.37-0.48. If the constraint cannot be met the result
//   is NaN -- refusing to answer is correct when there is not enough range.
//
//   Expect real uncertainty even so. On a 96x96 grid the usable range is about
//   two decades, so beta is a check that the generator is in the right family,
//   not a precise measurement.
//
// AND THE ESTIMATOR MUST MATCH THE WINDOW THE FIT IS TAKEN OVER
//   Excluding the top of the range makes the fitted sample DOUBLY truncated, on
//   [a_min, a_max] and nowhere else, so the exponent is the truncated-Pareto MLE
//   (Aban, Meerschaert & Panorska 2006, JASA 101:270) and not the untruncated
//   Clauset form. Using the untruncated one here is not a refinement issue: it
//   is biased high by about the size of the effect, because the largest
//   ln(a/a_min) terms are exactly the ones the upper exclusion removed. That bug
//   was the entire reported gap to the literature and is described at the point
//   of the fix in compute_area_scaling.
// -----------------------------------------------------------------------------
struct lsdtt_area_scaling_result
{
    // MLE exponent for the doubly truncated power law over [a_min, a_max]
    // (Aban et al. 2006). This is the value to use. beta_stderr comes from the
    // Fisher information of that same truncated law, so it widens as the fitted
    // window narrows.
    double beta        = std::numeric_limits<double>::quiet_NaN();
    double beta_stderr = std::numeric_limits<double>::quiet_NaN();

    // Least-squares exponent from the log-log exceedance curve, and its r^2.
    // Kept as DIAGNOSTICS, not as the answer: the regression estimator is
    // biased (Clauset et al. 2009 sec. 3.1), and measured here it swung over
    // 0.29-0.68 with the fitting window while the MLE did not. A low r_squared
    // is still worth reading -- it says the curve is not straight in log-log
    // over the fitted range -- and a large beta_ols/beta gap says the same.
    double beta_ols    = std::numeric_limits<double>::quiet_NaN();
    double r_squared   = std::numeric_limits<double>::quiet_NaN();

    // Lower cutoff of the fitted range, in the units of the supplied areas, and
    // how much data survived it. n_decades is log10(a_max / a_min): below about
    // 1.5 the exponent should not be trusted, and on small grids it often is.
    double       a_min     = std::numeric_limits<double>::quiet_NaN();
    double       a_max     = std::numeric_limits<double>::quiet_NaN();
    std::size_t  n_used    = 0;
    std::size_t  n_total   = 0;
    double       n_decades = std::numeric_limits<double>::quiet_NaN();

    // KS distance between the empirical tail above a_min and the fitted law.
    double ks_distance = std::numeric_limits<double>::quiet_NaN();

    // The curve itself, ascending in area, for plotting: p_exceed[i] is the
    // fraction of valid cells with area >= a[i]. Covers the FULL range, not just
    // the fitted part, so a reader can see where the fit was taken.
    std::vector<double> a;
    std::vector<double> p_exceed;
};

// -----------------------------------------------------------------------------
// compute_area_scaling
//
// Fits P(A > a) ~ a^-beta over an automatically selected intermediate window
// [a_min, a_max], by maximum likelihood for a power law truncated to that
// window. `beta_ols` is the least-squares slope of log10 P on log10 a over the
// same window, kept as a diagnostic: the two are independent estimators of the
// same exponent, so a wide gap means the window is not a power law.
//
// `areas` is any per-cell drainage-area field (pixel counts or m^2 -- beta is
// dimensionless, so the units only shift a_min). Cells with mask == 0, or with
// area <= 0, are excluded.
//
// `min_area` optionally forces a lower bound before cutoff selection; pass the
// channel threshold to restrict the fit to the channel network. 0 disables it.
// -----------------------------------------------------------------------------
lsdtt_area_scaling_result compute_area_scaling(
    const std::vector<double>&        areas,
    const std::vector<std::uint8_t>&  mask,
    double                            min_area = 0.0,
    double                            upper_exclude_decades = 1.0,
    double                            min_fit_decades       = 1.5
);

// Single-row summary CSV (beta and the fitting-range diagnostics).
void write_area_scaling_summary(
    const lsdtt_area_scaling_result& result,
    const std::string&               out_path
);

// The exceedance curve, one row per distinct area (ascending).
void write_area_scaling_curve(
    const lsdtt_area_scaling_result& result,
    const std::string&               out_path
);


} // namespace lsdtt
