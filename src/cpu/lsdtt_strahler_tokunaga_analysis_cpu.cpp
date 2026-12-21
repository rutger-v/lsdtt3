// lsdtt_strahler_tokunaga_analysis_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_strahler_tokunaga_analysis_cpu.hpp"
#include "../utils/lsdtt_grid_neighbours.hpp"
#include "../utils/lsdtt_statistics.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "lsdtt_channel_network_analysis_cpu.hpp"
#include "../core/lsdtt_vector_utils.hpp"
#include "../utils/lsdtt_regression.hpp"
#include "../utils/lsdtt_raster_geometry.hpp"
#include "../utils/lsdtt_polygon_geometry.hpp"

namespace lsdtt
{
namespace
{

double quiet_nan()
{
    return std::numeric_limits<double>::quiet_NaN();
}

std::vector<double> build_cumulative_distance(
    const std::vector<lsdtt_xy>& xy
)
{
    std::vector<double> cumulative(xy.size(), 0.0);

    for (std::size_t i = 1; i < xy.size(); ++i)
    {
        cumulative[i] =
            cumulative[i - 1] + planar_distance(xy[i - 1], xy[i]);
    }

    return cumulative;
}

std::string precise_string(double value)
{
    std::ostringstream ss;
    ss.precision(17);
    ss << value;
    return ss.str();
}

std::string csv_prefix_from_path(const std::string& out_path)
{
    const std::string suffix = ".csv";

    if (out_path.size() >= suffix.size() &&
        out_path.compare(out_path.size() - suffix.size(), suffix.size(), suffix) == 0)
    {
        return out_path.substr(0, out_path.size() - suffix.size());
    }

    return out_path;
}

void validate_elevation_matches_flow(
    const lsdtt_flow_base&  flow,
    const lsdtt_raster_cpu& elevation
)
{
    const lsdtt_raster_meta& fm = flow.meta();
    const lsdtt_raster_meta& em = elevation.get_meta();

    if (fm.n_rows != em.n_rows || fm.n_cols != em.n_cols)
    {
        throw std::runtime_error(
            "build_strahler_channel_network: elevation raster dimensions do not "
            "match flow raster dimensions"
        );
    }

    if (fm.cell_size != em.cell_size ||
        fm.x_min     != em.x_min ||
        fm.y_min     != em.y_min)
    {
        throw std::runtime_error(
            "build_strahler_channel_network: elevation raster georeferencing does "
            "not match flow raster georeferencing"
        );
    }
}

double elevation_at_flat(
    const lsdtt_raster_cpu& elevation,
    std::int64_t            flat
)
{
    const std::vector<float>& data = elevation.get_data();

    if (flat < 0 || flat >= static_cast<std::int64_t>(data.size()))
    {
        throw std::runtime_error(
            "elevation_at_flat: flat index out of raster range"
        );
    }

    return static_cast<double>(data[static_cast<std::size_t>(flat)]);
}

lsdtt_lonlat flat_to_lonlat(
    const lsdtt_flow_base&             flow,
    std::int64_t                       flat,
    const lsdtt_coordinate_transform&  transform
)
{
    const int row = flow.row_from_flat_unchecked(flat);
    const int col = flow.col_from_flat_unchecked(flat);

    return cell_center_to_lonlat(flow.meta(), row, col, transform);
}

bool is_strahler_channel_head(
    const lsdtt_junction_network_base& network,
    std::int32_t                       junction
)
{
    if (!network.is_valid_junction(junction))
    {
        return false;
    }

    if (network.is_outlet_junction(junction))
    {
        return false;
    }

    const std::int32_t order =
        network.stream_order_of_junction(junction);

    const lsdtt_junction_index_slice donors =
        network.donor_junctions(junction);

    for (const std::int32_t* it = donors.begin(); it != donors.end(); ++it)
    {
        if (network.stream_order_of_junction(*it) == order)
        {
            return false;
        }
    }

    return true;
}

void append_traced_link_geometry(
    lsdtt_strahler_channel&             channel,
    const lsdtt_traced_channel_link&    link,
    bool                                first_link
)
{
    if (first_link)
    {
        channel.flats = link.flats;
        channel.xy    = link.xy;
        return;
    }

    if (link.flats.empty() || link.xy.empty())
    {
        throw std::runtime_error(
            "append_traced_link_geometry: traced link geometry is empty"
        );
    }

    channel.flats.insert(
        channel.flats.end(),
        link.flats.begin() + 1,
        link.flats.end()
    );

    channel.xy.insert(
        channel.xy.end(),
        link.xy.begin() + 1,
        link.xy.end()
    );
}

} // unnamed namespace

// -----------------------------------------------------------------------------
// build_strahler_channel_network
// -----------------------------------------------------------------------------
lsdtt_strahler_channel_network build_strahler_channel_network(
    const lsdtt_flow_base&             flow,
    const lsdtt_junction_network_base& network,
    const lsdtt_raster_cpu&            elevation
)
{
    if (flow.empty())
    {
        throw std::runtime_error(
            "build_strahler_channel_network: flow object is empty"
        );
    }

    if (network.empty())
    {
        throw std::runtime_error(
            "build_strahler_channel_network: junction network is empty"
        );
    }

    validate_elevation_matches_flow(flow, elevation);

    lsdtt_strahler_channel_network result;
    result.channel_id_of_upstream_junction.assign(
        static_cast<std::size_t>(network.n_junctions()),
        -1
    );

    std::vector<std::int32_t> heads;
    heads.reserve(static_cast<std::size_t>(network.n_junctions()));

    for (std::int32_t j = 0; j < network.n_junctions(); ++j)
    {
        if (is_strahler_channel_head(network, j))
        {
            heads.push_back(j);
        }
    }

    for (const std::int32_t head : heads)
    {
        const std::int32_t order =
            network.stream_order_of_junction(head);

        lsdtt_strahler_channel channel;
        channel.channel_id      = static_cast<std::int32_t>(result.channels.size());
        channel.strahler_order  = order;
        channel.upstream_junction = head;

        std::int32_t current_upstream_junction = head;
        bool first_link = true;

        while (true)
        {
            if (!network.is_valid_junction(current_upstream_junction))
            {
                throw std::runtime_error(
                    "build_strahler_channel_network: encountered invalid "
                    "upstream junction while building Strahler channel"
                );
            }

            if (network.is_outlet_junction(current_upstream_junction))
            {
                throw std::runtime_error(
                    "build_strahler_channel_network: attempted to start or "
                    "continue a Strahler channel from an outlet junction"
                );
            }

            const std::size_t idx =
                static_cast<std::size_t>(current_upstream_junction);

            if (result.channel_id_of_upstream_junction[idx] >= 0)
            {
                throw std::runtime_error(
                    "build_strahler_channel_network: compact link upstream "
                    "junction assigned to more than one Strahler channel"
                );
            }

            const lsdtt_traced_channel_link traced =
                trace_channel_link_between_junctions(
                    flow,
                    network,
                    current_upstream_junction
                );

            result.channel_id_of_upstream_junction[idx] = channel.channel_id;
            channel.compact_link_upstream_junctions.push_back(
                current_upstream_junction
            );

            append_traced_link_geometry(channel, traced, first_link);
            first_link = false;

            channel.downstream_junction = traced.downstream_junction;

            if (network.is_outlet_junction(traced.downstream_junction))
            {
                channel.flows_to_outlet = true;
                break;
            }

            const std::int32_t downstream_order =
                network.stream_order_of_junction(traced.downstream_junction);

            if (downstream_order != order)
            {
                break;
            }

            current_upstream_junction = traced.downstream_junction;
        }

        if (channel.flats.empty() || channel.xy.empty())
        {
            throw std::runtime_error(
                "build_strahler_channel_network: constructed empty Strahler channel"
            );
        }

        channel.upstream_flat = channel.flats.front();
        channel.downstream_flat = channel.flats.back();

        channel.cumulative_distance_from_upstream_metres =
            build_cumulative_distance(channel.xy);

        channel.total_length_metres =
            channel.cumulative_distance_from_upstream_metres.empty()
                ? 0.0
                : channel.cumulative_distance_from_upstream_metres.back();

        channel.upstream_elevation =
            elevation_at_flat(elevation, channel.upstream_flat);

        channel.downstream_elevation =
            elevation_at_flat(elevation, channel.downstream_flat);

        channel.elevation_drop_metres =
            channel.upstream_elevation - channel.downstream_elevation;

        if (channel.total_length_metres > 0.0)
        {
            channel.mean_slope =
                channel.elevation_drop_metres / channel.total_length_metres;
        }
        else
        {
            channel.mean_slope = quiet_nan();
        }

        result.channels.push_back(std::move(channel));
    }

    // Defensive completeness check:
    // every non-outlet junction should be the upstream end of exactly one
    // compact link, and therefore should belong to exactly one Strahler channel.
    for (std::int32_t j = 0; j < network.n_junctions(); ++j)
    {
        if (!network.is_outlet_junction(j) &&
            result.channel_id_of_upstream_junction[static_cast<std::size_t>(j)] < 0)
        {
            throw std::runtime_error(
                "build_strahler_channel_network: some non-outlet compact links "
                "were not assigned to any Strahler channel"
            );
        }
    }

    return result;
}

// -----------------------------------------------------------------------------
// assign_tokunaga_receiver_channels
// -----------------------------------------------------------------------------
void assign_tokunaga_receiver_channels(
    lsdtt_strahler_channel_network& strahler_network
)
{
    for (auto& channel : strahler_network.channels)
    {
        channel.receiver_channel_id = -1;
        channel.receiver_order      = -1;
        channel.tokunaga_offset     = -1;
        channel.side_tributary      = false;

        if (channel.flows_to_outlet)
        {
            continue;
        }

        if (channel.downstream_junction < 0 ||
            channel.downstream_junction >=
            static_cast<std::int32_t>(strahler_network.channel_id_of_upstream_junction.size()))
        {
            throw std::runtime_error(
                "assign_tokunaga_receiver_channels: downstream junction index "
                "out of range"
            );
        }

        const std::int32_t receiver_channel_id =
            strahler_network.channel_id_of_upstream_junction[
                static_cast<std::size_t>(channel.downstream_junction)
            ];

        if (receiver_channel_id < 0)
        {
            throw std::runtime_error(
                "assign_tokunaga_receiver_channels: non-outlet Strahler channel "
                "does not map to a receiving Strahler channel"
            );
        }

        if (receiver_channel_id >=
            static_cast<std::int32_t>(strahler_network.channels.size()))
        {
            throw std::runtime_error(
                "assign_tokunaga_receiver_channels: receiver channel id out of range"
            );
        }

        const lsdtt_strahler_channel& receiver =
            strahler_network.channels[static_cast<std::size_t>(receiver_channel_id)];

        channel.receiver_channel_id = receiver_channel_id;
        channel.receiver_order      = receiver.strahler_order;
        channel.tokunaga_offset     = receiver.strahler_order - channel.strahler_order;

        // Strahler channels are maximal same-order chains, so a donor always
        // ends on a channel of strictly higher order.
        if (channel.tokunaga_offset < 1)
        {
            throw std::runtime_error(
                "assign_tokunaga_receiver_channels: channel " +
                std::to_string(channel.channel_id) + " (order " +
                std::to_string(channel.strahler_order) + ") drains into channel " +
                std::to_string(receiver_channel_id) + " of order " +
                std::to_string(receiver.strahler_order) +
                "; a receiver must be of higher order"
            );
        }

        // A creator ends at the receiver's upstream junction and is one order
        // below it; everything else (including lower orders entering at that
        // same junction) is a side tributary.
        const bool ends_at_receiver_head =
            channel.downstream_junction == receiver.upstream_junction;
        channel.side_tributary =
            !(ends_at_receiver_head && channel.tokunaga_offset == 1);
    }
}

// -----------------------------------------------------------------------------
// flag_strahler_channel_basin_completeness
// -----------------------------------------------------------------------------
void flag_strahler_channel_basin_completeness(
    lsdtt_strahler_channel_network& strahler_network,
    const lsdtt_flow_base&          flow
)
{
    if (!flow.has_s_vector())
    {
        throw std::runtime_error(
            "flag_strahler_channel_basin_completeness: the flow object has no s-vector"
        );
    }

    // Touching an open edge or nodata, per cell (0 / 1; 2 = not yet tested).
    // Tested lazily: only cells in some channel's basin are ever visited.
    std::vector<std::uint8_t> touches(flow.full_grid_size(), std::uint8_t{2});

    for (auto& channel : strahler_network.channels)
    {
        if (channel.flats.empty())
        {
            channel.basin_complete = false;
            continue;
        }
        const std::int64_t last_own =
            channel.flats.size() >= 2 ? channel.flats[channel.flats.size() - 2]
                                      : channel.flats.front();

        bool complete = true;
        const lsdtt_flat_index_slice basin = flow.upslope_nodes(last_own);
        for (const std::int64_t* it = basin.begin(); it != basin.end(); ++it)
        {
            const std::size_t i = static_cast<std::size_t>(*it);
            if (touches[i] == 2)
                touches[i] = flow.is_influenced_by_invalid(*it) ? 1 : 0;
            if (touches[i] == 1)
            {
                complete = false;
                break;
            }
        }
        channel.basin_complete = complete;
    }
}

// -----------------------------------------------------------------------------
// Tokunaga counts
// -----------------------------------------------------------------------------
namespace
{
bool channel_counts(const lsdtt_strahler_channel& c, const lsdtt_tokunaga_options& o)
{
    return !o.reject_incomplete_channels || c.basin_complete;
}

std::int32_t max_strahler_order(const lsdtt_strahler_channel_network& net)
{
    std::int32_t m = 0;
    for (const auto& c : net.channels) m = std::max(m, c.strahler_order);
    return m;
}
} // namespace

std::vector<lsdtt_tokunaga_order_count> calculate_tokunaga_order_counts(
    const lsdtt_strahler_channel_network& strahler_network,
    const lsdtt_tokunaga_options&         options
)
{
    const std::int32_t omega = max_strahler_order(strahler_network);
    std::vector<lsdtt_tokunaga_order_count> out(static_cast<std::size_t>(std::max(omega, 0)));
    for (std::int32_t j = 1; j <= omega; ++j) out[static_cast<std::size_t>(j - 1)].order = j;
    for (const auto& c : strahler_network.channels)
    {
        if (c.strahler_order < 1) continue;
        auto& oc = out[static_cast<std::size_t>(c.strahler_order - 1)];
        ++oc.n_channels;
        if (!c.basin_complete) ++oc.n_incomplete;
        if (channel_counts(c, options)) ++oc.n_used;
    }
    return out;
}

std::vector<lsdtt_tokunaga_pair_count> calculate_tokunaga_pair_counts(
    const lsdtt_strahler_channel_network& strahler_network,
    const lsdtt_tokunaga_options&         options
)
{
    const std::vector<lsdtt_tokunaga_order_count> orders =
        calculate_tokunaga_order_counts(strahler_network, options);
    const std::int32_t omega = static_cast<std::int32_t>(orders.size());

    // N_ij in a dense (omega x omega) table, j-major.
    std::vector<std::int64_t> nij(static_cast<std::size_t>(omega) * static_cast<std::size_t>(omega), 0);
    for (const auto& c : strahler_network.channels)
    {
        if (!c.side_tributary || c.receiver_channel_id < 0) continue;
        const lsdtt_strahler_channel& rec =
            strahler_network.channels[static_cast<std::size_t>(c.receiver_channel_id)];
        if (!channel_counts(rec, options)) continue;
        if (!channel_counts(c, options))
        {
            // Cannot happen: the donor's basin lies inside the receiver's.
            throw std::runtime_error(
                "calculate_tokunaga_pair_counts: an incomplete channel drains "
                "into a complete one"
            );
        }
        const std::int32_t i = c.strahler_order, j = rec.strahler_order;
        ++nij[static_cast<std::size_t>(j - 1) * static_cast<std::size_t>(omega) +
              static_cast<std::size_t>(i - 1)];
    }

    std::vector<lsdtt_tokunaga_pair_count> out;
    for (std::int32_t j = 2; j <= omega; ++j)
    {
        const std::int64_t Nj = orders[static_cast<std::size_t>(j - 1)].n_used;
        if (Nj <= 0) continue;
        for (std::int32_t i = 1; i < j; ++i)
        {
            lsdtt_tokunaga_pair_count p;
            p.donor_order          = i;
            p.receiver_order       = j;
            p.n_side_tributaries   = nij[static_cast<std::size_t>(j - 1) * static_cast<std::size_t>(omega) +
                                         static_cast<std::size_t>(i - 1)];
            p.n_receiving_channels = Nj;
            p.t_ij = static_cast<double>(p.n_side_tributaries) / static_cast<double>(Nj);
            out.push_back(p);
        }
    }
    return out;
}

std::vector<lsdtt_tokunaga_offset_stat> calculate_tokunaga_offset_statistics(
    const std::vector<lsdtt_tokunaga_pair_count>& pair_counts
)
{
    std::map<std::int32_t, lsdtt_tokunaga_offset_stat> by_k;
    std::map<std::int32_t, double> sum_t;
    for (const auto& p : pair_counts)
    {
        if (p.n_receiving_channels <= 0) continue;
        const std::int32_t k = p.receiver_order - p.donor_order;
        lsdtt_tokunaga_offset_stat& st = by_k[k];
        st.offset = k;
        ++st.n_receiver_orders;
        st.n_side_tributaries   += p.n_side_tributaries;
        st.n_receiving_channels += p.n_receiving_channels;
        sum_t[k] += p.t_ij;
    }
    std::vector<lsdtt_tokunaga_offset_stat> out;
    for (auto& kv : by_k)
    {
        lsdtt_tokunaga_offset_stat st = kv.second;
        st.mean_t   = sum_t[kv.first] / static_cast<double>(st.n_receiver_orders);
        st.pooled_t = static_cast<double>(st.n_side_tributaries) /
                      static_cast<double>(st.n_receiving_channels);
        out.push_back(st);
    }
    return out;
}

// -----------------------------------------------------------------------------
// fit_tokunaga_law (ols on log mean_t)
// -----------------------------------------------------------------------------
lsdtt_tokunaga_fit fit_tokunaga_law(
    const std::vector<lsdtt_tokunaga_offset_stat>& offset_stats
)
{
    lsdtt_tokunaga_fit result;

    std::vector<double> x;
    std::vector<double> y;
    for (const auto& stat : offset_stats)
    {
        if (stat.offset < 1) continue;
        if (!std::isfinite(stat.mean_t) || stat.mean_t <= 0.0) continue;
        x.push_back(static_cast<double>(stat.offset - 1));
        y.push_back(std::log(stat.mean_t));
    }

    if (x.size() < 2)
    {
        return result;
    }

    const lsdtt_linear_regression_result fit = compute_linear_regression(x, y);
    if (!fit.has_finite_slope)
    {
        return result;
    }

    result.valid          = true;
    result.intercept      = fit.intercept;
    result.exponent       = fit.slope;
    result.exponent_se    = fit.slope_standard_error;
    result.a              = std::exp(fit.intercept);
    result.c              = std::exp(fit.slope);
    result.r_squared      = fit.r_squared;
    result.n_offsets_used = fit.n_points;
    return result;
}

// -----------------------------------------------------------------------------
// fit_tokunaga_law_poisson (GLM on the (i, j) cells, exposure N_j)
// -----------------------------------------------------------------------------
lsdtt_tokunaga_fit fit_tokunaga_law_poisson(
    const std::vector<lsdtt_tokunaga_pair_count>& pair_counts
)
{
    lsdtt_tokunaga_fit result;
    std::vector<double> x, y, off;
    std::map<std::int32_t, int> offsets;
    for (const auto& p : pair_counts)
    {
        if (p.n_receiving_channels <= 0) continue;
        const std::int32_t k = p.receiver_order - p.donor_order;
        if (k < 1) continue;
        x.push_back(static_cast<double>(k - 1));
        y.push_back(static_cast<double>(p.n_side_tributaries));
        off.push_back(std::log(static_cast<double>(p.n_receiving_channels)));
        offsets[k] = 1;
    }
    if (offsets.size() < 2) return result;

    const lsdtt_poisson_regression_result g = compute_poisson_log_linear_regression(x, y, off);
    if (!g.valid) return result;

    result.valid          = true;
    result.intercept      = g.intercept;
    result.exponent       = g.slope;
    result.exponent_se    = g.slope_se;
    result.a              = std::exp(g.intercept);
    result.c              = std::exp(g.slope);
    result.n_offsets_used = offsets.size();
    result.n_pairs_used   = x.size();
    return result;
}

// -----------------------------------------------------------------------------
// analyse_tokunaga_self_similarity
// -----------------------------------------------------------------------------
lsdtt_tokunaga_self_similarity_test analyse_tokunaga_self_similarity(
    const lsdtt_strahler_channel_network& strahler_network,
    const lsdtt_tokunaga_options&         options
)
{
    lsdtt_tokunaga_self_similarity_test result;
    result.rejected_incomplete_channels = options.reject_incomplete_channels;

    result.order_counts = calculate_tokunaga_order_counts(strahler_network, options);
    result.pair_counts  = calculate_tokunaga_pair_counts(strahler_network, options);
    result.offset_stats = calculate_tokunaga_offset_statistics(result.pair_counts);

    for (const auto& c : strahler_network.channels)
    {
        if (c.receiver_channel_id < 0 || c.side_tributary) continue;
        const lsdtt_strahler_channel& rec =
            strahler_network.channels[static_cast<std::size_t>(c.receiver_channel_id)];
        if (channel_counts(rec, options)) ++result.n_creator_channels;
    }

    result.fit         = fit_tokunaga_law(result.offset_stats);
    result.fit_poisson = fit_tokunaga_law_poisson(result.pair_counts);

    if (result.fit.valid)
    {
        double sse = 0.0;
        std::size_t n = 0;
        for (const auto& stat : result.offset_stats)
        {
            if (stat.offset < 1 || !std::isfinite(stat.mean_t) || stat.mean_t <= 0.0) continue;
            const double r = std::log(stat.mean_t) -
                (result.fit.intercept + result.fit.exponent * static_cast<double>(stat.offset - 1));
            sse += r * r;
            ++n;
        }
        if (n > 0) result.rmse_log_space = std::sqrt(sse / static_cast<double>(n));
    }

    result.valid = !result.pair_counts.empty();
    return result;
}

// -----------------------------------------------------------------------------
// write_strahler_channels
//
// Strahler-focused writer for derived Strahler-channel geometry.
//
// Geometry:
//   one line feature per Strahler channel
//
// Theme:
//   longitudinal and order properties of the aggregated same-order channel,
//   such as Strahler order, length, elevation drop, and mean slope.
//
// This writer and write_tokunaga_channels() use the same underlying channel
// geometry. They differ only in the attributes attached to that geometry.
// -----------------------------------------------------------------------------

void write_strahler_channels(
    const lsdtt_strahler_channel_network& strahler_network,
    const lsdtt_flow_base&                flow,
    const std::string&                    out_path,
    point_output_format                   format,
    const std::string&                    layer_name,
    bool                                  spatial_index
)
{
    if (flow.empty())
    {
        throw std::runtime_error(
            "write_strahler_channels: flow object is empty"
        );
    }

    lsdtt_data_loader loader;


    // -------------------------------------------------------------------------
    // CSV output
    //
    // This is the Strahler-focused tabular export. Each row represents one
    // Strahler channel and includes endpoint coordinates in EPSG:4326 together
    // with Strahler and longitudinal metrics.
    // -------------------------------------------------------------------------
    if (format == point_output_format::csv)
    {
        if (flow.meta().crs_wkt.empty())
        {
            throw std::runtime_error(
                "write_strahler_channels: CSV output requires a valid raster CRS "
                "so coordinates can be transformed to EPSG:4326"
            );
        }

        const lsdtt_coordinate_transform transform =
            lsdtt_coordinate_transform::from_epsg(flow.meta().crs_wkt, 4326);

        std::vector<std::string> headers =
        {
            "channel_id",
            "strahler_order",
            "receiver_order",
            "tokunaga_offset",
            "receiver_channel_id",
            "flows_to_outlet",
            "upstream_junction",
            "downstream_junction",
            "n_compact_links",
            "n_nodes",
            "length_metres",
            "elevation_drop_metres",
            "mean_slope",
            "upstream_elevation",
            "downstream_elevation",
            "upstream_latitude",
            "upstream_longitude",
            "downstream_latitude",
            "downstream_longitude"
        };

        std::vector<std::vector<std::string>> rows;
        rows.reserve(strahler_network.channels.size());

        for (const auto& channel : strahler_network.channels)
        {
            if (channel.empty())
            {
                continue;
            }

            const lsdtt_lonlat ll_up =
                flat_to_lonlat(flow, channel.upstream_flat, transform);

            const lsdtt_lonlat ll_down =
                flat_to_lonlat(flow, channel.downstream_flat, transform);

            rows.push_back({
                std::to_string(channel.channel_id),
                std::to_string(channel.strahler_order),
                std::to_string(channel.receiver_order),
                std::to_string(channel.tokunaga_offset),
                std::to_string(channel.receiver_channel_id),
                channel.flows_to_outlet ? "1" : "0",
                std::to_string(channel.upstream_junction),
                std::to_string(channel.downstream_junction),
                std::to_string(channel.compact_link_upstream_junctions.size()),
                std::to_string(channel.size()),
                precise_string(channel.total_length_metres),
                precise_string(channel.elevation_drop_metres),
                precise_string(channel.mean_slope),
                precise_string(channel.upstream_elevation),
                precise_string(channel.downstream_elevation),
                precise_string(ll_up.latitude),
                precise_string(ll_up.longitude),
                precise_string(ll_down.latitude),
                precise_string(ll_down.longitude)
            });
        }

        loader.write_csv(out_path, headers, rows);
        return;
    }



    // -------------------------------------------------------------------------
    // Vector output
    //
    // One line feature per Strahler channel in the raster CRS.
    //
    // This is the Strahler-themed attribute view of the derived channel
    // geometry. Geometry is shared conceptually with the Tokunaga channel
    // writer, but the attribute schema here is centred on Strahler order,
    // channel length, channel drop, and mean slope.
    // -------------------------------------------------------------------------
    const vector_output_format out_format =
        convert_point_to_vector_output_format(format);

    lsdtt_vector_schema schema;
    schema.field_names = {
        "channel_id",
        "strahler_order",
        "receiver_order",
        "tok_offset",
        "recv_ch_id",
        "flows_out",
        "up_junction",
        "down_junction",
        "n_links",
        "n_nodes",
        "length_m",
        "drop_m",
        "mean_slope"
    };
    schema.field_types = {
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::double_type,
        lsdtt_vector_field_type::double_type,
        lsdtt_vector_field_type::double_type
    };

    loader.begin_vector_write(
        out_path,
        layer_name,
        schema,
        flow.meta().crs_wkt,
        out_format,
        spatial_index
    );

    for (const auto& channel : strahler_network.channels)
    {
        if (channel.empty())
        {
            continue;
        }

        loader.write_line(
            channel.xy,
            {
                static_cast<std::int64_t>(channel.channel_id),
                static_cast<std::int64_t>(channel.strahler_order),
                static_cast<std::int64_t>(channel.receiver_order),
                static_cast<std::int64_t>(channel.tokunaga_offset),
                static_cast<std::int64_t>(channel.receiver_channel_id),
                static_cast<std::int64_t>(channel.flows_to_outlet ? 1 : 0),
                static_cast<std::int64_t>(channel.upstream_junction),
                static_cast<std::int64_t>(channel.downstream_junction),
                static_cast<std::int64_t>(channel.compact_link_upstream_junctions.size()),
                static_cast<std::int64_t>(channel.size()),
                channel.total_length_metres,
                channel.elevation_drop_metres,
                channel.mean_slope
            }
        );
    }

    loader.finish_vector_write();
}

// -----------------------------------------------------------------------------
// write_tokunaga_channel_data
//
// Write one CSV row per Strahler channel containing Tokunaga-oriented channel
// attributes.
//
// Unlike write_tokunaga_channels(), this is a table-only export and does not
// write geometry. It is intended for downstream statistical analysis in R,
// Python, or similar tools.
// -----------------------------------------------------------------------------
void write_tokunaga_channel_data(
    const lsdtt_strahler_channel_network& strahler_network,
    const std::string&                    out_path
)
{
    lsdtt_data_loader loader;

    std::vector<std::string> headers =
    {
        "channel_id",
        "strahler_order",
        "receiver_channel_id",
        "receiver_order",
        "tokunaga_offset",
        "flows_to_outlet",
        "upstream_junction",
        "downstream_junction",
        "length_metres",
        "elevation_drop_metres",
        "mean_slope",
        "side_tributary",
        "basin_complete"
    };

    std::vector<std::vector<std::string>> rows;
    rows.reserve(strahler_network.channels.size());

    for (const auto& channel : strahler_network.channels)
    {
        if (channel.empty())
        {
            continue;
        }

        rows.push_back({
            std::to_string(channel.channel_id),
            std::to_string(channel.strahler_order),
            std::to_string(channel.receiver_channel_id),
            std::to_string(channel.receiver_order),
            std::to_string(channel.tokunaga_offset),
            channel.flows_to_outlet ? "1" : "0",
            std::to_string(channel.upstream_junction),
            std::to_string(channel.downstream_junction),
            precise_string(channel.total_length_metres),
            precise_string(channel.elevation_drop_metres),
            precise_string(channel.mean_slope),
            channel.side_tributary ? "1" : "0",
            channel.basin_complete ? "1" : "0"
        });
    }

    loader.write_csv(out_path, headers, rows);
}

// -----------------------------------------------------------------------------
// write_tokunaga_summary_data
//
// Four tables, from the prefix of out_path (definitions in the header):
//   _order_counts.csv  order, n_channels, n_incomplete, n_used (N_j),
//                      rejected_incomplete_channels
//   _pair_counts.csv   donor_order, receiver_order, offset,
//                      n_side_tributaries (N_ij), n_receiving_channels (N_j),
//                      t_ij; every (i, j) with i < j and N_j > 0
//   _offset_stats.csv  offset, n_receiver_orders, n_side_tributaries,
//                      n_receiving_channels, mean_t, pooled_t
//   _fit.csv           method (ols, poisson), valid, a, c, intercept,
//                      exponent, r_squared, n_offsets_used, rmse_log_space,
//                      exponent_se, n_pairs_used, n_creator_channels
// -----------------------------------------------------------------------------
void write_tokunaga_summary_data(
    const lsdtt_tokunaga_self_similarity_test& tokunaga_result,
    const std::string&                         out_path
)
{
    lsdtt_data_loader loader;
    const std::string prefix = csv_prefix_from_path(out_path);
    const std::string rejected = tokunaga_result.rejected_incomplete_channels ? "1" : "0";

    {
        std::vector<std::vector<std::string>> rows;
        for (const auto& o : tokunaga_result.order_counts)
            rows.push_back({std::to_string(o.order), std::to_string(o.n_channels),
                            std::to_string(o.n_incomplete), std::to_string(o.n_used), rejected});
        loader.write_csv(prefix + "_order_counts.csv",
                         {"order", "n_channels", "n_incomplete", "n_used",
                          "rejected_incomplete_channels"},
                         rows);
    }

    {
        std::vector<std::vector<std::string>> rows;
        for (const auto& p : tokunaga_result.pair_counts)
            rows.push_back({std::to_string(p.donor_order), std::to_string(p.receiver_order),
                            std::to_string(p.receiver_order - p.donor_order),
                            std::to_string(p.n_side_tributaries),
                            std::to_string(p.n_receiving_channels), precise_string(p.t_ij)});
        loader.write_csv(prefix + "_pair_counts.csv",
                         {"donor_order", "receiver_order", "offset", "n_side_tributaries",
                          "n_receiving_channels", "t_ij"},
                         rows);
    }

    {
        std::vector<std::vector<std::string>> rows;
        for (const auto& o : tokunaga_result.offset_stats)
            rows.push_back({std::to_string(o.offset), std::to_string(o.n_receiver_orders),
                            std::to_string(o.n_side_tributaries),
                            std::to_string(o.n_receiving_channels), precise_string(o.mean_t),
                            precise_string(o.pooled_t)});
        loader.write_csv(prefix + "_offset_stats.csv",
                         {"offset", "n_receiver_orders", "n_side_tributaries",
                          "n_receiving_channels", "mean_t", "pooled_t"},
                         rows);
    }

    {
        auto row = [&](const char* method, const lsdtt_tokunaga_fit& f, double rmse) {
            return std::vector<std::string>{
                method, f.valid ? "1" : "0", precise_string(f.a), precise_string(f.c),
                precise_string(f.intercept), precise_string(f.exponent),
                precise_string(f.r_squared), std::to_string(f.n_offsets_used),
                precise_string(rmse), precise_string(f.exponent_se),
                std::to_string(f.n_pairs_used),
                std::to_string(tokunaga_result.n_creator_channels)};
        };
        loader.write_csv(prefix + "_fit.csv",
                         {"method", "valid", "a", "c", "intercept", "exponent", "r_squared",
                          "n_offsets_used", "rmse_log_space", "exponent_se", "n_pairs_used",
                          "n_creator_channels"},
                         {row("ols", tokunaga_result.fit, tokunaga_result.rmse_log_space),
                          row("poisson", tokunaga_result.fit_poisson,
                              std::numeric_limits<double>::quiet_NaN())});
    }
}


// -----------------------------------------------------------------------------
// write_tokunaga_channels
//
// Tokunaga-focused writer for derived Strahler-channel geometry.
//
// Geometry:
//   one line feature per Strahler channel
//
// Theme:
//   Tokunaga order-pair information attached to each Strahler channel,
//   including donor order, receiver order, Tokunaga offset, and receiving
//   channel id where applicable.
//
// This writer intentionally reuses the same line geometry as
// write_strahler_channels(). The difference is thematic: this output is for
// Tokunaga topology analysis and visualisation, whereas the Strahler writer is
// for Strahler longitudinal/channel metrics.
// -----------------------------------------------------------------------------

void write_tokunaga_channels(
    const lsdtt_strahler_channel_network& strahler_network,
    const lsdtt_flow_base&                flow,
    const std::string&                    out_path,
    point_output_format                   format,
    const std::string&                    layer_name,
    bool                                  spatial_index
)
{
    if (flow.empty())
    {
        throw std::runtime_error(
            "write_tokunaga_channels: flow object is empty"
        );
    }

    lsdtt_data_loader loader;


    // -------------------------------------------------------------------------
    // CSV output
    //
    // This is the Tokunaga-focused tabular export. Each row represents one
    // Strahler channel, but the attribute table is centred on Tokunaga order
    // pairing: donor order, receiver order, Tokunaga offset, and receiver
    // channel id. Endpoint coordinates are written in EPSG:4326.
    // -------------------------------------------------------------------------
    if (format == point_output_format::csv)
    {
        if (flow.meta().crs_wkt.empty())
        {
            throw std::runtime_error(
                "write_tokunaga_channels: CSV output requires a valid raster CRS "
                "so coordinates can be transformed to EPSG:4326"
            );
        }

        const lsdtt_coordinate_transform transform =
            lsdtt_coordinate_transform::from_epsg(flow.meta().crs_wkt, 4326);

        std::vector<std::string> headers =
        {
            "channel_id",
            "donor_order",
            "receiver_order",
            "tokunaga_offset",
            "receiver_channel_id",
            "flows_to_outlet",
            "upstream_junction",
            "downstream_junction",
            "length_metres",
            "elevation_drop_metres",
            "mean_slope",
            "upstream_latitude",
            "upstream_longitude",
            "downstream_latitude",
            "downstream_longitude",
            "side_tributary",
            "basin_complete"
        };

        std::vector<std::vector<std::string>> rows;
        rows.reserve(strahler_network.channels.size());

        for (const auto& channel : strahler_network.channels)
        {
            if (channel.empty())
            {
                continue;
            }

            const lsdtt_lonlat ll_up =
                flat_to_lonlat(flow, channel.upstream_flat, transform);

            const lsdtt_lonlat ll_down =
                flat_to_lonlat(flow, channel.downstream_flat, transform);

            rows.push_back({
                std::to_string(channel.channel_id),
                std::to_string(channel.strahler_order),
                std::to_string(channel.receiver_order),
                std::to_string(channel.tokunaga_offset),
                std::to_string(channel.receiver_channel_id),
                channel.flows_to_outlet ? "1" : "0",
                std::to_string(channel.upstream_junction),
                std::to_string(channel.downstream_junction),
                precise_string(channel.total_length_metres),
                precise_string(channel.elevation_drop_metres),
                precise_string(channel.mean_slope),
                precise_string(ll_up.latitude),
                precise_string(ll_up.longitude),
                precise_string(ll_down.latitude),
                precise_string(ll_down.longitude),
                channel.side_tributary ? "1" : "0",
                channel.basin_complete ? "1" : "0"
            });
        }

        loader.write_csv(out_path, headers, rows);
        return;
    }


    // -------------------------------------------------------------------------
    // Vector output
    //
    // One line feature per Strahler channel in the raster CRS.
    //
    // Geometry is the same derived Strahler-channel geometry used by the
    // Strahler writer. The difference is the attribute schema: this output is
    // intended for Tokunaga topology visualisation and analysis, so the fields
    // emphasise donor order, receiver order, Tokunaga offset, and related
    // network-structure information.
    // -------------------------------------------------------------------------
    const vector_output_format out_format =
        convert_point_to_vector_output_format(format);

    lsdtt_vector_schema schema;
    schema.field_names = {
        "channel_id",
        "donor_order",
        "receiver_order",
        "tok_offset",
        "recv_ch_id",
        "flows_out",
        "up_junction",
        "down_junction",
        "length_m",
        "drop_m",
        "mean_slope",
        "side_trib",
        "complete"
    };
    schema.field_types = {
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::double_type,
        lsdtt_vector_field_type::double_type,
        lsdtt_vector_field_type::double_type,
        lsdtt_vector_field_type::int64_type,
        lsdtt_vector_field_type::int64_type
    };

    loader.begin_vector_write(
        out_path,
        layer_name,
        schema,
        flow.meta().crs_wkt,
        out_format,
        spatial_index
    );

    for (const auto& channel : strahler_network.channels)
    {
        if (channel.empty())
        {
            continue;
        }

        loader.write_line(
            channel.xy,
            {
                static_cast<std::int64_t>(channel.channel_id),
                static_cast<std::int64_t>(channel.strahler_order),
                static_cast<std::int64_t>(channel.receiver_order),
                static_cast<std::int64_t>(channel.tokunaga_offset),
                static_cast<std::int64_t>(channel.receiver_channel_id),
                static_cast<std::int64_t>(channel.flows_to_outlet ? 1 : 0),
                static_cast<std::int64_t>(channel.upstream_junction),
                static_cast<std::int64_t>(channel.downstream_junction),
                channel.total_length_metres,
                channel.elevation_drop_metres,
                channel.mean_slope,
                static_cast<std::int64_t>(channel.side_tributary ? 1 : 0),
                static_cast<std::int64_t>(channel.basin_complete ? 1 : 0)
            }
        );
    }

    loader.finish_vector_write();
}



// -----------------------------------------------------------------------------
// area_ratio_summary_of_subset
//
// Computes the area-ratio summary scalars (median r, lambda over all x and the
// small-r tail, Horton R_A, and c_equivalent) from the subset of records given
// by idx. Shared by the point estimate, the bootstrap replicates, and the
// per-decade rows.
// -----------------------------------------------------------------------------
static lsdtt_area_ratio_summary area_ratio_summary_of_subset(
    const std::vector<lsdtt_junction_area_ratio>& recs,
    const std::vector<std::size_t>&               idx)
{
    lsdtt_area_ratio_summary s;

    std::vector<double> ratios;
    std::vector<double> xs;
    ratios.reserve(idx.size());
    xs.reserve(idx.size());
    for (const std::size_t i : idx)
    {
        const double r = recs[i].ratio;
        if (std::isfinite(r) && r > 0.0)
        {
            ratios.push_back(r);
            xs.push_back(-std::log(r));
        }
    }
    if (ratios.size() < 2) return s;

    std::vector<double> sorted_r = ratios;
    std::sort(sorted_r.begin(), sorted_r.end());
    s.median_ratio = sorted_r[sorted_r.size() / 2];

    double sx = 0.0;
    for (double v : xs) sx += v;
    const double mean_x = sx / static_cast<double>(xs.size());
    if (mean_x > 0.0) s.lambda_all = 1.0 / mean_x;

    std::vector<double> sorted_x = xs;
    std::sort(sorted_x.begin(), sorted_x.end());
    const double u = sorted_x[sorted_x.size() / 2];
    double st = 0.0;
    std::size_t nt = 0;
    for (double v : xs) { if (v >= u) { st += v - u; ++nt; } }
    if (nt > 0 && st > 0.0) s.lambda_tail = static_cast<double>(nt) / st;

    std::map<int, std::pair<double, long long>> per_order;
    for (const std::size_t i : idx)
    {
        const auto& r = recs[i];
        if (r.order_receiver >= 1 && r.area_down_cells > 0.0)
        {
            auto& p = per_order[r.order_receiver];
            p.first  += r.area_down_cells;
            p.second += 1;
        }
    }
    if (per_order.size() >= 2)
    {
        double n = 0.0, sxo = 0.0, syo = 0.0, sxy = 0.0, sxx = 0.0;
        for (const auto& kv : per_order)
        {
            const double mean_area =
                kv.second.first / static_cast<double>(kv.second.second);
            if (mean_area <= 0.0) continue;
            const double o = static_cast<double>(kv.first);
            const double y = std::log(mean_area);
            n += 1.0; sxo += o; syo += y; sxy += o * y; sxx += o * o;
        }
        const double denom = n * sxx - sxo * sxo;
        if (n >= 2.0 && std::abs(denom) > 1e-12)
        {
            s.r_a = std::exp((n * sxy - sxo * syo) / denom);
            if (std::isfinite(s.lambda_tail) && s.r_a > 0.0)
                s.c_equivalent = std::pow(s.r_a, s.lambda_tail);
        }
    }

    return s;
}

// percentile (0..100) of a copy-sorted vector of finite values
static double finite_percentile(std::vector<double> v, double p)
{
    v.erase(std::remove_if(v.begin(), v.end(),
            [](double x){ return !std::isfinite(x); }), v.end());
    return compute_quantile_interpolated_in_place(v, p / 100.0);
}

// =============================================================================
// compute_junction_area_ratios
// =============================================================================
lsdtt_junction_area_ratio_result compute_junction_area_ratios(
    const lsdtt_flow_base&             flow,
    const lsdtt_junction_network_base& network,
    std::int32_t                       n_bootstrap,
    std::uint64_t                      random_seed
)
{
    lsdtt_junction_area_ratio_result out;

    const lsdtt_raster_meta& meta = flow.meta();
    const int n_rows = meta.n_rows;
    const int n_cols = meta.n_cols;

    const lsdtt_raster_result nc = flow.get_n_contributing_pixels_raster();
    const std::vector<float>&   A = nc.data;
    const std::vector<uint8_t>& M = nc.mask;

    static constexpr const auto& dR = grid::d8_rowmajor_row;
    static constexpr const auto& dC = grid::d8_rowmajor_col;

    struct trib_t { double area; std::int32_t order; };

    const std::int32_t n_junc = network.n_junctions();
    out.junctions.reserve(static_cast<std::size_t>(n_junc));

    for (std::int32_t j = 0; j < n_junc; ++j)
    {
        if (!network.is_valid_junction(j)) continue;
        if (network.donor_count_of_junction(j) < 2) continue; // need a confluence

        const std::int64_t node = network.flat_of_junction(j);
        const int nr = flow.row_from_flat_unchecked(node);
        const int ncc = flow.col_from_flat_unchecked(node);

        // The merging tributaries are the D8 channel-donors of the confluence.
        std::vector<trib_t> tribs;
        for (int k = 0; k < 8; ++k)
        {
            const int r2 = nr + dR[k];
            const int c2 = ncc + dC[k];
            if (r2 < 0 || r2 >= n_rows || c2 < 0 || c2 >= n_cols) continue;

            const std::int64_t cflat =
                static_cast<std::int64_t>(r2) * n_cols + c2;
            if (!network.is_channel(cflat))     continue;
            if (flow.receiver_of(cflat) != node) continue;

            const std::size_t idx = static_cast<std::size_t>(r2) * n_cols + c2;
            if (idx >= M.size() || M[idx] == 0)  continue;

            std::int32_t ord = -1;
            const std::int32_t ju = network.junction_upstream_of_flat(cflat);
            if (ju >= 0) ord = network.stream_order_of_junction(ju);

            tribs.push_back({static_cast<double>(A[idx]), ord});
        }

        if (tribs.size() < 2) continue;

        std::sort(tribs.begin(), tribs.end(),
                  [](const trib_t& a, const trib_t& b) { return a.area > b.area; });

        lsdtt_junction_area_ratio rec;
        rec.junction_id = j;
        const lsdtt_xy xy = cell_center_from_row_col(meta, nr, ncc);
        rec.x = xy.x;
        rec.y = xy.y;
        rec.area_main_cells = tribs[0].area;
        rec.area_trib_cells = tribs[1].area;
        rec.ratio = (tribs[0].area > 0.0)
                        ? tribs[1].area / tribs[0].area
                        : std::numeric_limits<double>::quiet_NaN();

        const std::size_t cidx = static_cast<std::size_t>(nr) * n_cols + ncc;
        rec.area_down_cells =
            (cidx < A.size()) ? static_cast<double>(A[cidx]) : 0.0;
        rec.order_main     = tribs[0].order;
        rec.order_trib     = tribs[1].order;
        rec.order_receiver = network.stream_order_of_junction(j);
        rec.n_tributaries  = static_cast<std::int32_t>(tribs.size());
        out.junctions.push_back(rec);
    }

    out.n_junctions = out.junctions.size();
    if (out.junctions.empty()) return out;

    // distribution of r and x = -ln(r)
    std::vector<double> ratios;
    std::vector<double> xs;
    ratios.reserve(out.junctions.size());
    xs.reserve(out.junctions.size());
    for (const auto& r : out.junctions)
    {
        if (std::isfinite(r.ratio) && r.ratio > 0.0)
        {
            ratios.push_back(r.ratio);
            xs.push_back(-std::log(r.ratio));
        }
    }
    if (ratios.empty()) return out;

    double sum = 0.0;
    for (double v : ratios) sum += v;
    out.mean_ratio = sum / static_cast<double>(ratios.size());

    std::vector<double> sorted_r = ratios;
    std::sort(sorted_r.begin(), sorted_r.end());
    out.median_ratio = sorted_r[sorted_r.size() / 2];

    double sx = 0.0;
    for (double v : xs) sx += v;
    const double mean_x = sx / static_cast<double>(xs.size());
    if (mean_x > 0.0) out.lambda_all = 1.0 / mean_x;

    // tail exponent: exponential MLE on x above its median
    std::vector<double> sorted_x = xs;
    std::sort(sorted_x.begin(), sorted_x.end());
    const double u = sorted_x[sorted_x.size() / 2];
    double st = 0.0;
    std::size_t nt = 0;
    for (double v : xs)
    {
        if (v >= u) { st += v - u; ++nt; }
    }
    if (nt > 0 && st > 0.0) out.lambda_tail = static_cast<double>(nt) / st;

    // Horton area ratio R_A: regress ln(mean downstream area) on receiver order
    std::map<int, std::pair<double, long long>> per_order;
    for (const auto& r : out.junctions)
    {
        if (r.order_receiver >= 1 && r.area_down_cells > 0.0)
        {
            auto& p = per_order[r.order_receiver];
            p.first  += r.area_down_cells;
            p.second += 1;
        }
    }
    if (per_order.size() >= 2)
    {
        double n = 0.0, sxo = 0.0, syo = 0.0, sxy = 0.0, sxx = 0.0;
        for (const auto& kv : per_order)
        {
            const double mean_area =
                kv.second.first / static_cast<double>(kv.second.second);
            if (mean_area <= 0.0) continue;
            const double o = static_cast<double>(kv.first);
            const double y = std::log(mean_area);
            n += 1.0; sxo += o; syo += y; sxy += o * y; sxx += o * o;
        }
        const double denom = n * sxx - sxo * sxo;
        if (n >= 2.0 && std::abs(denom) > 1e-12)
        {
            const double slope = (n * sxy - sxo * syo) / denom;
            out.r_a = std::exp(slope);
            if (std::isfinite(out.lambda_tail) && out.r_a > 0.0)
                out.c_equivalent = std::pow(out.r_a, out.lambda_tail);
        }
    }

    // -------------------------------------------------------------------------
    // Branch assignment: mark the main stem(s), then label each confluence by
    // the non-mainstem tributary subtree it belongs to (for branch-bootstrap).
    // -------------------------------------------------------------------------
    const std::int32_t n_junc_total = network.n_junctions();
    std::vector<char> is_mainstem(static_cast<std::size_t>(n_junc_total), 0);

    auto junction_area = [&](std::int32_t jj) -> double
    {
        const std::int64_t f = network.flat_of_junction(jj);
        const int rr = flow.row_from_flat_unchecked(f);
        const int cc = flow.col_from_flat_unchecked(f);
        const std::size_t i = static_cast<std::size_t>(rr) * n_cols + cc;
        return (i < A.size()) ? static_cast<double>(A[i]) : 0.0;
    };

    const std::int32_t n_out = network.n_outlet_junctions();
    for (std::int32_t oi = 0; oi < n_out; ++oi)
    {
        std::int32_t j = network.outlet_junction(oi);
        while (j >= 0)
        {
            is_mainstem[static_cast<std::size_t>(j)] = 1;
            const lsdtt_junction_index_slice donors = network.donor_junctions(j);
            std::int32_t best = -1;
            double best_area = -1.0;
            for (const std::int32_t* it = donors.begin(); it != donors.end(); ++it)
            {
                const double a = junction_area(*it);
                if (a > best_area) { best_area = a; best = *it; }
            }
            j = best;
        }
    }

    auto branch_root = [&](std::int32_t j) -> std::int32_t
    {
        if (j < 0 || is_mainstem[static_cast<std::size_t>(j)]) return -1;
        std::int32_t cur = j;
        while (true)
        {
            const std::int32_t r = network.receiver_of_junction(cur);
            if (r < 0 || is_mainstem[static_cast<std::size_t>(r)]) break;
            cur = r;
        }
        return cur;
    };

    for (auto& rec : out.junctions)
        rec.branch_id = branch_root(rec.junction_id);

    // -------------------------------------------------------------------------
    // Branch-bootstrap confidence intervals (main stem always retained)
    // -------------------------------------------------------------------------
    if (n_bootstrap > 0 && out.junctions.size() >= 4)
    {
        std::map<std::int32_t, std::vector<std::size_t>> by_branch;
        std::vector<std::size_t> mainstem_idx;
        for (std::size_t i = 0; i < out.junctions.size(); ++i)
        {
            const std::int32_t b = out.junctions[i].branch_id;
            if (b < 0) mainstem_idx.push_back(i);
            else       by_branch[b].push_back(i);
        }

        std::vector<std::int32_t> branch_ids;
        branch_ids.reserve(by_branch.size());
        for (const auto& kv : by_branch) branch_ids.push_back(kv.first);
        out.n_branches = static_cast<std::int32_t>(branch_ids.size());

        if (!branch_ids.empty())
        {
            std::mt19937_64 rng(random_seed);
            std::uniform_int_distribution<std::size_t> pick(0, branch_ids.size() - 1);

            std::vector<double> bs_median, bs_lambda, bs_ra, bs_c;
            bs_median.reserve(static_cast<std::size_t>(n_bootstrap));
            bs_lambda.reserve(static_cast<std::size_t>(n_bootstrap));
            bs_ra.reserve(static_cast<std::size_t>(n_bootstrap));
            bs_c.reserve(static_cast<std::size_t>(n_bootstrap));

            for (std::int32_t rep = 0; rep < n_bootstrap; ++rep)
            {
                std::vector<std::size_t> idx = mainstem_idx;
                for (std::size_t b = 0; b < branch_ids.size(); ++b)
                {
                    const std::vector<std::size_t>& v = by_branch[branch_ids[pick(rng)]];
                    idx.insert(idx.end(), v.begin(), v.end());
                }
                const lsdtt_area_ratio_summary s =
                    area_ratio_summary_of_subset(out.junctions, idx);
                bs_median.push_back(s.median_ratio);
                bs_lambda.push_back(s.lambda_tail);
                bs_ra.push_back(s.r_a);
                bs_c.push_back(s.c_equivalent);
            }

            out.n_bootstrap = n_bootstrap;
            out.median_ratio_ci_low  = finite_percentile(bs_median, 2.5);
            out.median_ratio_ci_high = finite_percentile(bs_median, 97.5);
            out.lambda_tail_ci_low   = finite_percentile(bs_lambda, 2.5);
            out.lambda_tail_ci_high  = finite_percentile(bs_lambda, 97.5);
            out.r_a_ci_low           = finite_percentile(bs_ra, 2.5);
            out.r_a_ci_high          = finite_percentile(bs_ra, 97.5);
            out.c_equivalent_ci_low  = finite_percentile(bs_c, 2.5);
            out.c_equivalent_ci_high = finite_percentile(bs_c, 97.5);
        }
    }

    // -------------------------------------------------------------------------
    // Area-decade collapse: summary stats per log10 decade of downstream area.
    // -------------------------------------------------------------------------
    {
        std::map<int, std::vector<std::size_t>> by_decade;
        for (std::size_t i = 0; i < out.junctions.size(); ++i)
        {
            const double a = out.junctions[i].area_down_cells;
            if (a > 0.0)
                by_decade[static_cast<int>(std::floor(std::log10(a)))].push_back(i);
        }
        for (const auto& kv : by_decade)
        {
            const lsdtt_area_ratio_summary s =
                area_ratio_summary_of_subset(out.junctions, kv.second);
            lsdtt_area_ratio_decade d;
            d.area_low     = std::pow(10.0, static_cast<double>(kv.first));
            d.area_high    = std::pow(10.0, static_cast<double>(kv.first + 1));
            d.n            = kv.second.size();
            d.median_ratio = s.median_ratio;
            d.lambda_tail  = s.lambda_tail;
            out.decades.push_back(d);
        }
    }

    return out;
}

// -----------------------------------------------------------------------------
void write_junction_area_ratio_data(
    const lsdtt_junction_area_ratio_result& result,
    const std::string&                      out_path
)
{
    lsdtt_data_loader loader;

    std::vector<std::string> headers =
    {
        "junction_id", "x", "y",
        "area_main_cells", "area_trib_cells", "ratio", "area_down_cells",
        "order_main", "order_trib", "order_receiver", "n_tributaries",
        "branch_id"
    };

    std::vector<std::vector<std::string>> rows;
    rows.reserve(result.junctions.size());
    for (const auto& r : result.junctions)
    {
        rows.push_back({
            std::to_string(r.junction_id),
            precise_string(r.x),
            precise_string(r.y),
            precise_string(r.area_main_cells),
            precise_string(r.area_trib_cells),
            precise_string(r.ratio),
            precise_string(r.area_down_cells),
            std::to_string(r.order_main),
            std::to_string(r.order_trib),
            std::to_string(r.order_receiver),
            std::to_string(r.n_tributaries),
            std::to_string(r.branch_id)
        });
    }

    loader.write_csv(out_path, headers, rows);
}

// -----------------------------------------------------------------------------
void write_junction_area_ratio_summary(
    const lsdtt_junction_area_ratio_result& result,
    const std::string&                      out_path
)
{
    lsdtt_data_loader loader;

    std::vector<std::string> headers =
    {
        "n_junctions", "mean_ratio", "median_ratio",
        "lambda_all", "lambda_tail", "r_a", "c_equivalent",
        "n_bootstrap", "n_branches",
        "median_ratio_ci_low", "median_ratio_ci_high",
        "lambda_tail_ci_low", "lambda_tail_ci_high",
        "r_a_ci_low", "r_a_ci_high",
        "c_equivalent_ci_low", "c_equivalent_ci_high"
    };

    std::vector<std::vector<std::string>> rows =
    {{
        std::to_string(result.n_junctions),
        precise_string(result.mean_ratio),
        precise_string(result.median_ratio),
        precise_string(result.lambda_all),
        precise_string(result.lambda_tail),
        precise_string(result.r_a),
        precise_string(result.c_equivalent),
        std::to_string(result.n_bootstrap),
        std::to_string(result.n_branches),
        precise_string(result.median_ratio_ci_low),
        precise_string(result.median_ratio_ci_high),
        precise_string(result.lambda_tail_ci_low),
        precise_string(result.lambda_tail_ci_high),
        precise_string(result.r_a_ci_low),
        precise_string(result.r_a_ci_high),
        precise_string(result.c_equivalent_ci_low),
        precise_string(result.c_equivalent_ci_high)
    }};

    loader.write_csv(out_path, headers, rows);
}

// -----------------------------------------------------------------------------
void write_junction_area_ratio_decades(
    const lsdtt_junction_area_ratio_result& result,
    const std::string&                      out_path
)
{
    lsdtt_data_loader loader;

    std::vector<std::string> headers =
    {
        "area_low_cells", "area_high_cells", "n", "median_ratio", "lambda_tail"
    };

    std::vector<std::vector<std::string>> rows;
    rows.reserve(result.decades.size());
    for (const auto& d : result.decades)
    {
        rows.push_back({
            precise_string(d.area_low),
            precise_string(d.area_high),
            std::to_string(d.n),
            precise_string(d.median_ratio),
            precise_string(d.lambda_tail)
        });
    }

    loader.write_csv(out_path, headers, rows);
}


// =============================================================================
// Drainage-area exceedance scaling
// =============================================================================

namespace
{

// -----------------------------------------------------------------------------
// truncated_pareto_beta
//
// MLE of the exceedance exponent for a sample drawn from a power law that is
// truncated at BOTH ends, on [a_lo, a_hi] (Aban, Meerschaert & Panorska 2006,
// JASA 101:270). This is not a refinement -- using the untruncated estimator
// here is a bias of the same size as the effect being measured, and it was a
// real defect in this function until 2026-08-15 (see the note in
// compute_area_scaling).
//
// For density p(x) ~ x^-(1+b) restricted to [L, U], the log-likelihood
// derivative per observation is
//
//     1/b  -  ln(U/L) / (exp(b ln(U/L)) - 1)  =  mean( ln(x_i / L) )
//
// The second term is the correction the untruncated MLE omits: it is exactly
// the mass the fit is not allowed to see above U. It is written with expm1 so
// that the b ln(U/L) -> 0 limit (where the term tends to 1/b and cancels the
// first) does not lose precision. The left side decreases monotonically in b --
// its derivative is minus the Fisher information, which is a variance and so
// positive -- so bisection is safe and needs no starting guess.
//
// Returns false when no positive root exists, which means mean(ln(x/L)) is at
// or above ln(U/L)/2: the sample is not decreasing over the window and there is
// no positive exponent to report.
// -----------------------------------------------------------------------------
bool truncated_pareto_beta(double mean_log_ratio, double log_range,
                           double& beta, double& beta_stderr, double n_obs)
{
    if (!(log_range > 0.0) || !(mean_log_ratio > 0.0) || !(n_obs > 0.0))
        return false;

    auto score = [&](double b)
    {
        return 1.0 / b - log_range / std::expm1(b * log_range) - mean_log_ratio;
    };

    // score() falls monotonically from ln(U/L)/2 - mean at b -> 0+ to -mean as
    // b -> inf, so a positive root exists only if the b -> 0 limit is positive.
    if (!(0.5 * log_range - mean_log_ratio > 0.0)) return false;

    double lo = 1e-6, hi = 1.0;
    while (score(hi) > 0.0 && hi < 1e4) hi *= 2.0;
    if (score(hi) > 0.0) return false;

    for (int it = 0; it < 200; ++it)
    {
        const double mid = 0.5 * (lo + hi);
        if (score(mid) > 0.0) lo = mid; else hi = mid;
    }
    beta = 0.5 * (lo + hi);

    // Asymptotic standard error from the Fisher information of the truncated
    // law, which INFLATES as the window narrows -- unlike beta/sqrt(n), which
    // would understate the uncertainty exactly where it is largest.
    const double e   = std::expm1(beta * log_range);
    const double fi  = 1.0 / (beta * beta)
                     - (log_range * log_range) * (e + 1.0) / (e * e);
    beta_stderr = (fi > 0.0) ? 1.0 / std::sqrt(n_obs * fi)
                             : std::numeric_limits<double>::quiet_NaN();
    return true;
}

} // namespace

lsdtt_area_scaling_result compute_area_scaling(
    const std::vector<double>&       areas,
    const std::vector<std::uint8_t>& mask,
    double                           min_area,
    double                           upper_exclude_decades,
    double                           min_fit_decades)
{
    lsdtt_area_scaling_result r;

    if (areas.size() != mask.size())
    {
        throw std::invalid_argument(
            "compute_area_scaling: areas and mask must be the same length");
    }

    // Collect valid, positive areas above any caller-imposed floor.
    std::vector<double> a;
    a.reserve(areas.size());
    for (std::size_t i = 0; i < areas.size(); ++i)
    {
        if (mask[i] == 0) continue;
        const double v = areas[i];
        if (!std::isfinite(v) || v <= 0.0) continue;
        if (min_area > 0.0 && v < min_area) continue;
        a.push_back(v);
    }

    r.n_total = a.size();
    if (a.size() < 20) return r;      // nothing meaningful to fit

    std::sort(a.begin(), a.end());
    r.a_max = a.back();

    // Exceedance curve over DISTINCT areas. P(A >= a_k) = (n - first_index)/n,
    // using the first occurrence so ties share one exceedance value.
    const double n_d = static_cast<double>(a.size());
    std::vector<double> ua, up;
    ua.reserve(a.size());
    up.reserve(a.size());
    for (std::size_t i = 0; i < a.size(); )
    {
        const double v = a[i];
        std::size_t j = i;
        while (j < a.size() && a[j] == v) ++j;
        ua.push_back(v);
        up.push_back(static_cast<double>(a.size() - i) / n_d);
        i = j;
    }
    r.a = ua;
    r.p_exceed = up;

    // ---- exclude the finite-size rollover at the TOP first -------------------
    // Everything within upper_exclude_decades of the largest basin is discarded
    // before a_min is chosen. Without this the fit lands on the rollover, whose
    // slope is pinned near 1 by the endpoints and has nothing to do with the
    // network. The full curve is still returned in r.a / r.p_exceed, and
    // in_fitted_range in the curve CSV marks what was actually used.
    std::size_t hi = ua.size();          // one past the last usable index
    if (upper_exclude_decades > 0.0)
    {
        const double a_cut = r.a_max / std::pow(10.0, upper_exclude_decades);
        while (hi > 0 && ua[hi - 1] > a_cut) --hi;
    }
    if (hi < 12) return r;               // nothing left to fit

    // ---- cutoff selection ---------------------------------------------------
    // Try each distinct area as a candidate a_min, fit the tail above it, and
    // keep the cutoff whose fitted law is closest to the empirical tail in KS
    // distance (Clauset et al. 2009). Candidates that leave too little data, or
    // too little dynamic range, cannot be judged and are skipped.
    double best_ks = std::numeric_limits<double>::infinity();
    std::size_t best_k = 0;
    bool found = false;

    for (std::size_t k = 0; k + 10 < hi; ++k)
    {
        const double amin = ua[k];
        if (!(amin > 0.0)) continue;
        // Enforce the minimum fitted range HERE, in the candidate loop, so a
        // short-and-tidy segment is never even a candidate. Without this the
        // search reliably prefers them.
        if (std::log10(ua[hi - 1] / amin) < min_fit_decades) break;

        std::vector<double> lx, ly;
        lx.reserve(hi - k);
        ly.reserve(hi - k);
        for (std::size_t i = k; i < hi; ++i)
        {
            lx.push_back(std::log10(ua[i]));
            ly.push_back(std::log10(up[i]));
        }

        // OLS here is used only to give the KS comparison a reference line;
        // the reported exponent is the MLE, computed once at the chosen cutoff.
        const lsdtt_linear_regression_result fit_ols = compute_linear_regression(lx, ly);
        if (fit_ols.n_points < 3 || !fit_ols.has_finite_slope) continue;
        const double slope = fit_ols.slope;

        // KS distance between empirical and fitted exceedance on the tail,
        // both normalised to 1 at a_min so they are comparable as distributions.
        const double p_at_min = up[k];
        double ks = 0.0;
        for (std::size_t i = k; i < hi; ++i)
        {
            const double emp = up[i] / p_at_min;
            const double fit = std::pow(ua[i] / amin, slope);   // slope is negative
            ks = std::max(ks, std::abs(emp - fit));
        }

        if (ks < best_ks)
        {
            best_ks = ks;
            best_k  = k;
            found   = true;
        }
    }

    if (!found) return r;

    // ---- final fit at the chosen cutoff -------------------------------------
    std::vector<double> lx, ly;
    for (std::size_t i = best_k; i < hi; ++i)
    {
        lx.push_back(std::log10(ua[i]));
        ly.push_back(std::log10(up[i]));
    }

    const lsdtt_linear_regression_result fit_ols = compute_linear_regression(lx, ly);
    if (fit_ols.n_points < 3 || !fit_ols.has_finite_slope) return r;
    const double slope = fit_ols.slope;
    const double r2    = fit_ols.r_squared;

    // r_squared is retained as a SHAPE diagnostic of the exceedance curve --
    // low r^2 means the curve is not straight in log-log over the fitted range,
    // which is worth knowing -- but the exponent itself comes from the MLE.
    r.r_squared    = r2;
    r.beta_ols     = -slope;

    const double a_lo = ua[best_k];
    const double a_hi = ua[hi - 1];

    // ---- the exponent: MLE for a DOUBLY TRUNCATED power law ------------------
    // The sample fitted here lives on [a_lo, a_hi] and nowhere else: a_hi is the
    // top of the fitting window, not the largest basin, because the finite-size
    // rollover was discarded above. The estimator has to match that sampling
    // design.
    //
    // It did not, until 2026-08-15, and that was THE cause of the gap to the
    // published beta ~ 0.45. The untruncated Clauset MLE beta = n/sum(ln(x/L))
    // is consistent only for a sample on [L, inf); on a window it is biased
    // HIGH, because the very terms with the largest ln(x/L) are the ones the
    // upper exclusion threw away. Measured on the 1000x1000 sweep the bias was
    // the whole discrepancy: holding a_min fixed on one OCN and moving the
    // upper cut from 0 to 2 decades swung the untruncated estimate 0.50 -> 1.89
    // while the truncated one stayed at 0.43-0.45, and the untruncated value was
    // predicted to within ~1% on every case by applying this correction in
    // reverse. See docs/developer_notes/testing_and_benchmarking.md 8b.1c.
    double sum_log = 0.0;
    std::size_t n_mle = 0;
    for (double v : a)
    {
        if (v < a_lo || v > a_hi) continue;
        sum_log += std::log(v / a_lo);
        ++n_mle;
    }

    if (n_mle < 20 || !(sum_log > 0.0)) return r;

    const double n_obs = static_cast<double>(n_mle);
    if (!truncated_pareto_beta(sum_log / n_obs, std::log(a_hi / a_lo),
                               r.beta, r.beta_stderr, n_obs))
    {
        r.beta        = std::numeric_limits<double>::quiet_NaN();
        r.beta_stderr = std::numeric_limits<double>::quiet_NaN();
        return r;
    }
    r.a_min       = ua[best_k];
    r.ks_distance = best_ks;

    // a_max is now the top of the FITTED range, not the largest basin, so that
    // n_decades describes what was fitted rather than what was available.
    const double a_max_all = r.a_max;
    r.a_max     = ua[hi - 1];
    r.n_decades = std::log10(r.a_max / r.a_min);

    std::size_t n_used = 0;
    for (double v : a) if (v >= r.a_min && v <= r.a_max) ++n_used;
    r.n_used = n_used;
    (void)a_max_all;

    return r;
}

void write_area_scaling_summary(
    const lsdtt_area_scaling_result& result,
    const std::string&               out_path
)
{
    lsdtt_data_loader loader;

    std::vector<std::string> headers =
    {
        "beta", "beta_stderr", "beta_ols", "r_squared",
        "a_min", "a_max", "n_decades",
        "n_used", "n_total", "ks_distance"
    };

    std::vector<std::vector<std::string>> rows = {{
        precise_string(result.beta),
        precise_string(result.beta_stderr),
        precise_string(result.beta_ols),
        precise_string(result.r_squared),
        precise_string(result.a_min),
        precise_string(result.a_max),
        precise_string(result.n_decades),
        std::to_string(result.n_used),
        std::to_string(result.n_total),
        precise_string(result.ks_distance)
    }};

    loader.write_csv(out_path, headers, rows);
}

void write_area_scaling_curve(
    const lsdtt_area_scaling_result& result,
    const std::string&               out_path
)
{
    lsdtt_data_loader loader;

    std::vector<std::string> headers = { "area", "p_exceed", "in_fitted_range" };

    std::vector<std::vector<std::string>> rows;
    rows.reserve(result.a.size());
    for (std::size_t i = 0; i < result.a.size(); ++i)
    {
        const bool in_fit =
            std::isfinite(result.a_min) && std::isfinite(result.a_max) &&
            result.a[i] >= result.a_min && result.a[i] <= result.a_max;
        rows.push_back({
            precise_string(result.a[i]),
            precise_string(result.p_exceed[i]),
            in_fit ? "1" : "0"
        });
    }

    loader.write_csv(out_path, headers, rows);
}

} // namespace lsdtt
