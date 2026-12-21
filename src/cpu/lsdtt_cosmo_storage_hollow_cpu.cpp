// lsdtt_cosmo_storage_hollow_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header.

#include "lsdtt_cosmo_storage_hollow_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "../core/lsdtt_flow_base.hpp"
#include "lsdtt_cosmo_storage_network_cpu.hpp"
#include "lsdtt_raster_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

namespace
{

bool positive_finite(double v) { return std::isfinite(v) && v > 0.0; }

}  // namespace

HollowSet place_hollows(const lsdtt_flow_base& flow,
                        const StorageNetwork& net,
                        const lsdtt_raster_cpu* gradient,
                        const HollowPlacementParams& p)
{
    if (!flow.has_s_vector())
        throw std::invalid_argument("place_hollows: the flow needs its s_vector");
    const lsdtt_raster_meta& m = flow.meta();
    const bool geometric = p.geometry == HollowGeometry::geometric;
    if (geometric)
    {
        if (gradient == nullptr)
            throw std::invalid_argument("place_hollows: geometric hollows need a gradient raster");
        if (gradient->get_meta().n_rows != m.n_rows || gradient->get_meta().n_cols != m.n_cols)
            throw std::invalid_argument("place_hollows: the gradient raster is not on the flow grid");
        if (!(std::isfinite(p.critical_gradient) && p.critical_gradient >= 0.0))
            throw std::invalid_argument("place_hollows: critical_gradient must be >= 0");
    }
    else if (!positive_finite(p.capacity_m3))
        throw std::invalid_argument("place_hollows: capacity_m3 must be positive");
    if (!positive_finite(p.colluvium_depth_m))
        throw std::invalid_argument("place_hollows: colluvium_depth_m must be positive");

    const double cell_area = m.cell_size * m.pixel_height();
    const std::int64_t n = static_cast<std::int64_t>(m.n_rows) * m.n_cols;

    // First-order links: no link drains into them.
    std::int32_t max_link = -1;
    for (std::int32_t l : net.links()) max_link = std::max(max_link, l);
    std::vector<std::uint8_t> fed(static_cast<std::size_t>(max_link + 1), 0);
    for (std::int32_t l : net.links())
        if (net.link_receiver(l) >= 0) fed[net.link_receiver(l)] = 1;

    HollowSet out;
    std::vector<std::uint8_t> in_patch;
    if (geometric) in_patch.assign(static_cast<std::size_t>(n), 0);
    const float* g = geometric ? gradient->get_data_array().data() : nullptr;
    const std::uint8_t* gm = geometric ? gradient->get_mask_array().data() : nullptr;

    for (std::int32_t l : net.links())
    {
        if (fed[l]) continue;
        ++out.n_first_order_heads;
        Hollow h;
        h.link = l;
        h.head = net.link_pixels(l).front();
        const lsdtt_flat_index_slice up = flow.upslope_nodes(h.head);
        h.n_upslope = static_cast<std::int64_t>(up.size());
        if (geometric)
        {
            // The slice is a preorder DFS: every pixel comes after its receiver.
            for (std::size_t i = 1; i < up.size(); ++i)
            {
                const std::int64_t k = up[i];
                const std::int64_t r = flow.receiver_of_unchecked(k);
                const bool joined = r == h.head || in_patch[r] != 0;
                if (joined && gm[k] != 0 && std::isfinite(g[k]) && g[k] > p.critical_gradient)
                {
                    in_patch[k] = 1;
                    h.patch.push_back(k);
                }
            }
            if (h.patch.empty()) { ++out.n_heads_without_hollow; continue; }
            h.area_m2 = static_cast<double>(h.patch.size()) * cell_area;
            h.capacity_m3 = h.area_m2 * p.colluvium_depth_m;
        }
        else
        {
            h.capacity_m3 = p.capacity_m3;
            h.area_m2 = p.capacity_m3 / p.colluvium_depth_m;
        }
        out.hollows.push_back(std::move(h));
    }
    return out;
}

std::vector<std::int32_t> hollow_patch_index(const HollowSet& set, std::int64_t n_pixels)
{
    std::vector<std::int32_t> idx(static_cast<std::size_t>(n_pixels), -1);
    for (std::size_t i = 0; i < set.hollows.size(); ++i)
        for (std::int64_t k : set.hollows[i].patch) idx[k] = static_cast<std::int32_t>(i);
    return idx;
}

HollowModel::HollowModel(const StorageNetwork& net,
                         const NetworkSources& sources,
                         const HollowSet& set,
                         const std::vector<std::array<PathwayProduction, kNuclides>>& production,
                         const HollowStoreParams& params)
    : params_(params), forcing_(params.seed, params.basin_wide_storms), weight_to_grams_(sources.weight_to_grams)
{
    if (!(std::isfinite(params.trigger_return_period_yr) && params.trigger_return_period_yr >= 1.0)
        || !(std::isfinite(params.mean_recurrence_yr) && params.mean_recurrence_yr >= 0.0)
        || (params.mean_recurrence_yr > 0.0 && params.mean_recurrence_yr < params.trigger_return_period_yr))
        throw std::invalid_argument("HollowModel: need trigger_return_period_yr >= 1 and mean_recurrence_yr "
                                    "0 (no failures) or >= trigger_return_period_yr");
    storm_variate_ = ReachCapacityModel::gumbel_reduced_variate(params.trigger_return_period_yr);
    fail_probability_ = params.mean_recurrence_yr > 0.0
                            ? params.trigger_return_period_yr / params.mean_recurrence_yr : 0.0;
    if (production.size() != set.hollows.size())
        throw std::invalid_argument("HollowModel: one production entry per hollow");
    if (!positive_finite(params.fill_density_kg_m3) || params.packet_interval_yr < 1)
        throw std::invalid_argument("HollowModel: fill_density_kg_m3 must be positive and packet_interval_yr >= 1");
    if (!positive_finite(weight_to_grams_))
        throw std::invalid_argument("HollowModel: the sources carry no weight_to_grams");
    std::int32_t max_link = -1;
    for (std::int32_t l : net.links()) max_link = std::max(max_link, l);
    hollow_of_link_.assign(static_cast<std::size_t>(max_link + 1), -1);
    hollows_.resize(set.hollows.size());
    for (std::size_t i = 0; i < set.hollows.size(); ++i)
    {
        const Hollow& h = set.hollows[i];
        if (h.link < 0 || h.link > max_link || !net.is_first_order(h.link) || net.link_pixels(h.link).front() != h.head
            || hollow_of_link_[h.link] >= 0)
            throw std::invalid_argument("HollowModel: a hollow is not at the head of a first-order link");
        if (!positive_finite(h.capacity_m3) || !positive_finite(h.area_m2))
            throw std::invalid_argument("HollowModel: a hollow has no capacity or area");
        hollow_of_link_[h.link] = static_cast<std::int32_t>(i);
        State& s = hollows_[i];
        s.head = h.head;
        s.link = h.link;
        s.area_cm2 = h.area_m2 * 1.0e4;
        s.capacity_g = h.capacity_m3 * params.fill_density_kg_m3 * 1.0e3;
        s.stack = std::make_unique<StratigraphicStack>(production[i], 2);
    }
}

double HollowModel::stored_g(std::size_t i) const
{
    const State& h = hollows_[i];
    return h.stack->total_thickness() * h.area_cm2 + h.pending.bulk;
}

double HollowModel::total_stored_g() const
{
    double s = 0.0;
    for (std::size_t i = 0; i < hollows_.size(); ++i) s += stored_g(i);
    return s;
}

double HollowModel::total_capacity_g() const
{
    double s = 0.0;
    for (const State& h : hollows_) s += h.capacity_g;
    return s;
}

double HollowModel::atoms(std::size_t i, int n) const
{
    const State& h = hollows_[i];
    return h.stack->atoms(0, n) * h.area_cm2 / weight_to_grams_ + h.pending.atoms[n];
}

void HollowModel::lay_packet(State& h, double t)
{
    h.packet_years = 0;
    if (!(h.pending.bulk > 0.0 && h.pending.weight > 0.0)) { h.pending = Flux{}; return; }
    const double q = std::clamp(h.pending.weight * weight_to_grams_ / h.pending.bulk, 0.0, 1.0);
    std::array<double, kNuclides> conc{};
    for (int n = 0; n < kNuclides; ++n) conc[n] = h.pending.atoms[n] / h.pending.weight;
    h.stack->deposit(t, h.pending.bulk / h.area_cm2, {q, 1.0 - q}, {conc, {0.0, 0.0, 0.0}});
    h.pending = Flux{};
    ++totals_.n_deposits;
}

bool HollowModel::fails(std::size_t i, std::int64_t year) const
{
    if (fail_probability_ <= 0.0) return false;
    const State& h = hollows_[i];
    if (!storm(params_.basin_wide_storms ? -1 : h.link, year)) return false;
    return forcing_.uniform(year, -2 - h.head) < fail_probability_;
}

void HollowModel::exchange_head(std::int32_t link, Flux& head_lateral, double t)
{
    const std::int32_t i = hollow_of_link(link);
    if (i < 0) return;
    State& h = hollows_[static_cast<std::size_t>(i)];
    const std::int64_t year = std::llround(t);
    // A failure empties the hollow first; the wedge joins what passes on
    // AFTER this year's trapping, which acts on the upslope supply only.
    Flux released;
    bool failed = false;
    if (fails(static_cast<std::size_t>(i), year))
    {
        released = evacuate(static_cast<std::size_t>(i), t);
        failed = true;
        if (failure_log_) failure_log_->push_back({year, i, released.bulk});
    }
    const double Q = head_lateral.bulk;
    totals_.supplied_g += Q;
    if (Q > 0.0)
    {
        const double V = stored_g(static_cast<std::size_t>(i));
        const double take = std::clamp(std::min(Q * (1.0 - V / h.capacity_g), h.capacity_g - V), 0.0, Q);
        if (take > 0.0)
        {
            const double phi = take / Q;
            Flux trapped = head_lateral;
            trapped.scale(phi);
            head_lateral.scale(1.0 - phi);
            h.pending += trapped;
            totals_.trapped_g += trapped.bulk;
        }
    }
    if (failed)
    {
        if (sink_) sink_->receive_failure(link, h.head, released, t);
        else head_lateral += released;
    }
    if (++h.packet_years >= params_.packet_interval_yr) lay_packet(h, t);
}

Flux HollowModel::evacuate(std::size_t i, double t)
{
    State& h = hollows_[i];
    Flux out = h.pending;
    h.pending = Flux{};
    h.packet_years = 0;
    const Released r = h.stack->remove_top(t, h.stack->total_thickness());
    const double bulk = r.thickness * h.area_cm2;
    out.bulk += bulk;
    out.weight += r.mass[0] * h.area_cm2 / weight_to_grams_;
    for (int n = 0; n < kNuclides; ++n) out.atoms[n] += r.atoms[0][n] * h.area_cm2 / weight_to_grams_;
    out.stored = out.bulk;
    totals_.released_g += out.bulk;
    ++totals_.n_failures;
    return out;
}

}  // namespace cosmo_storage
}  // namespace lsdtt
