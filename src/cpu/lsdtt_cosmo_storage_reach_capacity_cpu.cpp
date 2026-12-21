// lsdtt_cosmo_storage_reach_capacity_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header.

#include "lsdtt_cosmo_storage_reach_capacity_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace lsdtt
{
namespace cosmo_storage
{

ReachCapacityModel::ReachCapacityModel(
    const StorageNetwork& net,
    const NetworkSources& sources,
    const std::vector<double>& drainage_area_m2,
    const std::vector<double>& flow_length_m,
    const std::vector<std::array<PathwayProduction, kNuclides>>& link_production,
    const ReachCapacityParams& params)
    : params_(params), weight_to_grams_(sources.weight_to_grams),
      forcing_(params.seed ^ 0xf100d5ull, params.basin_wide_floods)
{
    if (!(params.max_storage_thickness_m > 0.0) || !(params.fill_density_kg_m3 > 0.0)
        || !(params.flood_anchor_return_period_1_yr > 1.0)
        || !(params.flood_anchor_return_period_2_yr > params.flood_anchor_return_period_1_yr)
        || !(params.flood_anchor_load_years_2 > params.flood_anchor_load_years_1)
        || params.flood_anchor_load_years_1 < 0.0
        || !(params.controller_window_yr > 0.0)
        || params.withhold_fraction <= 0.0 || params.withhold_fraction > 1.0
        || params.target_fill_fraction < 0.0 || params.target_fill_fraction > 1.0
        || !(params.width_coefficient > 0.0) || !(params.valley_to_channel_width_ratio > 0.0))
        throw std::invalid_argument("ReachCapacityModel: parameter out of range");
    {
        const double y1 = gumbel_reduced_variate(params.flood_anchor_return_period_1_yr);
        const double y2 = gumbel_reduced_variate(params.flood_anchor_return_period_2_yr);
        flood_b_ = (params.flood_anchor_load_years_2 - params.flood_anchor_load_years_1) / (y2 - y1);
        flood_a_ = params.flood_anchor_load_years_1 - flood_b_ * y1;

    }
    if (static_cast<std::int64_t>(drainage_area_m2.size()) != net.n_pixels()
        || static_cast<std::int64_t>(flow_length_m.size()) != net.n_pixels())
        throw std::invalid_argument("ReachCapacityModel: per-pixel inputs differ in size");

    links_ = net.links();
    const std::int32_t max_link = links_.empty() ? -1 : links_.back();
    floor_area_.assign(static_cast<std::size_t>(max_link + 1), 0.0);
    stacks_.resize(static_cast<std::size_t>(max_link + 1));
    rng_.resize(static_cast<std::size_t>(max_link + 1));
    debt_g_.assign(static_cast<std::size_t>(max_link + 1), 0.0);
    mean_load_g_.assign(static_cast<std::size_t>(max_link + 1), 0.0);
    for (std::int32_t l : links_)
    {
        double a = 0.0;
        for (std::int64_t k : net.link_pixels(l))
            a += params.valley_to_channel_width_ratio * channel_width_m(drainage_area_m2[k])
                 * flow_length_m[k];
        floor_area_[l] = a;
        mean_load_g_[l] = net.instantaneous()[net.link_pixels(l).back()].bulk;
        const auto& prod = link_production.size() == 1 ? link_production[0]
                                                       : link_production.at(static_cast<std::size_t>(l));
        stacks_[l] = std::make_unique<StratigraphicStack>(prod, 2, 0.0);
        std::seed_seq seq{static_cast<std::uint32_t>(params.seed),
                          static_cast<std::uint32_t>(params.seed >> 32),
                          static_cast<std::uint32_t>(l), 0x5eedu};
        rng_[l].seed(seq);
        total_capacity_g_ += capacity_g(l);
    }
}

double ReachCapacityModel::channel_width_m(double area_m2) const
{
    return params_.width_coefficient * std::pow(std::max(area_m2, 0.0), params_.width_exponent);
}

double ReachCapacityModel::gumbel_reduced_variate(double T)
{
    return -std::log(-std::log1p(-1.0 / T));
}

double ReachCapacityModel::flood_load_years(double y) const
{
    return std::max(0.0, flood_a_ + flood_b_ * y);
}

double ReachCapacityModel::capacity_g(std::int32_t link) const
{
    return floor_area_[link] * 1.0e4 * g_cm2_from_m(params_.max_storage_thickness_m);
}

double ReachCapacityModel::stored_g(std::int32_t link) const
{
    return floor_area_[link] * 1.0e4 * stacks_[link]->total_thickness();
}

double ReachCapacityModel::total_stored_g() const
{
    double s = 0.0;
    for (std::int32_t l : links_) s += stored_g(l);
    return s;
}

double ReachCapacityModel::target_fill_fraction(double t) const
{
    double f = params_.target_fill_fraction;
    if (relaxed_start_ >= 0.0 && t > relaxed_start_)
        f += params_.target_fill_drift_per_kyr * (t - relaxed_start_) / 1000.0;
    return std::clamp(f, 0.0, 1.0);
}

double GumbelFloodForcing::uniform(std::int64_t year, std::int64_t key) const
{
    // splitmix64 over (seed, year, key): a counter-based generator.
    auto mix = [](std::uint64_t z) {
        z += 0x9e3779b97f4a7c15ull;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
        return z ^ (z >> 31);
    };
    std::uint64_t h = mix(seed_ ^ 0x6a09e667f3bcc909ull);
    h = mix(h ^ static_cast<std::uint64_t>(year));
    h = mix(h ^ static_cast<std::uint64_t>(key));
    return (static_cast<double>(h >> 11) + 0.5) * 0x1.0p-53;
}

void ReachCapacityModel::begin_year(double t)
{
    year_ = std::llround(t);
    if (params_.basin_wide_floods)
    {
        basin_y_ = forcing_.variate(year_, -1);
        if (flood_load_years(basin_y_) > 0.0) ++totals_.n_flood_years;
    }
    else
        basin_y_ = std::numeric_limits<double>::quiet_NaN();
}

void ReachCapacityModel::exchange(std::int32_t link, Flux& f, double t)
{
    StratigraphicStack& stack = *stacks_[link];
    std::mt19937_64& rng = rng_[link];
    std::uniform_real_distribution<double> u(0.0, 1.0);
    const double area_cm2 = floor_area_[link] * 1.0e4;
    if (!(area_cm2 > 0.0)) return;

    // 1. Repay borrowed supply by withholding part of the outflow.
    if (debt_g_[link] > 0.0 && f.bulk > 0.0)
    {
        const double w = std::min(debt_g_[link], params_.withhold_fraction * f.bulk);
        f.scale(1.0 - w / f.bulk);
        debt_g_[link] -= w;
        totals_.withheld_g += w;
    }

    // 2. This year's flood at this link.
    const double y = params_.basin_wide_floods ? basin_y_ : forcing_.variate(year_, link);
    if (flood_log_) flood_log_->push_back(y);
    const double hmax = g_cm2_from_m(params_.max_storage_thickness_m);
    // Package thickness (g cm^-2) from years of mean load, capped.
    const double h = std::min(flood_load_years(y) * mean_load_g_[link] / area_cm2, hmax);
    if (!(h > 0.0)) return;

    // 3. Removal from the top of the stack, most recent first.
    bool erode = true, deposit = true;
    if (params_.flood_erodes_or_deposits)
    {
        erode = u(rng) < erosion_share();
        deposit = !erode;
    }
    const double cut = erode ? std::min((params_.flood_erodes_or_deposits ? 1.0 : removal_multiplier_) * h,
                                        stack.total_thickness())
                             : 0.0;
    if (cut > 0.0)
    {
        const Released r = stack.remove_top(t, cut);
        const double bulk = r.thickness * area_cm2;
        f.bulk += bulk;
        f.stored += bulk;
        f.weight += r.mass[0] * area_cm2 / weight_to_grams_;
        for (int n = 0; n < kNuclides; ++n) f.atoms[n] += r.atoms[0][n] * area_cm2 / weight_to_grams_;
        for (const auto& piece : r.residence) residence_.emplace_back(piece.first * area_cm2, piece.second);
        totals_.released_g += bulk;
        ++totals_.n_removals;
    }

    // 4. Deposition, from the outflow plus any extra event supply.
    const double d = deposit ? std::min(h, hmax - stack.total_thickness()) : 0.0;
    if (d > 0.0 && f.bulk > 0.0 && f.weight > 0.0)
    {
        const double M = d * area_cm2;
        const double q = std::clamp(f.weight * weight_to_grams_ / f.bulk, 0.0, 1.0);
        std::array<double, kNuclides> conc{};
        for (int n = 0; n < kNuclides; ++n) conc[n] = f.atoms[n] / f.weight;
        const double take = std::min(M, f.bulk);
        f.scale(1.0 - take / f.bulk);
        if (M > take)
        {
            debt_g_[link] += M - take;
            totals_.borrowed_g += M - take;
        }
        stack.deposit(t, d, {q, 1.0 - q}, {conc, {0.0, 0.0, 0.0}});
        totals_.deposited_g += M;
        ++totals_.n_deposits;
    }
}

void ReachCapacityModel::end_year(double t)
{
    if (t - window_start_ < params_.controller_window_yr) return;
    window_start_ = t;
    if (!(total_capacity_g_ > 0.0)) return;
    const double F = total_stored_g() / total_capacity_g_;
    const double target = target_fill_fraction(t);
    const double e = std::clamp((F - target) / std::max(target, 0.05), -1.0, 1.0);
    removal_multiplier_ = std::clamp(removal_multiplier_ * std::exp(e), 1.0e-3, 1.0e3);
    erode_logit_ = std::clamp(erode_logit_ + e, -10.0, 10.0);
}

}  // namespace cosmo_storage
}  // namespace lsdtt
