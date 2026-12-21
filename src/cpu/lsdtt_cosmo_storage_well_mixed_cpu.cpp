// lsdtt_cosmo_storage_well_mixed_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header.

#include "lsdtt_cosmo_storage_well_mixed_cpu.hpp"

#include <cmath>
#include <stdexcept>

#include "lsdtt_cosmo_storage_active_layer_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

WellMixedModel::WellMixedModel(
    const StorageNetwork& net,
    const NetworkSources& sources,
    const std::vector<double>& area,
    const std::vector<double>& flow_length_m,
    const std::vector<std::array<PathwayProduction, kNuclides>>& link_production,
    const WellMixedParams& p)
    : net_(&net), params_(p), weight_to_grams_(sources.weight_to_grams)
{
    if (!(p.width_coefficient >= 0.0) || !(p.valley_to_channel_width_ratio >= 0.0)
        || !(p.storage_depth_coefficient >= 0.0) || !(p.fill_density_kg_m3 > 0.0)
        || !std::isfinite(p.width_exponent) || !std::isfinite(p.storage_depth_exponent)
        || !(p.migration_rate_m_yr >= 0.0) || !(p.sinuosity >= 1.0)
        || !(p.aggradation_rate_m_yr >= 0.0)
        || !(p.floodplain_class_fraction > 0.0 && p.floodplain_class_fraction <= 1.0))
        throw std::invalid_argument("WellMixedModel: parameter out of range");
    const std::int64_t n = net.n_pixels();
    if (static_cast<std::int64_t>(area.size()) != n || static_cast<std::int64_t>(flow_length_m.size()) != n)
        throw std::invalid_argument("WellMixedModel: drainage area or flow lengths differ in size from the grid");
    if (link_production.empty())
        throw std::invalid_argument("WellMixedModel: no production given");
    if (!(weight_to_grams_ > 0.0))
        throw std::invalid_argument("WellMixedModel: sources carry no weight-to-grams factor");

    for (int c = 0; c < kNuclides; ++c) lambda_[c] = link_production[0][c].lambda;
    auto prod_of = [&](std::int32_t l) -> const std::array<PathwayProduction, kNuclides>& {
        return link_production.size() == 1 ? link_production[0]
                                           : link_production.at(static_cast<std::size_t>(l));
    };
    auto width = [&](double A) {
        return p.valley_to_channel_width_ratio * p.width_coefficient * std::pow(A, p.width_exponent);
    };
    auto depth = [&](double A) { return p.storage_depth_coefficient * std::pow(A, p.storage_depth_exponent); };
    const double rho = p.fill_density_kg_m3 * 1000.0;   // g m^-3
    auto gcm2 = [&](double h_m) { return h_m * p.fill_density_kg_m3 / 10.0; };

    const std::int32_t max_link = net.links().empty() ? -1 : net.links().back();
    const std::size_t nl = static_cast<std::size_t>(max_link + 1);

    if (p.form == WellMixedForm::yanites_bucket)
    {
        bucket_mass_g_.assign(nl, 0.0);
        bucket_tau_.assign(nl, 0.0);
        bucket_.assign(nl, Flux{});
        bucket_p_.assign(nl, {0.0, 0.0, 0.0});
        for (std::int32_t l : net.links())
        {
            double V = 0.0;
            for (std::int64_t k : net.link_pixels(l))
                V += width(area[k]) * depth(area[k]) * flow_length_m[k] * rho;
            const std::int64_t o = net.link_pixels(l).back();
            const double load = net.instantaneous()[o].bulk;
            bucket_mass_g_[l] = V;
            bucket_tau_[l] = load > 0.0 ? V / load : 0.0;
            for (int c = 0; c < kNuclides; ++c)
                bucket_p_[l][c] = layer_average_production(prod_of(l)[c], 0.0, gcm2(depth(area[o])));
        }
    }
    else
    {
        const std::size_t nc = static_cast<std::size_t>(net.n_channel_pixels());
        fp_mass_g_.assign(nc, 0.0);
        fp_exchange_g_.assign(nc, 0.0);
        fp_aggradation_g_.assign(nc, 0.0);
        stock_.assign(nc, Flux{});
        fp_p_.assign(nc, {0.0, 0.0, 0.0});
        const double fs = p.floodplain_class_fraction;
        for (std::int64_t k : net.channel_order())
        {
            const std::int32_t i = net.channel_index(k);
            const double Bf = width(area[k]), H = depth(area[k]), l = flow_length_m[k];
            fp_mass_g_[i] = Bf * H * fs * rho * l;
            fp_exchange_g_[i] = p.migration_rate_m_yr * H * fs * rho * l * p.sinuosity;
            fp_aggradation_g_[i] = p.aggradation_rate_m_yr * Bf * fs * rho * l;
            const auto& prod = prod_of(net.link_of(k));
            for (int c = 0; c < kNuclides; ++c) fp_p_[i][c] = layer_average_production(prod[c], 0.0, gcm2(H));
        }
    }
}

double WellMixedModel::store_production(std::int64_t key, int c) const
{
    return params_.form == WellMixedForm::lauer_willenbring ? fp_p_[ci(key)][c] : bucket_p_[key][c];
}

void WellMixedModel::initialise_at_instantaneous(const StorageNetwork& net)
{
    if (params_.form == WellMixedForm::yanites_bucket)
    {
        for (std::int32_t l : net.links())
        {
            Flux s = net.instantaneous()[net.link_pixels(l).back()];
            s.scale(bucket_tau_[l]);
            bucket_[l] = s;
        }
        return;
    }
    for (std::int64_t k : net.channel_order())
    {
        const std::int32_t i = net.channel_index(k);
        Flux s = net.instantaneous()[k];
        const double wg = s.weight * weight_to_grams_;
        s.scale(wg > 0.0 ? fp_mass_g_[i] / wg : 0.0);
        stock_[i] = s;
    }
}

void WellMixedModel::exchange_pixel(std::int64_t flat, std::int32_t, Flux& f, double)
{
    const std::int32_t k = ci(flat);
    const double e = fp_exchange_g_[k], a = fp_aggradation_g_[k], r = e + a;
    if (!(r > 0.0) || !(fp_mass_g_[k] > 0.0) || !(f.weight > 0.0)) return;
    double frac = r / (f.weight * weight_to_grams_);
    if (frac > 1.0) { frac = 1.0; ++totals_.n_depleted; }
    Flux in = f;
    in.scale(frac);
    f.scale(1.0 - frac);
    const Flux out = linear_reservoir_year(stock_[k], in, fp_mass_g_[k] / r, lambda_, fp_p_[k]);
    Flux back = out;
    back.scale(e / r);
    back.stored = back.bulk;
    f += back;
    totals_.to_store_g += in.weight * weight_to_grams_;
    totals_.returned_g += back.weight * weight_to_grams_;
    totals_.to_valley_fill_g += out.weight * weight_to_grams_ * (a / r);
}

void WellMixedModel::exchange(std::int32_t l, Flux& f, double)
{
    if (params_.form != WellMixedForm::yanites_bucket || !(bucket_tau_[l] > 0.0)) return;
    totals_.to_store_g += f.bulk;
    Flux out = linear_reservoir_year(bucket_[l], f, bucket_tau_[l], lambda_, bucket_p_[l]);
    out.stored = out.bulk;
    totals_.returned_g += out.bulk;
    f = out;
}

}  // namespace cosmo_storage
}  // namespace lsdtt
