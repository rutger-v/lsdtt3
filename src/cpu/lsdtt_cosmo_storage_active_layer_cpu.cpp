// lsdtt_cosmo_storage_active_layer_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header.

#include "lsdtt_cosmo_storage_active_layer_cpu.hpp"

#include <cmath>
#include <stdexcept>

namespace lsdtt
{
namespace cosmo_storage
{

namespace
{
// (1 - e^{-a}) / a, stable for small a.
double avg_exp(double a) { return a > 1e-12 ? -std::expm1(-a) / a : 1.0 - 0.5 * a; }
}  // namespace

double layer_average_production(const PathwayProduction& p, double d, double h)
{
    double s = 0.0;
    for (int i = 0; i < 4; ++i)
    {
        const double G = p.Gamma[i];
        s += h > 0.0 ? p.P[i] * std::exp(-d / G) * avg_exp(h / G)
                     : p.P[i] * std::exp(-d / G);
    }
    return s;
}

Flux linear_reservoir_year(Flux& stock, const Flux& in, double tau,
                           const std::array<double, kNuclides>& lambda,
                           const std::array<double, kNuclides>& P)
{
    Flux out;
    if (!(tau > 0.0))   // no residence: pass straight through
    {
        out = stock;
        out += in;
        stock = Flux{};
        return out;
    }
    const double k = 1.0 / tau;
    const double ek = std::exp(-k);
    const double ik = avg_exp(k);   // integral of e^{-k t} over [0, 1]

    // Conserved components: x(t) = x* + (x0 - x*) e^{-kt}, x* = I tau.
    auto conserved = [&](double& x, double I) {
        const double xs = I * tau;
        const double outflow = k * (xs + (x - xs) * ik);
        x = xs + (x - xs) * ek;
        return outflow;
    };
    const double W0 = stock.weight, Ws = in.weight * tau;
    out.bulk = conserved(stock.bulk, in.bulk);
    out.stored = conserved(stock.stored, in.stored);
    out.weight = conserved(stock.weight, in.weight);

    // Atoms: A(t) = A* + (A0 - A* - C) e^{-mu t} + C e^{-k t},
    // mu = k + lambda, A* = (I_A + P W*) / mu, C = P (W0 - W*) / lambda.
    for (int n = 0; n < kNuclides; ++n)
    {
        const double lam = lambda[n], mu = k + lam;
        const double As = (in.atoms[n] + P[n] * Ws) / mu;
        const double C = lam > 0.0 ? P[n] * (W0 - Ws) / lam : 0.0;
        const double A0 = stock.atoms[n];
        out.atoms[n] = k * (As + (A0 - As - C) * avg_exp(mu) + C * ik);
        stock.atoms[n] = As + (A0 - As - C) * std::exp(-mu) + C * ek;
    }
    return out;
}

ActiveLayerModel::ActiveLayerModel(
    const StorageNetwork& net,
    const std::vector<double>& flow_length_m,
    const std::vector<std::array<PathwayProduction, kNuclides>>& link_production,
    const ActiveLayerParams& params)
    : params_(params), net_(&net), reach_(params.resolution == ActiveLayerParams::Resolution::reach)
{
    if (!(params.virtual_velocity_m_yr > 0.0) || params.thickness_m < 0.0
        || !(params.fill_density_kg_m3 > 0.0) || params.water_depth_m < 0.0)
        throw std::invalid_argument("ActiveLayerModel: parameter out of range");
    if (static_cast<std::int64_t>(flow_length_m.size()) != net.n_pixels())
        throw std::invalid_argument("ActiveLayerModel: flow lengths differ in size from the grid");
    if (link_production.empty())
        throw std::invalid_argument("ActiveLayerModel: no production given");
    const double v = params.virtual_velocity_m_yr;
    const std::int32_t max_link = net.links().empty() ? -1 : net.links().back();
    const std::size_t nl = static_cast<std::size_t>(max_link + 1);

    if (reach_)
    {
        tau_head_.assign(nl, 0.0);
        tau_lat_.assign(nl, 0.0);
        stock_head_.assign(nl, Flux{});
        stock_lat_.assign(nl, Flux{});
        for (std::int32_t l : net.links())
        {
            const auto& px = net.link_pixels(l);
            // Remaining length from each pixel (inclusive) to the link outlet.
            double remaining = 0.0, wsum = 0.0, wl = 0.0, bsum = 0.0, bl = 0.0;
            for (auto it = px.rbegin(); it != px.rend(); ++it)
            {
                remaining += flow_length_m[*it];
                const Flux& lat = net.lateral(*it);
                wsum += lat.weight;
                wl += lat.weight * remaining;
                bsum += lat.bulk;
                bl += lat.bulk * remaining;
            }
            tau_head_[l] = remaining / v;
            // Quartz-weighted (bulk-weighted where a link has no quartz supply).
            tau_lat_[l] = wsum > 0.0 ? wl / wsum / v : (bsum > 0.0 ? bl / bsum / v : 0.0);
        }
    }
    else
    {
        tau_.assign(static_cast<std::size_t>(net.n_channel_pixels()), 0.0);
        for (std::int64_t k : net.channel_order())
            tau_[net.channel_index(k)] = flow_length_m[k] / v;
        stock_.assign(tau_.size(), Flux{});
    }

    const double h = params.thickness_m * params.fill_density_kg_m3 / 10.0;   // g cm^-2
    const double d = params.water_depth_m * 100.0;                             // water, 1 g cm^-3
    pa_.assign(nl, {0.0, 0.0, 0.0});
    for (std::int32_t l : net.links())
    {
        const auto& prod = link_production.size() == 1 ? link_production[0]
                                                       : link_production.at(static_cast<std::size_t>(l));
        for (int n = 0; n < kNuclides; ++n) pa_[l][n] = layer_average_production(prod[n], d, h);
    }
    const auto& p0 = link_production[0];
    for (int n = 0; n < kNuclides; ++n) lambda_[n] = p0[n].lambda;
}

void ActiveLayerModel::initialise_at_instantaneous(const StorageNetwork& net)
{
    if (reach_)
    {
        std::vector<Flux> inflow(tau_head_.size());
        for (std::int32_t l : net.links_in_order())
        {
            const std::int32_t r = net.link_receiver(l);
            if (r >= 0) inflow[r] += net.instantaneous()[net.link_pixels(l).back()];
        }
        for (std::int32_t l : net.links())
        {
            Flux h = inflow[l];
            h.scale(tau_head_[l]);
            stock_head_[l] = h;
            Flux s = net.link_lateral(l);
            s.scale(tau_lat_[l]);
            stock_lat_[l] = s;
        }
        return;
    }
    for (std::int64_t k : net.channel_order())
    {
        const std::int32_t c = net.channel_index(k);
        Flux s = net.instantaneous()[k];
        s.scale(tau_[c]);
        stock_[c] = s;
    }
}

void ActiveLayerModel::exchange_pixel(std::int64_t flat, std::int32_t link, Flux& f, double)
{
    if (reach_) return;
    const std::int32_t c = net_->channel_index(flat);
    f = linear_reservoir_year(stock_[c], f, tau_[c], lambda_, pa_[link]);
}

void ActiveLayerModel::enter_link(std::int32_t l, Flux& inflow, Flux& lateral, double)
{
    if (!reach_) return;
    inflow = linear_reservoir_year(stock_head_[l], inflow, tau_head_[l], lambda_, pa_[l]);
    lateral = linear_reservoir_year(stock_lat_[l], lateral, tau_lat_[l], lambda_, pa_[l]);
}

Flux ActiveLayerModel::total_stock() const
{
    Flux t;
    for (const Flux& f : stock_) t += f;
    for (const Flux& f : stock_head_) t += f;
    for (const Flux& f : stock_lat_) t += f;
    return t;
}

}  // namespace cosmo_storage
}  // namespace lsdtt
