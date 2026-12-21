// lsdtt_cosmo_storage_benda_dunne_routing_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header.

#include "lsdtt_cosmo_storage_benda_dunne_routing_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

#include "../utils/lsdtt_statistics.hpp"
#include "lsdtt_cosmo_storage_active_layer_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

namespace
{

Flux scaled(const Flux& f, double s)
{
    Flux g = f;
    g.scale(s);
    return g;
}

// int_0^1 e^{-lambda (1 - s)} ds
double year_integral(double lambda) { return lambda > 0.0 ? -std::expm1(-lambda) / lambda : 1.0; }

void age_one_year(Flux& f, const std::array<double, kNuclides>& lambda, const std::array<double, kNuclides>& pbar)
{
    for (int n = 0; n < kNuclides; ++n)
        f.atoms[n] = f.atoms[n] * std::exp(-lambda[n]) + f.weight * pbar[n] * year_integral(lambda[n]);
}

// Takes a fraction r of f (returned) and leaves 1 - r; r = 1 leaves exact zeros.
Flux take(Flux& f, double r)
{
    if (r >= 1.0) { Flux out = f; f = Flux{}; return out; }
    Flux out = scaled(f, r);
    f.scale(1.0 - r);
    return out;
}

const std::array<PathwayProduction, kNuclides>& pick(const std::vector<std::array<PathwayProduction, kNuclides>>& v,
                                                     std::size_t i)
{
    return v.size() == 1 ? v[0] : v.at(i);
}

}  // namespace

// ============================== UPLAND =======================================

int BendaDunneUplandModel::grid_dim(int n, double dx, double cell)
{
    return std::max(1, static_cast<int>(std::ceil(n * dx / cell - 1e-9)));
}

BendaDunneUplandModel::BendaDunneUplandModel(const StorageNetwork& net,
                                             const NetworkSources& sources,
                                             int n_rows, int n_cols, double dx,
                                             const std::vector<double>& flow_length_m,
                                             const std::vector<std::array<PathwayProduction, kNuclides>>& cell_production,
                                             const std::vector<std::array<PathwayProduction, kNuclides>>& link_production,
                                             const BendaDunneUplandParams& p)
    : net_(&net), params_(p)
{
    if (!(p.cell_size_m > 0.0 && dx > 0.0 && n_rows > 0 && n_cols > 0 && p.fan_fraction >= 0.0 && p.fan_fraction <= 1.0
          && p.terrace_fraction >= 0.0 && p.terrace_fraction <= 1.0 && p.fan_terrace_residence_yr >= 0.0
          && p.fan_terrace_thickness_m >= 0.0 && p.low_order_channel_width_m > 0.0 && p.fill_density_kg_m3 > 0.0
          && p.hollow_length_m > 0.0 && p.fan_terrace_residence_log10_sd >= 0.0
          && p.low_order_channel_residence_yr >= 0.0 && p.low_order_channel_residence_log10_sd >= 0.0
          && p.supply_spinup_yr >= 2))
        throw std::invalid_argument("BendaDunneUplandModel: parameter out of range");
    if (static_cast<std::int64_t>(n_rows) * n_cols != net.n_pixels()
        || flow_length_m.size() != static_cast<std::size_t>(net.n_pixels())
        || sources.pixel.size() != static_cast<std::size_t>(net.n_pixels()))
        throw std::invalid_argument("BendaDunneUplandModel: grid does not match the network");
    if (cell_production.empty() || link_production.empty())
        throw std::invalid_argument("BendaDunneUplandModel: no production");
    rho_g_cm3_ = p.fill_density_kg_m3 / 1000.0;
    grid_rows_ = grid_dim(n_rows, dx, p.cell_size_m);
    grid_cols_ = grid_dim(n_cols, dx, p.cell_size_m);
    const std::size_t ng = static_cast<std::size_t>(grid_rows_) * grid_cols_;
    if (cell_production.size() != 1 && cell_production.size() != ng)
        throw std::invalid_argument("BendaDunneUplandModel: cell production is not on the supply grid");

    // Budgets per grid cell and per (grid cell, link): every source pixel
    // counts in the cell it LIES in, and goes to the link it drains to.
    // Channel length per cell (toeslopes).
    auto cell_of = [&](std::int64_t flat) {
        const int r = static_cast<int>(flat / n_cols), c = static_cast<int>(flat % n_cols);
        const int gr = std::min(grid_rows_ - 1, static_cast<int>(r * dx / p.cell_size_m));
        const int gc = std::min(grid_cols_ - 1, static_cast<int>(c * dx / p.cell_size_m));
        return static_cast<std::size_t>(gr) * grid_cols_ + gc;
    };
    std::vector<Flux> gbudget(ng);
    std::vector<double> glength(ng, 0.0);
    std::vector<std::map<std::int32_t, double>> glink(ng);
    std::vector<std::uint8_t> mask(ng, 0);
    for (std::int64_t flat = 0; flat < net.n_pixels(); ++flat)
    {
        const std::int32_t l = net.drainage_link(flat);
        const Flux& f = sources.pixel[flat];
        if (l < 0 || f.bulk <= 0.0) continue;
        const std::size_t g = cell_of(flat);
        mask[g] = 1;
        gbudget[g] += f;
        glink[g][l] += f.bulk;
    }
    for (std::int64_t flat : net.channel_order()) glength[cell_of(flat)] += flow_length_m[flat];

    params_.supply.grid_rows = grid_rows_;
    params_.supply.grid_cols = grid_cols_;
    params_.supply.cell_mask = mask;
    supply_ = std::make_unique<BendaDunneSupply>(params_.supply);
    fill_rate_ = params_.supply.hollow_fill_rate_m2_yr;

    // Supply spin-up: the failure rate per hollow-year over its second half
    // (the first half takes the hollows away from their initial depths).
    long nfail = 0;
    const int half = p.supply_spinup_yr / 2;
    for (int y = 0; y < p.supply_spinup_yr; ++y)
    {
        supply_->clear_logs();
        supply_->step();
        if (y >= half) nfail += static_cast<long>(supply_->failures().size());
    }
    supply_->clear_logs();
    const int N = supply_->n_cells();
    fail_rate_ = static_cast<double>(nfail) / (static_cast<double>(N) * 100.0 * (p.supply_spinup_yr - half));

    const auto& sp = params_.supply;
    // Hollows: geometric. Each fills at hollow_fill_rate x hollow_length
    // (m^3/yr), taken from the cell budget (all of it at most).
    const double rho_g_m3 = p.fill_density_kg_m3 * 1.0e3;
    const double hollow_g_yr = sp.hollow_fill_rate_m2_yr * p.hollow_length_m * rho_g_m3;
    const double r_lo = 2.0 * sp.channel_creep_m2_yr * (10.0 * sp.first_order_length_m + 3.0 * sp.second_order_length_m);
    budget_.resize(N);
    share_h_.resize(N); share_lo_.resize(N); share_toe_.resize(N);
    cell_links_.resize(N);
    cell_prod_.resize(N);
    low_.assign(N, std::vector<Flux>(13 * kResidenceClasses));
    for (int ci = 0; ci < N; ++ci)
    {
        const std::size_t g = static_cast<std::size_t>(grid_cell(ci));
        budget_[ci] = gbudget[g];
        const double r_toe = 2.0 * sp.channel_creep_m2_yr * glength[g];
        const double B = gbudget[g].bulk;
        share_h_[ci] = B > 0.0 ? std::min(1.0, 100.0 * hollow_g_yr / B) : 0.0;
        const double rest = 1.0 - share_h_[ci];
        share_lo_[ci] = r_lo + r_toe > 0.0 ? rest * r_lo / (r_lo + r_toe) : 0.0;
        share_toe_[ci] = r_lo + r_toe > 0.0 ? rest - share_lo_[ci] : rest;
        const double bsum = gbudget[g].bulk;
        for (const auto& [l, b] : glink[g])
            cell_links_[ci].push_back({l, bsum > 0.0 ? b / bsum : 1.0 / glink[g].size()});
        cell_prod_[ci] = pick(cell_production, g);
    }
    for (int n = 0; n < kNuclides; ++n) lambda_[n] = cell_prod_[0][n].lambda;
    for (int ci = 1; ci < N; ++ci)
        for (int n = 0; n < kNuclides; ++n)
            for (int i = 0; i < 4; ++i)
                if (cell_prod_[ci][n].Gamma[i] != cell_prod_[0][n].Gamma[i] || cell_prod_[ci][n].lambda != lambda_[n])
                    throw std::invalid_argument("BendaDunneUplandModel: cells differ in attenuation or decay");

    std::size_t nl = 0;
    for (std::int32_t l : net.links()) nl = std::max(nl, static_cast<std::size_t>(l) + 1);
    link_prod_.resize(nl);
    fan_p_.assign(nl, {0.0, 0.0, 0.0});
    fan_.assign(nl, std::array<Flux, kResidenceClasses>{});
    fan_in_.assign(nl, std::array<Flux, kResidenceClasses>{});
    bank_.assign(nl, Flux{});
    bank_in_g_.assign(nl, 0.0);
    res_rng_.seed(params_.supply.seed ^ 0x9e3779b97f4a7c15ULL);
    for (int c = 0; c < kResidenceClasses; ++c)
    {
        const double z = normal_quantile((c + 0.5) / kResidenceClasses);
        fan_tau_[c] = p.fan_terrace_residence_yr * std::exp(p.fan_terrace_residence_log10_sd * std::log(10.0) * z);
        low_tau_[c] = p.low_order_channel_residence_yr
                      * std::exp(p.low_order_channel_residence_log10_sd * std::log(10.0) * z);
    }
    delivery_.assign(nl, Flux{});
    const double h_fan = p.fan_terrace_thickness_m * 100.0 * rho_g_cm3_;
    for (std::int32_t l : net.links())
    {
        link_prod_[l] = pick(link_production, static_cast<std::size_t>(l));
        for (int n = 0; n < kNuclides; ++n) fan_p_[l][n] = layer_average_production(link_prod_[l][n], 0.0, h_fan);
    }
    extend_tables(4096);
    initial_stock_ = total_stock();
}

void BendaDunneUplandModel::extend_tables(std::size_t n) const
{
    std::size_t k0 = table_[0][0].size();
    if (k0 >= n) return;
    const double fill = fill_rate_;
    for (int nu = 0; nu < kNuclides; ++nu)
        for (int i = 0; i < 4; ++i)
        {
            PathwayProduction unit;
            unit.lambda = lambda_[nu];
            unit.P[i] = 1.0;
            unit.Gamma[i] = cell_prod_[0][nu].Gamma[i];
            auto& T = table_[nu][i];
            if (T.empty()) T.push_back(0.0);
            const double e = std::exp(-lambda_[nu]), yi = year_integral(lambda_[nu]);
            for (std::size_t k = T.size() - 1; k + 1 < n; ++k)
            {
                const double s = k + 0.5;
                const double Z = supply_->depth_from_area(s * fill);
                const double g = layer_average_production(unit, 0.0, Z * 100.0 * rho_g_cm3_);
                T.push_back(T[k] * e + s * g * yi);
            }
        }
}

Flux BendaDunneUplandModel::hollow_content(int ci, double tau) const
{
    Flux h;
    if (!(tau > 0.0)) return h;
    extend_tables(static_cast<std::size_t>(tau) + 2);
    const Flux& B = budget_[ci];
    const double s = share_h_[ci] / 100.0;
    h.bulk = B.bulk * s * tau;
    h.weight = B.weight * s * tau;
    h.stored = h.bulk;
    const std::size_t k = static_cast<std::size_t>(tau);
    const double fr = tau - k;
    for (int n = 0; n < kNuclides; ++n)
    {
        const double lam = lambda_[n];
        const double E = lam > 0.0 ? -std::expm1(-lam * tau) / lam : tau;
        double prod = 0.0;
        for (int i = 0; i < 4; ++i)
        {
            const auto& T = table_[n][i];
            prod += cell_prod_[ci][n].P[i] * (T[k] + fr * (T[k + 1] - T[k]));
        }
        h.atoms[n] = B.atoms[n] * s * E + B.weight * s * prod;
    }
    return h;
}

int BendaDunneUplandModel::draw_class()
{
    return static_cast<int>(res_rng_() % static_cast<std::uint64_t>(kResidenceClasses));
}

void BendaDunneUplandModel::begin_year(double)
{
    for (Flux& d : delivery_) d = Flux{};
    for (auto& a : fan_in_) a.fill(Flux{});
    supply_->clear_logs();
    supply_->step();

    const auto& sp = params_.supply;
    const double l1 = sp.first_order_length_m, l2 = sp.second_order_length_m;
    const double ltot = 10.0 * l1 + 3.0 * l2;
    const double a1 = l1 * params_.low_order_channel_width_m * 1.0e4;   // cm^2
    const double a2 = l2 * params_.low_order_channel_width_m * 1.0e4;
    const double frac = sp.fluvial_removal_fraction;
    const int N = supply_->n_cells();
    const bool bank = params_.fan_terrace_release == FanTerraceRelease::bank_erosion;
    std::vector<Flux> direct(N), debris(N);
    for (int ci = 0; ci < N; ++ci)
    {
        const Flux& B = budget_[ci];
        totals_.budget_g += B.bulk;
        direct[ci] = scaled(B, share_toe_[ci]);
        const Flux lo = scaled(B, share_lo_[ci]);
        direct[ci] += scaled(lo, frac);
        Flux net_creep = scaled(lo, 1.0 - frac);
        net_creep.stored = net_creep.bulk;
        // Low-order stores: this year's creep packet takes a drawn residence
        // class; every class drains at content / tau, production averaged
        // over the store's whole thickness.
        auto& L = low_[ci];
        for (int k = 0; k < 13; ++k)
        {
            double m = 0.0;
            for (int c = 0; c < kResidenceClasses; ++c) m += L[k * kResidenceClasses + c].bulk;
            std::array<double, kNuclides> pbar{};
            for (int n = 0; n < kNuclides; ++n)
                pbar[n] = layer_average_production(cell_prod_[ci][n], 0.0, m / (k < 10 ? a1 : a2));
            const int cin = draw_class();
            const Flux packet = scaled(net_creep, (k < 10 ? l1 : l2) / ltot);
            for (int c = 0; c < kResidenceClasses; ++c)
            {
                Flux out = linear_reservoir_year(L[k * kResidenceClasses + c], c == cin ? packet : Flux{},
                                                 low_tau_[c], lambda_, pbar);
                out.stored = out.bulk;
                totals_.from_low_order_g += out.bulk;
                direct[ci] += out;
            }
        }
    }
    auto empty_store = [](std::vector<Flux>& L, int k, Flux& into) {
        for (int c = 0; c < kResidenceClasses; ++c)
        {
            into += L[k * kResidenceClasses + c];
            L[k * kResidenceClasses + c] = Flux{};
        }
    };
    constexpr int K = kResidenceClasses;

    for (const auto& f : supply_->failures())
    {
        const int ci = f.cell, slot = f.slot, ch = supply_->slot_channel(slot);
        const Flux H = hollow_content(ci, supply_->area_from_depth(f.depth_m) / fill_rate_);
        auto& L = low_[ci];
        ++totals_.n_failures;
        totals_.failure_depth_sum_m += f.depth_m;
        switch (supply_->pathway(slot))
        {
        case HollowPathway::landslide_to_first: L[ch * K + draw_class()] += H; break;
        case HollowPathway::landslide_to_second: L[(10 + ch) * K + draw_class()] += H; break;
        case HollowPathway::landslide_to_third: direct[ci] += H; break;
        case HollowPathway::debris_flow_first_to_second:
        {
            // The debris flow deposits in the second-order store as one deposit.
            Flux dep = H;
            empty_store(L, ch, dep);
            L[(10 + bd_second_order_of_first(ch)) * K + draw_class()] += dep;
            ++totals_.n_debris_flows;
            break;
        }
        case HollowPathway::debris_flow_first_to_third:
            debris[ci] += H;
            empty_store(L, ch, debris[ci]);
            ++totals_.n_debris_flows;
            break;
        case HollowPathway::debris_flow_first_second_to_third:
            debris[ci] += H;
            empty_store(L, ch, debris[ci]);
            empty_store(L, 10 + bd_second_order_of_first(ch), debris[ci]);
            ++totals_.n_debris_flows;
            break;
        }
    }

    for (int ci = 0; ci < N; ++ci)
        for (const CellLink& cl : cell_links_[ci])
        {
            const double f = net_->is_first_order(cl.link) ? params_.terrace_fraction : params_.fan_fraction;
            delivery_[cl.link] += scaled(direct[ci], cl.beta);
            delivery_[cl.link] += scaled(debris[ci], cl.beta * (1.0 - f));
            // Each cell's fan / terrace deposit on a link draws its residence class.
            if (debris[ci].bulk > 0.0 && cl.beta * f > 0.0)
                fan_in_[cl.link][bank ? 0 : draw_class()] += scaled(debris[ci], cl.beta * f);
        }
    if (bank) ++bank_years_;
    for (std::int32_t l : net_->links())
    {
        if (bank)
        {
            // Constant release R = the running mean input (Benda & Dunne's
            // steady-state bank erosion), at most the content.
            const Flux& in = fan_in_[l][0];
            totals_.to_fans_g += in.bulk;
            bank_in_g_[l] += in.bulk;
            Flux& S = bank_[l];
            S += in;
            age_one_year(S, lambda_, fan_p_[l]);
            const double R = bank_in_g_[l] / static_cast<double>(bank_years_);
            if (S.bulk > 0.0 && R > 0.0)
            {
                Flux out = take(S, std::min(1.0, R / S.bulk));
                out.stored = out.bulk;
                totals_.from_fans_g += out.bulk;
                delivery_[l] += out;
            }
            totals_.delivered_g += delivery_[l].bulk;
            continue;
        }
        for (int c = 0; c < K; ++c)
        {
            totals_.to_fans_g += fan_in_[l][c].bulk;
            Flux out = linear_reservoir_year(fan_[l][c], fan_in_[l][c], fan_tau_[c], lambda_, fan_p_[l]);
            totals_.from_fans_g += out.bulk;
            delivery_[l] += out;
        }
        totals_.delivered_g += delivery_[l].bulk;
    }
}

void BendaDunneUplandModel::enter_link(std::int32_t link, Flux&, Flux& lateral, double)
{
    lateral = delivery_[link];
}

Flux BendaDunneUplandModel::total_stock() const
{
    Flux t;
    for (int ci = 0; ci < supply_->n_cells(); ++ci)
    {
        for (int s = 0; s < 100; ++s) t += hollow_content(ci, supply_->hollow_area_m2(ci, s) / fill_rate_);
        for (const Flux& f : low_[ci]) t += f;
    }
    for (std::int32_t l : net_->links())
    {
        for (const Flux& f : fan_[l]) t += f;
        t += bank_[l];
    }
    return t;
}

double BendaDunneUplandModel::bank_release_g_yr(std::int32_t l) const
{
    return bank_years_ > 0 ? bank_in_g_[l] / static_cast<double>(bank_years_) : 0.0;
}

double BendaDunneUplandModel::bank_length_m(std::int32_t l) const
{
    const double e = is_terrace(l) ? kTerraceBankErosion_m_yr : kFanBankErosion_m_yr;
    const double h = params_.fan_terrace_thickness_m;
    if (!(h > 0.0)) return 0.0;
    return bank_release_g_yr(l) / (params_.fill_density_kg_m3 * 1.0e3) / (e * h);
}

// ============================== ROUTING ======================================

BendaDunneRoutingModel::BendaDunneRoutingModel(const StorageNetwork& net,
                                               const NetworkSources& sources,
                                               const std::vector<double>& area,
                                               const std::vector<double>& flow_length,
                                               const std::vector<std::array<PathwayProduction, kNuclides>>& link_production,
                                               const BendaDunneRoutingParams& p)
    : net_(&net), params_(p), forcing_(p.seed, p.basin_wide)
{
    (void)sources;
    if (!(p.transport_capacity_t_km2_yr >= 0.0 && p.transport_log10_sd >= 0.0 && p.wash_load_fraction >= 0.0
          && p.wash_load_fraction <= 1.0 && p.abrasion_per_km >= 0.0 && p.travel_anchor_area_1_km2 > 0.0
          && p.travel_anchor_area_2_km2 > 0.0 && p.travel_anchor_area_1_km2 != p.travel_anchor_area_2_km2
          && p.travel_anchor_distance_1_m > 0.0 && p.travel_anchor_distance_2_m > 0.0 && p.width_coefficient > 0.0
          && p.fill_density_kg_m3 > 0.0 && p.max_storage_thickness_m > 0.0))
        throw std::invalid_argument("BendaDunneRoutingModel: parameter out of range");
    if (area.size() != static_cast<std::size_t>(net.n_pixels()) || flow_length.size() != area.size())
        throw std::invalid_argument("BendaDunneRoutingModel: rasters do not match the network");
    if (link_production.empty()) throw std::invalid_argument("BendaDunneRoutingModel: no production");
    travel_b_ = std::log(p.travel_anchor_distance_2_m / p.travel_anchor_distance_1_m)
                / std::log(p.travel_anchor_area_2_km2 / p.travel_anchor_area_1_km2);
    travel_a_ = p.travel_anchor_distance_1_m / std::pow(p.travel_anchor_area_1_km2, travel_b_);
    sigma_ln_ = p.transport_log10_sd * std::log(10.0);

    std::size_t nl = 0;
    for (std::int32_t l : net.links()) nl = std::max(nl, static_cast<std::size_t>(l) + 1);
    seg_first_.assign(nl, 0);
    seg_n_.assign(nl, 0);
    link_area_km2_.assign(nl, 0.0);
    donors_.assign(nl, {});
    lateral_.assign(nl, Flux{});
    out_wash_.assign(nl, Flux{});
    out_bed_.assign(nl, Flux{});
    out_cw_.assign(nl, Flux{});
    out_cb_.assign(nl, Flux{});
    link_prod_.resize(nl);
    for (std::int32_t l : net.links())
    {
        link_prod_[l] = pick(link_production, static_cast<std::size_t>(l));
        const auto& px = net.link_pixels(l);
        const double A = area[px.back()];
        double L = 0.0;
        for (std::int64_t k : px) L += flow_length[k];
        const int n = std::max(1, static_cast<int>(std::lround(L / travel_distance_m(A))));
        seg_first_[l] = seg_.size();
        seg_n_[l] = n;
        link_area_km2_[l] = A * 1.0e-6;
        for (int j = 0; j < n; ++j)
        {
            Segment s;
            s.link = l; s.index = j; s.area_m2 = A; s.length_m = L / n; s.width_m = channel_width_m(A);
            seg_.push_back(s);
            seg_abrasion_.push_back(std::min(1.0, p.abrasion_per_km * s.length_m * 1.0e-3));
        }
        const std::int32_t r = net.link_receiver(l);
        if (r >= 0) donors_[r].push_back(l);
    }
    for (int n = 0; n < kNuclides; ++n) lambda_[n] = link_prod_[net.links().front()][n].lambda;
}

double BendaDunneRoutingModel::travel_distance_m(double area_m2) const
{
    return travel_a_ * std::pow(std::max(area_m2 * 1.0e-6, 1.0e-6), travel_b_);
}

double BendaDunneRoutingModel::channel_width_m(double area_m2) const
{
    return params_.width_coefficient * std::pow(area_m2, params_.width_exponent);
}

double BendaDunneRoutingModel::transport_g(std::int32_t link, std::int64_t year) const
{
    const double U = forcing_.uniform(year, forcing_.basin_wide() ? -1 : link);
    const double z = normal_quantile(U);
    return params_.transport_capacity_t_km2_yr * 1.0e6 * link_area_km2_[link]
           * std::exp(sigma_ln_ * z - 0.5 * sigma_ln_ * sigma_ln_);
}

double BendaDunneRoutingModel::mass_depth(const Segment& s) const
{
    const double m = s.coll_wash.bulk + s.coll_bed.bulk + s.alluvium.bulk + s.arriving.bulk;
    return m / (s.width_m * s.length_m * 1.0e4);
}

double BendaDunneRoutingModel::depth_m(std::size_t i) const
{
    return mass_depth(seg_[i]) / (100.0 * params_.fill_density_kg_m3 / 1000.0);
}

double BendaDunneRoutingModel::alluvial_depth_m(std::size_t i) const
{
    const Segment& s = seg_[i];
    return (s.alluvium.bulk + s.arriving.bulk) / (s.width_m * s.length_m * 1.0e4)
           / (100.0 * params_.fill_density_kg_m3 / 1000.0);
}

void BendaDunneRoutingModel::begin_year(double t)
{
    year_ = std::llround(t);
    std::array<double, kNuclides> pbar{};
    for (Segment& s : seg_)
    {
        s.alluvium += s.arriving;
        s.arriving = Flux{};
        const double md = mass_depth(s);
        for (int n = 0; n < kNuclides; ++n) pbar[n] = layer_average_production(link_prod_[s.link][n], 0.0, md);
        age_one_year(s.coll_wash, lambda_, pbar);
        age_one_year(s.coll_bed, lambda_, pbar);
        age_one_year(s.alluvium, lambda_, pbar);
    }
}

void BendaDunneRoutingModel::enter_link(std::int32_t link, Flux&, Flux& lateral, double)
{
    lateral_[link] = lateral;
}

void BendaDunneRoutingModel::exchange(std::int32_t l, Flux& f, double)
{
    const bool keep_coll = params_.overflow_material == BendaDunneRoutingParams::OverflowMaterial::colluvium;
    Flux qw, bed_in, cw_in, cb_in;
    for (std::int32_t d : donors_[l])
    {
        qw += out_wash_[d];
        bed_in += out_bed_[d];
        if (keep_coll) { cw_in += out_cw_[d]; cb_in += out_cb_[d]; }
    }
    const int n = seg_n_[l];
    const std::size_t s0 = seg_first_[l];
    bed_in.stored = bed_in.bulk;
    seg_[s0].arriving += bed_in;
    if (keep_coll) { seg_[s0].coll_wash += cw_in; seg_[s0].coll_bed += cb_in; }
    Flux spill_cb, out_cw, out_cb;   // colluvium mode
    totals_.lateral_g += lateral_[l].bulk;
    const Flux I = scaled(lateral_[l], 1.0 / n);
    const Flux Iw = scaled(I, params_.wash_load_fraction), Ib = scaled(I, 1.0 - params_.wash_load_fraction);
    const double eta = transport_g(l, year_);
    const double rho_g_m3 = params_.fill_density_kg_m3 * 1.0e3;
    Flux bed_out, spill_wash, spill_bed;   // overflow from the segment above, this year
    for (int j = 0; j < n; ++j)
    {
        Segment& S = seg_[s0 + j];
        S.coll_wash += Iw;
        S.coll_bed += Ib;
        S.coll_wash += spill_wash;
        S.alluvium += spill_bed;
        S.coll_bed += spill_cb;
        spill_wash = Flux{};
        spill_bed = Flux{};
        spill_cb = Flux{};
        const double Vw = S.coll_wash.bulk, Vcb = S.coll_bed.bulk, Va = S.alluvium.bulk;
        const double Vb = Vcb + Va, Vt = Vw + Vb;
        const double eps = std::max(0.0, eta - qw.bulk);
        bed_out = Flux{};
        if (Vt > 0.0 && eps > 0.0)
        {
            if (Vw > 0.0) qw += take(S.coll_wash, std::min(1.0, eps / Vt));
            if (Vb > 0.0)
            {
                const double rb = std::min(1.0, eps / Vt);
                Flux bed = take(S.coll_bed, rb);
                bed += take(S.alluvium, rb);
                const double ab = seg_abrasion_[s0 + j];
                Flux abr = scaled(bed, ab);
                totals_.abraded_g += abr.bulk;
                qw += abr;
                bed_out = scaled(bed, 1.0 - ab);
            }
        }
        // Capacity: what the segment cannot hold, including bed material that
        // arrived from upstream this year, passes on this year.
        const double held = S.coll_wash.bulk + S.coll_bed.bulk + S.alluvium.bulk + S.arriving.bulk;
        const double cap = params_.max_storage_thickness_m * S.width_m * S.length_m * rho_g_m3;
        if (held > cap)
        {
            const double r = (held - cap) / held;
            spill_wash = take(S.coll_wash, r);
            if (keep_coll)
            {
                spill_cb = take(S.coll_bed, r);
                spill_bed = take(S.alluvium, r);
            }
            else
            {
                spill_bed = take(S.coll_bed, r);
                spill_bed += take(S.alluvium, r);
            }
            spill_bed += take(S.arriving, r);
            spill_wash.stored = spill_wash.bulk;
            spill_bed.stored = spill_bed.bulk;
            spill_cb.stored = spill_cb.bulk;
            totals_.overflow_g += spill_wash.bulk + spill_bed.bulk + spill_cb.bulk;
            S.overflow_g += spill_wash.bulk + spill_bed.bulk + spill_cb.bulk;
            if (j + 1 == n)
            {
                if (keep_coll)
                {
                    out_cw = spill_wash;
                    out_cb = spill_cb;
                }
                else qw += spill_wash;
                bed_out += spill_bed;
            }
        }
        if (j + 1 < n)
        {
            bed_out.stored = bed_out.bulk;
            seg_[s0 + j + 1].arriving += bed_out;
        }
    }
    out_wash_[l] = qw;
    out_bed_[l] = bed_out;
    out_cw_[l] = out_cw;
    out_cb_[l] = out_cb;
    f = qw;
    f += bed_out;
    if (keep_coll) { f += out_cw; f += out_cb; }
    if (net_->link_receiver(l) < 0) totals_.out_g += f.bulk;
}

void BendaDunneRoutingModel::end_year(double t)
{
    if (!record_ || t < record_from_) return;
    if (rec_depth_.size() != seg_.size()) { rec_depth_.assign(seg_.size(), {}); rec_alluvial_.assign(seg_.size(), {}); }
    for (std::size_t i = 0; i < seg_.size(); ++i)
    {
        rec_depth_[i].push_back(static_cast<float>(depth_m(i)));
        rec_alluvial_[i].push_back(static_cast<float>(alluvial_depth_m(i)));
    }
}

Flux BendaDunneRoutingModel::total_stock() const
{
    Flux t;
    for (const Segment& s : seg_) { t += s.coll_wash; t += s.coll_bed; t += s.alluvium; t += s.arriving; }
    return t;
}

}  // namespace cosmo_storage
}  // namespace lsdtt
