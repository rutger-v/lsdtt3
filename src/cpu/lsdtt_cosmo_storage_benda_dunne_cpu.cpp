// lsdtt_cosmo_storage_benda_dunne_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header.

#include "lsdtt_cosmo_storage_benda_dunne_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace lsdtt
{
namespace cosmo_storage
{

namespace
{
constexpr double kDeg = 3.14159265358979323846 / 180.0;

double truncated_normal(std::mt19937_64& rng, double mean, double sd)
{
    std::normal_distribution<double> nd(mean, sd);
    for (int i = 0; i < 1000; ++i)
    {
        const double v = nd(rng);
        if (v >= 0.0) return v;
    }
    return 0.0;
}
}  // namespace

BendaDunneSupply::BendaDunneSupply(const BendaDunneSupplyParams& p) : p_(p), rng_(p.seed)
{
    if (p.grid_rows < 1 || p.grid_cols < 1
        || (!p.cell_mask.empty() && p.cell_mask.size() != static_cast<std::size_t>(p.grid_rows) * p.grid_cols))
        throw std::invalid_argument("BendaDunneSupply: bad grid or cell mask");
    if (p.hollows_per_cell != 100)
        throw std::invalid_argument("BendaDunneSupply: the hollow-channel structure needs 100 hollows per cell");
    if (!(p.fire_point_recurrence_yr > 0.0 && p.mean_fire_size_km2 > 0.0 && p.unburned_fraction >= 0.0
          && p.unburned_fraction < 1.0 && p.storms_per_year >= 1 && p.hollow_fill_rate_m2_yr >= 0.0
          && p.min_failure_depth_m >= 0.0))
        throw std::invalid_argument("BendaDunneSupply: parameter out of range");
    gamma_w_ = p.water_unit_weight_kn_m3;
    tan_psi_ = std::tan(p.scar_side_angle_deg * kDeg);
    cot_psi_ = 1.0 / tan_psi_;

    // Pathways of the 100 slots (header).
    slot_path_.clear();
    slot_channel_.clear();
    for (int c = 0; c < 10; ++c)
    {
        const HollowPathway df = c >= 8 ? HollowPathway::debris_flow_first_to_third
                                 : bd_first_is_high_angle(c) ? HollowPathway::debris_flow_first_to_second
                                                              : HollowPathway::debris_flow_first_second_to_third;
        for (int k = 0; k < 4; ++k) { slot_path_.push_back(df); slot_channel_.push_back(c); }
        for (int k = 0; k < 3; ++k) { slot_path_.push_back(HollowPathway::landslide_to_first); slot_channel_.push_back(c); }
    }
    for (int s = 0; s < 3; ++s)
        for (int k = 0; k < 6; ++k) { slot_path_.push_back(HollowPathway::landslide_to_second); slot_channel_.push_back(s); }
    for (int k = 0; k < 12; ++k) { slot_path_.push_back(HollowPathway::landslide_to_third); slot_channel_.push_back(-1); }

    // The hollow population: stable when dry under mature forest.
    props_.reserve(100);
    while (props_.size() < 100)
    {
        HollowProps h;
        const double th = truncated_normal(rng_, p.hollow_angle_mean_deg, p.hollow_angle_sd_deg) * kDeg;
        h.tan_theta = std::tan(th); h.sin_theta = std::sin(th); h.cos_theta = std::cos(th);
        h.tan_phi = std::tan(truncated_normal(rng_, p.friction_angle_mean_deg, p.friction_angle_sd_deg) * kDeg);
        h.cohesion_kpa = truncated_normal(rng_, p.cohesion_mean_kpa, p.cohesion_sd_kpa);
        h.gamma_d = truncated_normal(rng_, p.dry_unit_weight_mean_kn_m3, p.dry_unit_weight_sd_kn_m3);
        h.initial_depth_m = truncated_normal(rng_, p.initial_depth_mean_m, p.initial_depth_sd_m);
        if (!(th > 0.0 && h.gamma_d > 0.0)) continue;
        if (factor_of_safety(h, h.initial_depth_m, 0.0, root_cohesion_kpa(1.0e6, h.initial_depth_m)) > 1.0)
            props_.push_back(h);
    }

    // Cells, with exponential initial forest ages.
    std::exponential_distribution<double> age(1.0 / p.fire_point_recurrence_yr);
    for (int r = 0; r < p.grid_rows; ++r)
        for (int c = 0; c < p.grid_cols; ++c)
        {
            if (!p.cell_mask.empty() && !p.cell_mask[static_cast<std::size_t>(r) * p.grid_cols + c]) continue;
            Cell cell;
            cell.row = r; cell.col = c;
            cell.age = std::floor(age(rng_));
            cell.area.resize(100);
            for (int s = 0; s < 100; ++s) cell.area[s] = area_from_depth(props_[s].initial_depth_m);
            cells_.push_back(std::move(cell));
        }
    if (cells_.empty()) throw std::invalid_argument("BendaDunneSupply: no cells");
    delivered_.assign(cells_.size(), 0.0);

    // Ignition rate: N / (recurrence x expected burned cells per fire); fire
    // size in cells = max(1, round(S)) capped at N, S exponential.
    const int N = static_cast<int>(cells_.size());
    const double mu = p.mean_fire_size_km2;
    double e_reached = 0.0;
    for (int k = 1; k <= N; ++k)
    {
        const double lo = k == 1 ? 0.0 : k - 0.5;
        const double hi = k == N ? INFINITY : k + 0.5;
        const double prob = std::exp(-lo / mu) - (std::isfinite(hi) ? std::exp(-hi / mu) : 0.0);
        e_reached += k * prob;
    }
    ignition_rate_ = N / (p.fire_point_recurrence_yr * e_reached * (1.0 - p.unburned_fraction));
}

double BendaDunneSupply::depth_from_area(double v) const
{
    const double wb = p_.scar_bottom_width_m;
    return 0.5 * tan_psi_ * (std::sqrt(wb * wb + 4.0 * cot_psi_ * v) - wb);
}

double BendaDunneSupply::area_from_depth(double z) const
{
    return z * (p_.scar_bottom_width_m + z * cot_psi_);
}

double BendaDunneSupply::hollow_depth_m(int cell, int slot) const
{
    return depth_from_area(cells_[cell].area[slot]);
}

double BendaDunneSupply::root_fraction(double r) const
{
    const double D = std::exp(-p_.decay_k * std::pow(std::max(r, 0.0), p_.decay_n));
    const double R = 1.0 / (p_.regrowth_a + p_.regrowth_b * std::exp(-p_.regrowth_f * r)) + p_.regrowth_c;
    return std::clamp(D + R, 0.0, 1.0);
}

double BendaDunneSupply::root_cohesion_kpa(double r, double z) const
{
    const double mvrc = p_.vertical_root_share * p_.total_root_cohesion_kpa;
    const double mlrc = (1.0 - p_.vertical_root_share) * p_.total_root_cohesion_kpa;
    return root_fraction(r) * (mvrc * std::exp(-p_.vertical_root_decay_per_m * z) + mlrc);
}

double BendaDunneSupply::saturated_ratio(const HollowProps& h, double z, double I, double T) const
{
    if (!(z > 0.0)) return 0.0;
    const double K = p_.hydraulic_conductivity_m_hr, R = p_.hollow_cone_radius_m, x = p_.stability_radial_distance_m;
    const double xs = K * h.sin_theta * h.cos_theta * T / p_.drainable_porosity;
    const double xe = std::min(x, xs);
    const double H = I * xe * (R - 0.5 * xe) / (K * h.sin_theta * (R - x));
    const double hv = H / h.cos_theta;
    return std::min(hv / z, 1.0);
}

double BendaDunneSupply::factor_of_safety(const HollowProps& h, double z, double M, double root) const
{
    const double gm = h.gamma_d + p_.moist_volumetric_water * gamma_w_;
    const double gs = h.gamma_d + p_.porosity * gamma_w_;
    const double T = p_.tree_surcharge_kpa;
    const double c2 = h.cos_theta * h.cos_theta;
    const double num = h.cohesion_kpa + root
                       + ((M * gs + (1.0 - M) * gm - M * gamma_w_) * z * c2 + T * h.cos_theta) * h.tan_phi;
    const double den = (M * gs + (1.0 - M) * gm) * z * h.sin_theta * h.cos_theta + T * h.sin_theta;
    return den > 0.0 ? num / den : INFINITY;
}

double BendaDunneSupply::flammability(double age) const
{
    if (age < 20.0) return p_.flammability_under_20_yr;
    if (age < 50.0) return p_.flammability_20_50_yr;
    if (age <= 150.0) return p_.flammability_50_150_yr;
    return p_.flammability_over_150_yr;
}

double BendaDunneSupply::total_channel_store_m3() const
{
    double s = 0.0;
    for (const Cell& c : cells_)
    {
        for (double v : c.first) s += v;
        for (double v : c.second) s += v;
    }
    return s;
}

void BendaDunneSupply::fires_this_year()
{
    std::poisson_distribution<int> nfires(ignition_rate_);
    const int nf = nfires(rng_);
    const int N = static_cast<int>(cells_.size());
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::exponential_distribution<double> size(1.0 / p_.mean_fire_size_km2);
    for (int f = 0; f < nf; ++f)
    {
        std::vector<double> w(cells_.size());
        for (int i = 0; i < N; ++i) w[i] = flammability(cells_[i].age);
        std::discrete_distribution<int> pick(w.begin(), w.end());
        const int start = pick(rng_);
        const int reach = std::min(N, std::max(1, static_cast<int>(std::lround(size(rng_)))));
        // Nearest cells first; ties broken at random.
        std::vector<std::pair<double, int>> order(cells_.size());
        for (int i = 0; i < N; ++i)
        {
            const double dr = cells_[i].row - cells_[start].row, dc = cells_[i].col - cells_[start].col;
            order[i] = {dr * dr + dc * dc + 1.0e-3 * u(rng_), i};
        }
        std::partial_sort(order.begin(), order.begin() + reach, order.end());
        int burned = 0;
        for (int k = 0; k < reach; ++k)
            if (k == 0 || u(rng_) >= p_.unburned_fraction)
            {
                cells_[order[k].second].age = 0.0;
                ++burned;
            }
        fires_.push_back({year_, start, reach, burned});
    }
}

void BendaDunneSupply::route(Cell& c, int ci, int slot)
{
    const double vol = p_.landslide_volume_m3;
    const int ch = slot_channel_[slot];
    switch (slot_path_[slot])
    {
    case HollowPathway::landslide_to_first: c.first[ch] += vol; slide_in_ += vol; break;
    case HollowPathway::landslide_to_second: c.second[ch] += vol; slide_in_ += vol; break;
    case HollowPathway::landslide_to_third: delivered_[ci] += vol; break;
    default:
    {
        DebrisFlow d{year_, ci, ch, -1, c.first[ch], 0.0, false};
        c.first[ch] = 0.0;
        const int so = bd_second_order_of_first(ch);
        if (slot_path_[slot] == HollowPathway::debris_flow_first_to_second)
        {
            // Deposited in the second-order channel: the scour moves between
            // stores; only the landslide is new to the channels.
            d.volume_m3 = vol + d.scour_m3;
            c.second[so] += d.volume_m3;
            slide_in_ += vol;
            d.second_order = so;
        }
        else
        {
            scoured_ += d.scour_m3;
            if (slot_path_[slot] == HollowPathway::debris_flow_first_second_to_third)
            {
                d.second_order = so;
                d.scour_m3 += c.second[so];
                scoured_ += c.second[so];
                c.second[so] = 0.0;
            }
            d.volume_m3 = vol + d.scour_m3;
            d.to_third = true;
            delivered_[ci] += d.volume_m3;
        }
        debris_flows_.push_back(d);
    }
    }
}

void BendaDunneSupply::step()
{
    std::fill(delivered_.begin(), delivered_.end(), 0.0);
    fires_this_year();

    const double net = 2.0 * p_.channel_creep_m2_yr * (1.0 - p_.fluvial_removal_fraction);
    for (Cell& c : cells_)
    {
        for (double& a : c.area) a += p_.hollow_fill_rate_m2_yr;
        for (double& v : c.first) v += net * p_.first_order_length_m;
        for (double& v : c.second) v += net * p_.second_order_length_m;
        creep_in_ += net * (10.0 * p_.first_order_length_m + 3.0 * p_.second_order_length_m);
    }

    // The year's largest storm (by rain depth), the same over the basin.
    std::exponential_distribution<double> intensity(1.0 / (p_.mean_storm_intensity_mm_hr * 1.0e-3));
    std::exponential_distribution<double> duration(1.0 / p_.mean_storm_duration_hr);
    double I = 0.0, T = 0.0, depth = -1.0;
    for (int s = 0; s < p_.storms_per_year; ++s)
    {
        const double i = intensity(rng_), t = duration(rng_);
        if (i * t > depth) { depth = i * t; I = i; T = t; }
    }

    for (int ci = 0; ci < static_cast<int>(cells_.size()); ++ci)
    {
        Cell& c = cells_[ci];
        for (int s = 0; s < 100; ++s)
        {
            const HollowProps& h = props_[s];
            const double z = depth_from_area(c.area[s]);
            if (!(z > 0.0) || z < p_.min_failure_depth_m) continue;
            const double M = saturated_ratio(h, z, I, T);
            if (factor_of_safety(h, z, M, root_cohesion_kpa(c.age, z)) < 1.0)
            {
                failures_.push_back({year_, ci, s, z, c.age, slot_path_[s]});
                c.area[s] = 0.0;
                route(c, ci, s);
            }
        }
    }
    for (Cell& c : cells_) c.age += 1.0;
    ++year_;
}

}  // namespace cosmo_storage
}  // namespace lsdtt
