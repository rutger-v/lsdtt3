// lsdtt_cosmo_storage_scenario_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header.

#include "lsdtt_cosmo_storage_scenario_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "../core/lsdtt_vector_utils.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

namespace
{
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
const char* kNuclideNames[kNuclides] = {"Be10", "Al26", "C14"};

double rel(double a, double b)
{
    return (std::isfinite(a) && std::isfinite(b) && b != 0.0) ? a / b - 1.0 : kNaN;
}
}  // namespace

ThreeRunResult run_three(StorageNetwork& inst_net,
                         StorageNetwork& ref_net, StorageModel& ref_model,
                         StorageNetwork& full_net, StorageModel& full_model,
                         const ThreeRunParams& p)
{
    if (p.spin_up_yr < 0 || p.report_yr <= 0)
        throw std::invalid_argument("run_three: spin-up must be >= 0 and the report window > 0");
    if (ref_net.n_pixels() != full_net.n_pixels() || inst_net.n_pixels() != full_net.n_pixels()
        || ref_net.channel_order() != full_net.channel_order()
        || inst_net.channel_order() != full_net.channel_order())
        throw std::invalid_argument("run_three: the two networks differ");
    // Same stepping in all three runs, so equal runs are equal bit for bit.
    if (ref_model.acts_on_pixels() || full_model.acts_on_pixels())
    {
        inst_net.use_pixel_stepping();
        ref_net.use_pixel_stepping();
        full_net.use_pixel_stepping();
    }

    for (int y = 0; y < p.spin_up_yr; ++y)
    {
        const double t = p.t_start + y;
        inst_net.run_year(t, nullptr);
        ref_net.run_year(t, &ref_model);
        full_net.run_year(t, &full_model);
    }
    inst_net.reset_report();
    ref_net.reset_report();
    full_net.reset_report();
    ThreeRunResult r;
    const std::size_t ns = p.series_nodes.size();
    for (int run = 0; run < kRuns; ++run)
    {
        r.series[run].assign(ns, {});
        for (auto& v : r.series[run]) v.reserve(static_cast<std::size_t>(p.report_yr));
    }
    for (std::int64_t k : p.series_nodes)
        if (k < 0 || k >= full_net.n_pixels())
            throw std::invalid_argument("run_three: series node outside the grid");
    for (int y = 0; y < p.report_yr; ++y)
    {
        const double t = p.t_start + p.spin_up_yr + y;
        inst_net.run_year(t, nullptr);
        ref_net.run_year(t, &ref_model);
        full_net.run_year(t, &full_model);
        for (std::size_t k = 0; k < ns; ++k)
        {
            r.series[kInstantaneous][k].push_back(inst_net.last_flux(p.series_nodes[k]));
            r.series[kReference][k].push_back(ref_net.last_flux(p.series_nodes[k]));
            r.series[kFull][k].push_back(full_net.last_flux(p.series_nodes[k]));
        }
    }

    r.report_years = p.report_yr;
    for (int c = 0; c < kNuclides; ++c)
    {
        r.conc[kInstantaneous][c] = inst_net.reported_concentration(c);
        r.conc[kReference][c] = ref_net.reported_concentration(c);
        r.conc[kFull][c] = full_net.reported_concentration(c);
    }
    r.stored_fraction = full_net.reported_stored_fraction();
    r.bulk_per_year = full_net.reported_bulk_per_year();
    return r;
}

std::vector<double> single_sample_concentrations(const std::vector<Flux>& series, int w, int nuclide)
{
    if (w < 1 || static_cast<std::size_t>(w) > series.size())
        throw std::invalid_argument("single_sample_concentrations: window must be in [1, series length]");
    if (nuclide < 0 || nuclide >= kNuclides)
        throw std::invalid_argument("single_sample_concentrations: bad nuclide");
    std::vector<double> out;
    out.reserve(series.size() - static_cast<std::size_t>(w) + 1);
    // Each window summed afresh (no running sums), so the last window is the
    // same sum, in the same order, as a sum over those years.
    for (std::size_t y = static_cast<std::size_t>(w) - 1; y < series.size(); ++y)
    {
        double a = 0.0, wt = 0.0;
        for (std::size_t j = y + 1 - static_cast<std::size_t>(w); j <= y; ++j)
        {
            a += series[j].atoms[static_cast<std::size_t>(nuclide)];
            wt += series[j].weight;
        }
        out.push_back(wt > 0.0 ? a / wt : kNaN);
    }
    return out;
}

Signals compute_signals(const ThreeRunResult& r)
{
    Signals s;
    const std::size_t n = r.conc[kFull][0].size();
    for (int c = 0; c < kNuclides; ++c)
    {
        s.transit[c].assign(n, kNaN);
        s.storage[c].assign(n, kNaN);
    }
    s.transit_c14_be10.assign(n, kNaN);
    s.storage_c14_be10.assign(n, kNaN);
    s.transit_al26_be10.assign(n, kNaN);
    s.storage_al26_be10.assign(n, kNaN);
    auto ratio = [&](int run, int c, std::size_t k) {
        const double be = r.conc[run][0][k];
        return be > 0.0 ? r.conc[run][c][k] / be : kNaN;
    };
    for (std::size_t k = 0; k < n; ++k)
    {
        for (int c = 0; c < kNuclides; ++c)
        {
            s.transit[c][k] = rel(r.conc[kReference][c][k], r.conc[kInstantaneous][c][k]);
            s.storage[c][k] = rel(r.conc[kFull][c][k], r.conc[kReference][c][k]);
        }
        s.transit_c14_be10[k] = rel(ratio(kReference, 2, k), ratio(kInstantaneous, 2, k));
        s.storage_c14_be10[k] = rel(ratio(kFull, 2, k), ratio(kReference, 2, k));
        s.transit_al26_be10[k] = rel(ratio(kReference, 1, k), ratio(kInstantaneous, 1, k));
        s.storage_al26_be10[k] = rel(ratio(kFull, 1, k), ratio(kReference, 1, k));
    }
    return s;
}

double DetectionLimits::c14_be10() const
{
    return std::hypot(be10_relative_uncertainty, c14_relative_uncertainty) + detection_buffer;
}

std::vector<SampleInversion> invert_at_samples(const ThreeRunResult& r,
                                               const std::vector<std::int64_t>& nodes,
                                               const InversionInputs& in)
{
    if (!in.flow || !in.topo_shield || !in.snow_shield || !in.self_shield)
        throw std::invalid_argument("invert_at_samples: flow and shielding rasters are required");
    std::vector<SampleInversion> out;
    out.reserve(nodes.size());
    for (std::int64_t node : nodes)
    {
        SampleInversion s;
        s.node = node;
        for (int run = 0; run < kRuns; ++run)
            for (int c = 0; c < kNuclides; ++c)
            {
                s.eff_erate[run][c] = kNaN;
                const double conc = r.conc[run][c].at(static_cast<std::size_t>(node));
                if (!in.production[c] || !(conc > 0.0)) continue;
                double predicted = 0.0;
                s.eff_erate[run][c] = calculate_eff_erate_from_conc(
                    conc, kNuclideNames[c], in.muon_scheme, *in.production[c], *in.topo_shield,
                    *in.snow_shield, *in.self_shield, *in.flow, node, predicted, in.emulator);
            }
        out.push_back(s);
    }
    return out;
}

std::vector<ProfileRow> network_profile(const StorageNetwork& net,
                                        const ThreeRunResult& r,
                                        const Signals& s,
                                        const std::vector<double>& area,
                                        const std::vector<double>& flow_length_m,
                                        const std::vector<double>& p_source_mean,
                                        const std::vector<double>& p_store_by_link,
                                        const DetectionLimits& limits)
{
    const std::int64_t n = net.n_pixels();
    // Channel donors of each channel pixel.
    std::vector<int> n_donors(static_cast<std::size_t>(n), 0);
    std::vector<std::int64_t> biggest_donor(static_cast<std::size_t>(n), -1);
    std::int64_t outlet = -1;
    for (std::int64_t k : net.channel_order())
    {
        const std::int64_t rcv = net.receiver(k);
        if (rcv >= 0)
        {
            ++n_donors[rcv];
            if (biggest_donor[rcv] < 0 || area[k] > area[biggest_donor[rcv]]) biggest_donor[rcv] = k;
        }
        else if (outlet < 0 || area[k] > area[outlet])
            outlet = k;
    }
    auto row = [&](std::int64_t k) {
        ProfileRow p;
        p.node = k;
        p.confluence = n_donors[k] >= 2;
        p.drainage_area_m2 = area[k];
        p.distance_from_outlet_m = kNaN;
        p.stored_fraction = r.stored_fraction[k];
        p.storage_be10 = s.storage[0][k];
        p.storage_c14_be10 = s.storage_c14_be10[k];
        p.transit_be10 = s.transit[0][k];
        p.transit_c14_be10 = s.transit_c14_be10[k];
        const std::int32_t l = net.link_of(k);
        p.p_store_over_p_source =
            (!p_source_mean.empty() && !p_store_by_link.empty() && l >= 0 && p_source_mean[k] > 0.0)
                ? p_store_by_link[static_cast<std::size_t>(l)] / p_source_mean[k]
                : kNaN;
        p.be10_below_limit = !(std::fabs(p.storage_be10) >= limits.be10());
        p.ratio_below_limit = !(std::fabs(p.storage_c14_be10) >= limits.c14_be10());
        return p;
    };

    std::vector<ProfileRow> rows;
    std::vector<std::uint8_t> on_trunk(static_cast<std::size_t>(n), 0);
    // Trunk: from the largest outlet upstream along the largest donor.
    double dist = 0.0;
    for (std::int64_t k = outlet; k >= 0; k = biggest_donor[k])
    {
        ProfileRow p = row(k);
        p.on_trunk = true;
        p.distance_from_outlet_m = dist;
        rows.push_back(p);
        on_trunk[k] = 1;
        const std::int64_t up = biggest_donor[k];
        if (up >= 0) dist += flow_length_m[up];
    }
    // Confluences off the trunk.
    for (std::int64_t k : net.channel_order())
        if (n_donors[k] >= 2 && !on_trunk[k]) rows.push_back(row(k));
    return rows;
}

std::vector<std::array<PathwayProduction, kNuclides>> build_link_production(
    const StorageNetwork& net,
    const lsdtt_raster_cpu& dem,
    const lsdtt_raster_cpu* topo_shield,
    const ProductionChoice& choice,
    const CrnNcData& nc,
    std::vector<double>* p_store_scaling)
{
    const lsdtt_raster_meta& m = dem.get_meta();
    if (static_cast<std::int64_t>(m.n_rows) * m.n_cols != net.n_pixels())
        throw std::invalid_argument("build_link_production: DEM and network differ in size");
    const lsdtt_coordinate_transform to_wgs84 = lsdtt_coordinate_transform::from_epsg(m.crs_wkt, 4326);
    const std::int32_t max_link = net.links().empty() ? -1 : net.links().back();
    std::vector<std::array<PathwayProduction, kNuclides>> out(static_cast<std::size_t>(max_link + 1));
    if (p_store_scaling) p_store_scaling->assign(out.size(), kNaN);
    for (std::int32_t l : net.links())
    {
        const std::int64_t k = net.link_pixels(l).back();
        const int row = static_cast<int>(k / m.n_cols), col = static_cast<int>(k % m.n_cols);
        const lsdtt_lonlat ll = cell_center_to_lonlat(m, row, col, to_wgs84);
        SiteSpec s;
        s.latitude_deg = ll.latitude;
        s.longitude_deg = ll.longitude;
        s.elevation_m = dem.get_data_array()(row, col);
        if (topo_shield && topo_shield->get_mask_array()(row, col))
            s.topo_shielding = topo_shield->get_data_array()(row, col);
        const SiteProduction sp = build_site_production(s, choice, nc);
        out[l] = {sp.of(Nuclide::Be10), sp.of(Nuclide::Al26), sp.of(Nuclide::C14)};
        if (p_store_scaling) (*p_store_scaling)[l] = sp.scaling[0] * s.topo_shielding;
    }
    return out;
}

std::vector<std::array<PathwayProduction, kNuclides>> build_hollow_production(
    const HollowSet& set,
    const lsdtt_raster_cpu& dem,
    const lsdtt_raster_cpu* topo_shield,
    const ProductionChoice& choice,
    const CrnNcData& nc)
{
    const lsdtt_raster_meta& m = dem.get_meta();
    if (topo_shield && (topo_shield->get_meta().n_rows != m.n_rows || topo_shield->get_meta().n_cols != m.n_cols))
        throw std::invalid_argument("build_hollow_production: shielding raster not on the DEM grid");
    const lsdtt_coordinate_transform to_wgs84 = lsdtt_coordinate_transform::from_epsg(m.crs_wkt, 4326);
    std::vector<std::array<PathwayProduction, kNuclides>> out;
    out.reserve(set.hollows.size());
    for (const Hollow& h : set.hollows)
    {
        const int row = static_cast<int>(h.head / m.n_cols), col = static_cast<int>(h.head % m.n_cols);
        const lsdtt_lonlat ll = cell_center_to_lonlat(m, row, col, to_wgs84);
        double zsum = 0.0, ssum = 0.0;
        long nz = 0, ns = 0;
        auto add = [&](std::int64_t k) {
            const int r = static_cast<int>(k / m.n_cols), c = static_cast<int>(k % m.n_cols);
            if (dem.get_mask_array()(r, c)) { zsum += dem.get_data_array()(r, c); ++nz; }
            if (topo_shield && topo_shield->get_mask_array()(r, c)) { ssum += topo_shield->get_data_array()(r, c); ++ns; }
        };
        if (h.patch.empty()) add(h.head);
        else for (std::int64_t k : h.patch) add(k);
        SiteSpec s;
        s.latitude_deg = ll.latitude;
        s.longitude_deg = ll.longitude;
        s.elevation_m = nz > 0 ? zsum / nz : dem.get_data_array()(row, col);
        if (ns > 0) s.topo_shielding = ssum / ns;
        const SiteProduction sp = build_site_production(s, choice, nc);
        out.push_back({sp.of(Nuclide::Be10), sp.of(Nuclide::Al26), sp.of(Nuclide::C14)});
    }
    return out;
}

std::vector<std::array<PathwayProduction, kNuclides>> build_grid_cell_production(
    const lsdtt_raster_cpu& dem,
    const lsdtt_raster_cpu* topo_shield,
    const ProductionChoice& choice,
    const CrnNcData& nc,
    double cell)
{
    const lsdtt_raster_meta& m = dem.get_meta();
    if (!(cell > 0.0)) throw std::invalid_argument("build_grid_cell_production: cell size must be positive");
    if (topo_shield && (topo_shield->get_meta().n_rows != m.n_rows || topo_shield->get_meta().n_cols != m.n_cols))
        throw std::invalid_argument("build_grid_cell_production: shielding raster not on the DEM grid");
    const double dx = m.cell_size;
    const int gr = std::max(1, static_cast<int>(std::ceil(m.n_rows * dx / cell - 1e-9)));
    const int gc = std::max(1, static_cast<int>(std::ceil(m.n_cols * dx / cell - 1e-9)));
    const std::size_t ng = static_cast<std::size_t>(gr) * gc;
    std::vector<double> zs(ng, 0.0), ss(ng, 0.0);
    std::vector<long> nz(ng, 0), ns(ng, 0);
    double zall = 0.0;
    long nall = 0;
    for (int r = 0; r < m.n_rows; ++r)
        for (int c = 0; c < m.n_cols; ++c)
        {
            const std::size_t g = static_cast<std::size_t>(std::min(gr - 1, static_cast<int>(r * dx / cell))) * gc
                                  + std::min(gc - 1, static_cast<int>(c * dx / cell));
            if (dem.get_mask_array()(r, c))
            {
                zs[g] += dem.get_data_array()(r, c); ++nz[g];
                zall += dem.get_data_array()(r, c); ++nall;
            }
            if (topo_shield && topo_shield->get_mask_array()(r, c)) { ss[g] += topo_shield->get_data_array()(r, c); ++ns[g]; }
        }
    const lsdtt_coordinate_transform to_wgs84 = lsdtt_coordinate_transform::from_epsg(m.crs_wkt, 4326);
    std::vector<std::array<PathwayProduction, kNuclides>> out(ng);
    for (int i = 0; i < gr; ++i)
        for (int j = 0; j < gc; ++j)
        {
            const std::size_t g = static_cast<std::size_t>(i) * gc + j;
            const int row = std::min(m.n_rows - 1, static_cast<int>(((i + 0.5) * cell) / dx));
            const int col = std::min(m.n_cols - 1, static_cast<int>(((j + 0.5) * cell) / dx));
            const lsdtt_lonlat ll = cell_center_to_lonlat(m, row, col, to_wgs84);
            SiteSpec s;
            s.latitude_deg = ll.latitude;
            s.longitude_deg = ll.longitude;
            s.elevation_m = nz[g] > 0 ? zs[g] / nz[g] : (nall > 0 ? zall / nall : 0.0);
            if (ns[g] > 0) s.topo_shielding = ss[g] / ns[g];
            const SiteProduction sp = build_site_production(s, choice, nc);
            out[g] = {sp.of(Nuclide::Be10), sp.of(Nuclide::Al26), sp.of(Nuclide::C14)};
        }
    return out;
}

}  // namespace cosmo_storage
}  // namespace lsdtt
