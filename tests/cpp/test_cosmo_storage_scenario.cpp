// test_cosmo_storage_scenario.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Scenario layer of the cosmogenic sand-storage tracer: three runs, signals,
// sample-point inversion, network profiles. The test network carries REAL
// sources here: Stone production on the test DEM (synthetic georeference),
// steady-state concentrations at a uniform 0.1 mm/yr, quartz weight = erosion.
//
//   I   instantaneous run, steady uniform erosion, varying production: the
//       basinwide inversion returns the input erosion rate at six sample
//       points spread over the network, for Be-10 and C-14, within the
//       inversion round-trip tolerance (3e-3)                  (metamorphic)
//   F   identical forcing: the flood variates used by two full runs that
//       differ in storage parameters (target fill 0.5 / 0.3) are bitwise
//       identical, and equal the stateless forcing evaluated on its own;
//       per-link floods likewise                                (metamorphic)
//   Z   no floods: the storage signal is exactly zero at every channel pixel,
//       in both views; infinite virtual velocity: the transit signal is
//       exactly zero                                            (metamorphic)
//   P   profile: the trunk starts at the largest outlet at distance 0, drainage
//       area falls and distance rises upstream; confluence rows have two or
//       more channel donors; detection flags agree with the limits (property)
//   C   characterisation (printed): outlet transit and storage signals,
//       apparent erosion-rate bias at the sample points, P_store / P_source
//       along the trunk, and how much of the trunk is below detection
//
// Usage: lsdtt-test-cosmo-storage-scenario <crn_parameters.nc>
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "../../src/core/lsdtt_vector_utils.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_active_layer_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_detectability_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_reach_capacity_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_scenario_cpu.hpp"
#include "../../src/cpu/lsdtt_crn_parameters.hpp"
#include "cosmo_storage_test_network.hpp"

using namespace lsdtt;
using namespace lsdtt::cosmo_storage;

namespace
{

int g_checks = 0, g_failures = 0;

void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok) { ++g_failures; std::cerr << "FAIL: " << what << "\n"; }
}

lsdtt_raster_cpu uniform(const lsdtt_raster_cpu& like, float v)
{
    const lsdtt_raster_meta& m = like.get_meta();
    lsdtt_array2d<float> d(m.n_rows, m.n_cols, v);
    lsdtt_array2d_u8 k = like.get_mask_array();
    return lsdtt_raster_cpu(std::move(d), std::move(k), m);
}

}  // namespace

int main(int argc, char* argv[])
{
    if (argc < 2)
    {
        std::cerr << "Usage: lsdtt-test-cosmo-storage-scenario <crn_parameters.nc>\n";
        return 2;
    }
    try
    {
        const CrnNcData nc = lsdtt_crn_parameters::load_nc_data(argv[1]);
        auto tc = cosmo_storage_test::build(false);
        const lsdtt_raster_meta& meta = tc.dem.get_meta();
        const std::int64_t n = static_cast<std::int64_t>(meta.n_rows) * meta.n_cols;

        // ---- real sources ---------------------------------------------------
        const double eps = 0.1 * 0.1 * 2.65;   // 0.1 mm/yr, g cm^-2 yr^-1
        const std::string scheme = "BraucherBorchers";
        const lsdtt_raster_cpu prod = calculate_production_raster(tc.dem, nc, 0.0);
        const lsdtt_raster_cpu ero = uniform(tc.dem, static_cast<float>(eps));
        const lsdtt_raster_cpu one = uniform(tc.dem, 1.0f), zero = uniform(tc.dem, 0.0f);
        MultiNuclideRasters conc{
            calculate_crn_concentration_raster_whole("Be10", scheme, ero, prod, one, zero, zero),
            calculate_crn_concentration_raster_whole("Al26", scheme, ero, prod, one, zero, zero),
            calculate_crn_concentration_raster_whole("C14", scheme, ero, prod, one, zero, zero)};
        tc.sources = build_network_sources(conc, ero, WeightKind::erosion_eff, ero);

        // Per-link production at each link's outlet pixel, same atmosphere and
        // scaling as the raster (Stone).
        const lsdtt_coordinate_transform to_wgs84 = lsdtt_coordinate_transform::from_epsg(meta.crs_wkt, 4326);
        const double xc = meta.x_min + 0.5 * meta.n_cols * meta.cell_size;
        const double yc = meta.y_min + 0.5 * meta.n_rows * meta.cell_size;
        lsdtt_xy ll = to_wgs84.transform_xy(xc, yc);
        if (std::fabs(ll.y) > 90.0) std::swap(ll.x, ll.y);   // x = longitude, y = latitude
        std::cout << "test DEM centre: lat " << ll.y << ", lon " << ll.x << "\n";

        StorageNetwork probe(*tc.flow, *tc.junctions, tc.sources);
        const std::int32_t max_link = probe.links().back();
        std::vector<std::array<PathwayProduction, kNuclides>> link_prod(static_cast<std::size_t>(max_link + 1));
        std::vector<double> p_store(static_cast<std::size_t>(max_link + 1), 0.0);
        ProductionChoice choice;
        choice.muon_scheme = scheme;
        for (std::int32_t l : probe.links())
        {
            const std::int64_t k = probe.link_pixels(l).back();
            SiteSpec s;
            s.latitude_deg = ll.y; s.longitude_deg = ll.x;
            s.elevation_m = tc.dem.get_data_array().data()[k];
            const SiteProduction sp = build_site_production(s, choice, nc);
            link_prod[l] = {sp.of(Nuclide::Be10), sp.of(Nuclide::Al26), sp.of(Nuclide::C14)};
            p_store[l] = prod.get_data()[static_cast<std::size_t>(k)];
        }
        // Quartz-weighted mean source scaling upstream of every pixel.
        const lsdtt_raster_cpu pbar = calculate_accumulated_crn_raster(prod, ero, *tc.flow);
        std::vector<double> p_source(static_cast<std::size_t>(n), 0.0);
        for (std::int64_t k = 0; k < n; ++k)
            if (pbar.get_mask_array().data()[k]) p_source[k] = pbar.get_data()[static_cast<std::size_t>(k)];

        // Sample points: channel pixels at area quantiles.
        std::vector<std::int64_t> chan(probe.channel_order());
        std::sort(chan.begin(), chan.end(),
                  [&](std::int64_t a, std::int64_t b) { return tc.drainage_area_m2[a] < tc.drainage_area_m2[b]; });
        std::vector<std::int64_t> samples;
        for (double q : {0.3, 0.5, 0.7, 0.9, 0.97, 1.0})
            samples.push_back(chan[std::min(chan.size() - 1, static_cast<std::size_t>(q * (chan.size() - 1)))]);

        InversionInputs inv;
        inv.muon_scheme = scheme;
        inv.production = {&prod, nullptr, &prod};
        inv.topo_shield = &one; inv.snow_shield = &zero; inv.self_shield = &zero;
        inv.flow = tc.flow.get();

        ThreeRunParams tp;
        tp.spin_up_yr = 3000;
        tp.report_yr = 5000;

        // ---- I: inversion of the instantaneous run -------------------------------
        {
            ThreeRunResult r;
            for (int c = 0; c < kNuclides; ++c)
            {
                r.conc[kInstantaneous][c].assign(static_cast<std::size_t>(n), NAN);
                for (std::int64_t k : probe.channel_order())
                    r.conc[kInstantaneous][c][k] = probe.instantaneous()[k].concentration(c);
                r.conc[kReference][c] = r.conc[kFull][c] = r.conc[kInstantaneous][c];
            }
            const auto res = invert_at_samples(r, samples, inv);
            double worst = 0.0;
            for (const auto& s : res)
                for (int c : {0, 2}) worst = std::max(worst, std::fabs(s.eff_erate[kInstantaneous][c] / eps - 1.0));
            std::cout << "I: worst relative inversion error at " << samples.size() << " samples: " << worst << "\n";
            check(worst < 3e-3, "I inversion of the instantaneous run returns the input erosion rate");
        }

        // ---- F: identical forcing -------------------------------------------------
        for (bool basin : {true, false})
        {
            std::vector<double> logs[2];
            int i = 0;
            for (double target : {0.5, 0.3})
            {
                StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
                ReachCapacityParams rp;
                rp.target_fill_fraction = target;
                rp.basin_wide_floods = basin;
                ReachCapacityModel m(net, tc.sources, tc.drainage_area_m2, tc.flow_length_m, link_prod, rp);
                m.set_flood_log(&logs[i++]);
                for (int y = 0; y < 300; ++y) net.run_year(y, &m);
            }
            check(!logs[0].empty() && logs[0] == logs[1],
                  std::string("F flood variates identical across runs (") + (basin ? "basin" : "link") + ")");
            // Equal to the stateless forcing evaluated alone.
            StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
            ReachCapacityParams rp;
            rp.basin_wide_floods = basin;
            ReachCapacityModel m(net, tc.sources, tc.drainage_area_m2, tc.flow_length_m, link_prod, rp);
            std::vector<double> expect;
            for (int y = 0; y < 300; ++y)
                for (std::int64_t k : net.channel_order())
                    if (net.is_link_outlet(k) && m.floor_area_m2(net.link_of(k)) > 0.0)
                        expect.push_back(m.forcing().variate(y, net.link_of(k)));
            check(expect == logs[0], std::string("F forcing equals the stateless stream (") + (basin ? "basin" : "link") + ")");
        }

        // ---- Z: zero signals ----------------------------------------------------------
        {
            StorageNetwork in(*tc.flow, *tc.junctions, tc.sources), rn(*tc.flow, *tc.junctions, tc.sources), fn(*tc.flow, *tc.junctions, tc.sources);
            ActiveLayerParams ap;
            ActiveLayerModel ar(rn, tc.flow_length_m, link_prod, ap), af(fn, tc.flow_length_m, link_prod, ap);
            ReachCapacityParams rp;
            rp.flood_anchor_return_period_1_yr = 1.0e12;
            rp.flood_anchor_return_period_2_yr = 2.0e12;
            ReachCapacityModel rc(fn, tc.sources, tc.drainage_area_m2, tc.flow_length_m, link_prod, rp);
            CompositeStorageModel full({&af, &rc});
            ThreeRunParams zp; zp.spin_up_yr = 50; zp.report_yr = 50;
            const ThreeRunResult r = run_three(in, rn, ar, fn, full, zp);
            const Signals s = compute_signals(r);
            bool ok = true;
            for (std::int64_t k : rn.channel_order())
                ok = ok && s.storage[0][k] == 0.0 && s.storage[2][k] == 0.0 && s.storage_c14_be10[k] == 0.0
                     && r.stored_fraction[k] == 0.0;
            check(ok, "Z no floods: storage signal exactly zero at every channel pixel");

            StorageNetwork in2(*tc.flow, *tc.junctions, tc.sources), rn2(*tc.flow, *tc.junctions, tc.sources), fn2(*tc.flow, *tc.junctions, tc.sources);
            ap.virtual_velocity_m_yr = INFINITY;
            ActiveLayerModel ar2(rn2, tc.flow_length_m, link_prod, ap), af2(fn2, tc.flow_length_m, link_prod, ap);
            const Signals s2 = compute_signals(run_three(in2, rn2, ar2, fn2, af2, zp));
            ok = true;
            for (std::int64_t k : rn2.channel_order())
                ok = ok && s2.transit[0][k] == 0.0 && s2.transit_c14_be10[k] == 0.0;
            check(ok, "Z infinite virtual velocity: transit signal exactly zero");
        }

        // ---- full scenario: P and C -------------------------------------------------
        {
            StorageNetwork in(*tc.flow, *tc.junctions, tc.sources), rn(*tc.flow, *tc.junctions, tc.sources), fn(*tc.flow, *tc.junctions, tc.sources);
            ActiveLayerParams ap;
            ActiveLayerModel ar(rn, tc.flow_length_m, link_prod, ap), af(fn, tc.flow_length_m, link_prod, ap);
            ar.initialise_at_instantaneous(rn);
            af.initialise_at_instantaneous(fn);
            ReachCapacityParams rp;
            ReachCapacityModel rc(fn, tc.sources, tc.drainage_area_m2, tc.flow_length_m, link_prod, rp);
            CompositeStorageModel full({&af, &rc});
            const ThreeRunResult r = run_three(in, rn, ar, fn, full, tp);
            const Signals s = compute_signals(r);
            DetectionLimits lim;
            const auto prof = network_profile(fn, r, s, tc.drainage_area_m2, tc.flow_length_m, p_source, p_store, lim);

            // P
            bool ok = !prof.empty() && prof.front().on_trunk && prof.front().distance_from_outlet_m == 0.0
                      && fn.receiver(prof.front().node) < 0;
            std::size_t n_trunk = 0, trunk_below = 0;
            double pr_min = 1e300, pr_max = -1e300;
            for (std::size_t i = 0; i < prof.size(); ++i)
            {
                const ProfileRow& p = prof[i];
                if (p.on_trunk)
                {
                    ++n_trunk;
                    if (i > 0 && prof[i - 1].on_trunk)
                        ok = ok && p.drainage_area_m2 < prof[i - 1].drainage_area_m2
                             && p.distance_from_outlet_m > prof[i - 1].distance_from_outlet_m;
                    if (p.be10_below_limit && p.ratio_below_limit) ++trunk_below;
                    pr_min = std::min(pr_min, p.p_store_over_p_source);
                    pr_max = std::max(pr_max, p.p_store_over_p_source);
                }
                ok = ok && (p.be10_below_limit == (std::fabs(p.storage_be10) < lim.be10()))
                     && (p.ratio_below_limit == (std::fabs(p.storage_c14_be10) < lim.c14_be10()));
            }
            int bad_conf = 0;
            for (const ProfileRow& p : prof)
                if (p.confluence)
                {
                    int d = 0;
                    for (std::int64_t k : fn.channel_order()) d += fn.receiver(k) == p.node;
                    bad_conf += d < 2;
                }
            check(ok, "P trunk ordered from the outlet, flags agree with the limits");
            check(bad_conf == 0, "P confluence rows have two or more channel donors");

            // C (printed, with the per-pixel active bed for comparison)
            const std::int64_t o = prof.front().node;
            std::cout << std::setprecision(4)
                      << "C: outlet (" << tc.drainage_area_m2[o] / 1e6 << " km2), 0.1 mm/yr:\n"
                      << "   stored fraction " << r.stored_fraction[o] << "\n"
                      << "   transit Be-10 " << 100 * s.transit[0][o] << " %, C-14/Be-10 "
                      << 100 * s.transit_c14_be10[o] << " %\n"
                      << "   storage Be-10 " << 100 * s.storage[0][o] << " %, C-14 " << 100 * s.storage[2][o]
                      << " %, C-14/Be-10 " << 100 * s.storage_c14_be10[o] << " %\n"
                      << "   trunk rows " << n_trunk << ", below both limits " << trunk_below
                      << "; P_store/P_source on the trunk " << pr_min << " .. " << pr_max << "\n";
            {
                // The same scenario with the per-pixel active bed (printed).
                StorageNetwork in2(*tc.flow, *tc.junctions, tc.sources), rn2 = in2, fn2 = in2;
                ActiveLayerParams ap2; ap2.resolution = ActiveLayerParams::Resolution::pixel;
                ActiveLayerModel ar2(rn2, tc.flow_length_m, link_prod, ap2), af2(fn2, tc.flow_length_m, link_prod, ap2);
                ar2.initialise_at_instantaneous(rn2);
                af2.initialise_at_instantaneous(fn2);
                ReachCapacityModel rc2(fn2, tc.sources, tc.drainage_area_m2, tc.flow_length_m, link_prod, rp);
                CompositeStorageModel full2({&af2, &rc2});
                const ThreeRunResult r2 = run_three(in2, rn2, ar2, fn2, full2, tp);
                const Signals s2 = compute_signals(r2);
                std::cout << "   (per-pixel active bed: stored fraction " << r2.stored_fraction[o]
                          << "; transit Be-10 " << 100 * s2.transit[0][o] << " %, C-14/Be-10 "
                          << 100 * s2.transit_c14_be10[o] << " %; storage Be-10 " << 100 * s2.storage[0][o]
                          << " %, C-14 " << 100 * s2.storage[2][o] << " %, C-14/Be-10 "
                          << 100 * s2.storage_c14_be10[o] << " %)\n";
            }
            const auto res = invert_at_samples(r, samples, inv);
            std::cout << "   apparent erosion rate / true at samples (Be-10: inst, ref, full | C-14: inst, ref, full):\n";
            for (const auto& x : res)
            {
                std::cout << "     " << std::setw(7) << tc.drainage_area_m2[x.node] / 1e6 << " km2:";
                for (int c : {0, 2})
                {
                    for (int run = 0; run < kRuns; ++run) std::cout << " " << std::setw(7) << x.eff_erate[run][c] / eps;
                    std::cout << (c == 0 ? "  |" : "");
                }
                std::cout << "\n";
            }
            bool finite = true;
            for (const auto& x : res)
                for (int run = 0; run < kRuns; ++run)
                    finite = finite && std::isfinite(x.eff_erate[run][0]) && std::isfinite(x.eff_erate[run][2]);
            check(finite, "C every sample inverts in every run");
        }
    }
    catch (const std::exception& e)
    {
        std::cerr << "FAIL: unexpected exception: " << e.what() << "\n";
        return 1;
    }
    std::cout << g_checks << " checks, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}
