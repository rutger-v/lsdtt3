// test_cosmo_storage_network.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Network engine of the cosmogenic sand-storage tracer, on the shared test
// case (cosmo_storage_test_network.hpp) with a patch of nodata in the C-14
// concentration raster.
//
//   I   instantaneous accumulation = calculate_accumulated_crn_raster_multi,
//       bit for bit after the same float cast, at every pixel   (metamorphic)
//   Y   a model year with no storage model gives the instantaneous fluxes at
//       every channel pixel to 1e-12                            (metamorphic)
//   M   mixing is done in atoms: at every confluence the outgoing concentration
//       is the weight-averaged inflow, and at least one confluence shows that
//       averaging the C-14/Be-10 ratios would give a different answer
//                                                                (property)
//   D   a model that holds each link's output for one year and releases it
//       the next conserves mass and atoms: after the network has filled, the
//       annual flux equals the instantaneous flux                (property)
//   T   topology: every channel pixel has a link, every link has exactly one
//       outlet pixel, and its pixels are a receiver chain       (property)
//   Q   (T-V17) quartz in the sieve window: two lithologies with different
//       quartz fertility and different window fractions; the instantaneous
//       concentration at every channel pixel is the upslope mean weighted by
//       erosion x fertility x window fraction (brute-force sum over every
//       upslope pixel, 1e-12), and differs from the erosion-weighted mean;
//       a window fraction of exactly 1 changes nothing, bit for bit
//                                                       (property, metamorphic)
//
// Usage: lsdtt-test-cosmo-storage-network
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <string>
#include <vector>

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

bool close_rel(double a, double b, double tol)
{
    if (a == b) return true;
    const double s = std::max(std::fabs(a), std::fabs(b));
    return std::fabs(a - b) <= tol * s;
}

}  // namespace

int main()
{
    try
    {
        // ---- DEM, routing, network (shared test case) -----------------------
        const auto tc = cosmo_storage_test::build(true);
        const int nr = tc.dem.get_meta().n_rows, nc = tc.dem.get_meta().n_cols;
        const lsdtt_flowinfo& flow = *tc.flow;
        const lsdtt_junction_network_cpu& jn = *tc.junctions;
        const MultiNuclideRasters& conc = tc.conc;
        const lsdtt_raster_cpu& w = tc.weight;
        const NetworkSources& src = tc.sources;
        StorageNetwork net(flow, jn, src);
        std::cout << "channel pixels " << net.channel_order().size() << ", links "
                  << net.links().size() << "\n";
        check(net.links().size() > 20, "the test network has many links");

        // ---- I: instantaneous = the accumulation kernel ----------------------
        const MultiNuclideRasters kern = calculate_accumulated_crn_raster_multi(conc, w, flow);
        const lsdtt_raster_cpu* kr[3] = {&kern.Be10, &kern.Al26, &kern.C14};
        long n_cmp = 0, n_bad = 0;
        for (int n = 0; n < 3; ++n)
            for (int r = 0; r < nr; ++r)
                for (int c = 0; c < nc; ++c)
                {
                    const std::int64_t k = static_cast<std::int64_t>(r) * nc + c;
                    const Flux& f = net.instantaneous()[k];
                    const bool kv = kr[n]->get_mask_array()(r, c) != 0;
                    if (!(f.weight > 0.0)) { if (kv) ++n_bad; continue; }
                    ++n_cmp;
                    if (!kv || static_cast<float>(f.atoms[n] / f.weight) != kr[n]->get_data_array()(r, c))
                        ++n_bad;
                }
        std::cout << "I: " << n_cmp << " pixel-nuclides compared, " << n_bad << " differ\n";
        check(n_bad == 0 && n_cmp > 3 * 10000, "I instantaneous = accumulation kernel, bit for bit");

        // ---- Y: a model year without storage --------------------------------
        net.run_year(0.0, nullptr);
        bool y_ok = true;
        for (std::int64_t k : net.channel_order())
        {
            const Flux& a = net.last_flux(k);
            const Flux& b = net.instantaneous()[k];
            y_ok = y_ok && close_rel(a.weight, b.weight, 1e-12) && close_rel(a.bulk, b.bulk, 1e-12);
            for (int n = 0; n < 3; ++n) y_ok = y_ok && close_rel(a.atoms[n], b.atoms[n], 1e-12);
        }
        check(y_ok, "Y a year with no storage gives the instantaneous fluxes");

        // ---- M: mixing in atoms at confluences -------------------------------
        {
            std::map<std::int64_t, std::vector<std::int64_t>> donors;
            for (std::int64_t k : net.channel_order())
            {
                const std::int64_t r = flow.receiver_of_unchecked(k);
                if (r >= 0 && jn.is_channel(r)) donors[r].push_back(k);
            }
            bool mix_ok = true, ratio_differs = false;
            int n_conf = 0;
            for (const auto& [k, ds_] : donors)
            {
                if (ds_.size() < 2) continue;
                ++n_conf;
                Flux in = net.lateral(k);
                double ratio_mean = net.lateral(k).weight > 0.0
                    ? net.lateral(k).weight * net.lateral(k).concentration(2) / net.lateral(k).concentration(0) : 0.0;
                for (std::int64_t d : ds_)
                {
                    in += net.last_flux(d);
                    const Flux& f = net.last_flux(d);
                    ratio_mean += f.weight * f.concentration(2) / f.concentration(0);
                }
                ratio_mean /= in.weight;
                const Flux& out = net.last_flux(k);
                for (int n = 0; n < 3; ++n)
                    mix_ok = mix_ok && close_rel(out.concentration(n), in.atoms[n] / in.weight, 1e-12);
                const double ratio_mix = out.concentration(2) / out.concentration(0);
                if (std::fabs(ratio_mix / ratio_mean - 1.0) > 1e-4) ratio_differs = true;
            }
            std::cout << "M: " << n_conf << " confluences\n";
            check(n_conf > 10 && mix_ok, "M confluence concentration = weight-averaged inflow");
            check(ratio_differs, "M averaging ratios would give a different answer somewhere");
        }

        // ---- D: one-year hold at every link conserves mass and atoms ---------
        {
            struct Hold : StorageModel
            {
                std::map<std::int32_t, Flux> held, next;
                void exchange(std::int32_t link, Flux& f, double) override
                {
                    next[link] = f;
                    f = held.count(link) ? held[link] : Flux{};
                }
                void end_year(double) override { held.swap(next); next.clear(); }
            } hold;
            StorageNetwork net2(flow, jn, src);
            int depth = 0;   // links in the longest chain, so the network has filled
            for (std::int32_t l : net2.links()) (void)l, ++depth;
            for (int y = 0; y < depth + 2; ++y) net2.run_year(y, &hold);
            bool d_ok = true;
            for (std::int64_t k : net2.channel_order())
            {
                const Flux& a = net2.last_flux(k);
                const Flux& b = net2.instantaneous()[k];
                d_ok = d_ok && close_rel(a.weight, b.weight, 1e-12) && close_rel(a.bulk, b.bulk, 1e-12);
                for (int n = 0; n < 3; ++n) d_ok = d_ok && close_rel(a.atoms[n], b.atoms[n], 1e-12);
            }
            check(d_ok, "D one-year hold: filled network carries the instantaneous flux");
        }

        // ---- T: topology ------------------------------------------------------
        {
            bool all_linked = true, one_outlet = true, chain = true;
            for (std::int64_t k : net.channel_order()) all_linked = all_linked && net.link_of(k) >= 0;
            for (std::int32_t l : net.links())
            {
                const auto& px = net.link_pixels(l);
                int n_out = 0;
                for (std::int64_t k : px) n_out += net.is_link_outlet(k) ? 1 : 0;
                one_outlet = one_outlet && n_out == 1 && net.is_link_outlet(px.back());
                for (std::size_t i = 0; i + 1 < px.size(); ++i)
                    chain = chain && flow.receiver_of_unchecked(px[i]) == px[i + 1];
            }
            check(all_linked, "T every channel pixel has a link");
            check(one_outlet, "T every link has one outlet pixel, its last");
            check(chain, "T link pixels form a receiver chain");
        }

        // ---- Q: quartz in the sieve window (T-V17) ------------------------------
        {
            // Lithology A (west half): fertility 0.8, window 0.3. B: 0.2, 0.9.
            const lsdtt_raster_meta& m = tc.dem.get_meta();
            lsdtt_array2d<float> qw(nr, nc, 0.0f), wf(nr, nc, 0.0f), one(nr, nc, 1.0f);
            lsdtt_array2d<uint8_t> mk = tc.dem.get_mask_array();
            for (int r = 0; r < nr; ++r)
                for (int c = 0; c < nc; ++c)
                {
                    const bool a = c < nc / 2;
                    const double eps = w.get_data_array()(r, c);   // g cm^-2 yr^-1
                    qw(r, c) = static_cast<float>(eps * 10.0 * (a ? 0.8 : 0.2));   // kg m^-2 yr^-1 quartz
                    wf(r, c) = a ? 0.3f : 0.9f;
                }
            lsdtt_array2d<uint8_t> mk2 = mk, mk3 = mk;
            const lsdtt_raster_cpu qwr(std::move(qw), std::move(mk), m);
            const lsdtt_raster_cpu wfr(std::move(wf), std::move(mk2), m);
            const lsdtt_raster_cpu oner(std::move(one), std::move(mk3), m);
            const NetworkSources sq = build_network_sources(conc, qwr, WeightKind::quartz_kg_m2_yr, w, &wfr);
            StorageNetwork nq(flow, jn, sq);
            // Brute force: every valid pixel adds to every pixel on its path.
            const std::int64_t n = static_cast<std::int64_t>(nr) * nc;
            std::vector<double> sw(n, 0.0), sa(n, 0.0), se(n, 0.0), sea(n, 0.0);
            for (std::int64_t k = 0; k < n; ++k)
            {
                const int r = static_cast<int>(k / nc), c = static_cast<int>(k % nc);
                if (!flow.is_valid_cell(k) || !sq.valid[k]) continue;   // all three nuclides valid
                const double C = conc.Be10.get_data_array()(r, c);
                const double wq = static_cast<double>(qwr.get_data_array()(r, c)) * static_cast<double>(wfr.get_data_array()(r, c));
                const double e = w.get_data_array()(r, c);
                for (std::int64_t p = k; p >= 0;)
                {
                    sw[p] += wq; sa[p] += wq * C; se[p] += e; sea[p] += e * C;
                    const std::int64_t q = flow.receiver_of_unchecked(p);
                    if (q == p || q < 0) break;
                    p = q;
                }
            }
            double worst = 0.0, max_diff = 0.0;
            for (std::int64_t k : nq.channel_order())
            {
                const double got = nq.instantaneous()[k].concentration(0);
                worst = std::max(worst, std::fabs(got / (sa[k] / sw[k]) - 1.0));
                max_diff = std::max(max_diff, std::fabs(got / (sea[k] / se[k]) - 1.0));
            }
            std::cout << "Q: worst rel error vs quartz-in-window mean " << worst
                      << "; largest difference from the erosion-weighted mean " << max_diff << "\n";
            check(worst < 1e-12, "Q (T-V17) concentration = quartz-in-window weighted mean");
            check(max_diff > 1e-3, "Q (T-V17) differs from the erosion-weighted mean");
            const NetworkSources s1 = build_network_sources(conc, w, WeightKind::erosion_eff, w, &oner);
            bool same = true;
            for (std::size_t k = 0; k < s1.pixel.size(); ++k)
                same = same && s1.pixel[k].weight == src.pixel[k].weight && s1.pixel[k].atoms == src.pixel[k].atoms
                       && s1.valid[k] == src.valid[k];
            check(same, "Q window fraction 1 leaves the sources unchanged bit for bit");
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
