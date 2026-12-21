// test_cosmo_storage_benda_dunne_routing.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Benda & Dunne (1997b) routing and the 1997a supply coupled to the tracer
// network (oregon_coast_range preset), on a 7.7 x 7.7 km diamond-square
// network at 60 m.
//
//   R1  Travel distance through the anchors (140 m/yr at 10 km^2, 100 m/yr at
//       50 km^2) to 1e-12; segment lengths L / max(1, round(L / dx));
//       default routing-channel width 3 m at 3 km^2 (1e-12)
//                                                          (exact_solution)
//   R2  Transport under copious supply: 20 000 basin draws have mean
//       150 t/km^2/yr x A within 2 % and log10 s.d. 0.24 within 3 %;
//       basin-wide draws are the same at every link, per-link draws differ
//                                                                (property)
//   R3  One year of eqs. 1-8 and 15 in the first segment of a first-order
//       link, by hand (1e-12)                              (exact_solution)
//   R4  Travel: with copious transport, bed material laterally supplied in
//       one year to an n-segment first-order link leaves it over the next n
//       years, Ib/n (1 - alpha dx)^(n - j) from segment j; wash load leaves
//       the same year (1e-12)                              (exact_solution)
//   R5  Routing alone, constant lateral input, 3000 yr: lateral in = out +
//       stock (1e-9), and atoms too with no production or decay (1e-9)
//                                                                (property)
//   R6  A hollow's content: mass = tau years of its supply; atoms against a
//       0.01-yr numerical integration of inheritance, decay and production
//       averaged over the eq. 2 depth (1e-5)            (exact_solution)
//   R7  Upland coupled to routing, 3000 yr: budget in = out + upland stock +
//       routing stock (1e-9 bulk; atoms 1e-9 with no production or decay);
//       path shares sum to 1; over years 1500-3000, after the low-order,
//       fan and terrace stores (which start empty) have filled, delivery is
//       the budget within 15 % (with 125 m hollows the hollows take the whole
//       budget on this network and their failures feed low-order stores with
//       residence up to ~3 kyr, still filling: measured 0.898 bank erosion,
//       0.913 residence; 0.95-0.96 with 20 m hollows)            (property)
//   R8  Refused: bad parameters; grid not matching the network      (negative)
//   R9  Capacity: with no transport, no segment ever holds more than
//       max_storage_thickness x w x L (1e-12); the overflow leaves the
//       network, mass balances (1e-9); hollows fill at their geometric rate
//       (cross-section rate x hollow length) where the budget allows (1e-12)
//                                                (exact_solution, property)
//   R10 Residence classes: the 16 class times are the lognormal's quantile
//       midpoints (log10 tau_c - log10 median = sd Phi^-1((c + 1/2) / 16),
//       1e-12), symmetric about the median; sd 0 gives the median for every
//       class; the low-order stores release by residence; one deposit in one
//       class drains as V0 e^{-t/tau} (1e-12)          (exact_solution)
//   R11 Cell assignment by hillslope location: every cell's budget is the sum
//       of the source pixels lying in it that reach the network; for every
//       link, sum over cells of budget x beta = the link's lateral input
//       (1e-12); a cell's links are the drainage links of its pixels
//                                                (exact_solution, property)
//   R12 Fan and terrace bank erosion (Benda & Dunne 1997b section 3.2, the
//       default release): every year every link's store releases
//       min(content, R), R = its cumulative input / years run (1e-9);
//       cumulative release never exceeds cumulative input; the implied bank
//       length is R / (rho e h), e = 0.02 m/yr (fans) or 0.06 m/yr (terraces)
//       (1e-12); the residence release is a separate path (to_fans > 0 in
//       both, and the two differ)              (exact_solution, property)
//   R13 Overflow material colluvium: with no transport and a 0.5 m cap, no
//       segment exceeds capacity (1e-12), mass balances (1e-9), the per-segment
//       overflow totals sum to the total, and no alluvium ever forms (exactly
//       0), whereas the alluvium mode turns spilled colluvium into alluvium
//                                                (property, metamorphic)
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <memory>
#include <string>
#include <map>
#include <set>
#include <vector>

#include "../../src/cpu/lsdtt_cosmo_storage_active_layer_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_benda_dunne_routing_cpu.hpp"
#include "../../src/utils/lsdtt_statistics.hpp"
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

double rel(double a, double b) { return std::fabs(a - b) / std::max(std::fabs(b), 1e-300); }

bool throws(const std::function<void()>& f)
{
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}

constexpr int kN = 129;
constexpr double kDx = 60.0;

double erate(int r, int c, double) { return 0.007 * (0.6 + 0.8 * ((r / 11 + c / 13) % 3) / 2.0); }

struct Case
{
    lsdtt_raster_cpu dem;
    std::unique_ptr<lsdtt_flowinfo> flow;
    std::unique_ptr<lsdtt_junction_network_cpu> jn;
    NetworkSources src;
    std::unique_ptr<StorageNetwork> net;
    std::vector<double> area, flen;
};

Case build()
{
    Case g;
    lsdtt_raster_cpu ds = generate_diamond_square_surface(kN, kN, kDx, 5, 0.55, 1.0, 0.0, 120.0);
    auto& z = ds.get_data_array();
    for (int r = 0; r < kN; ++r)
        for (int c = 0; c < kN; ++c) z(r, c) += static_cast<float>(0.05 * kDx * (kN - r));
    g.dem = fill_pits(ds, 0.0001f);
    lsdtt_flowinfo_options fo;
    fo.boundary_conditions = "bbbb";
    fo.build_topological_order = true;
    g.flow = std::make_unique<lsdtt_flowinfo>(g.dem.get_data_array(), g.dem.get_mask_array(), g.dem.get_meta(), fo);
    g.jn = std::make_unique<lsdtt_junction_network_cpu>(*g.flow, g.flow->get_sources_index_threshold(80));
    using namespace cosmo_storage_test;
    const MultiNuclideRasters c{field(g.dem, be10), field(g.dem, al26), field(g.dem, c14)};
    const lsdtt_raster_cpu e = field(g.dem, erate);
    g.src = build_network_sources(c, e, WeightKind::erosion_eff, e);
    g.net = std::make_unique<StorageNetwork>(*g.flow, *g.jn, g.src);
    g.area = g.flow->accumulate();
    const std::int64_t n = static_cast<std::int64_t>(kN) * kN;
    g.flen.assign(static_cast<std::size_t>(n), kDx);
    for (std::int64_t k = 0; k < n; ++k)
    {
        const std::int64_t r = g.flow->is_valid_cell(k) ? g.flow->receiver_of_unchecked(k) : -1;
        if (r >= 0 && (r / kN) != (k / kN) && (r % kN) != (k % kN)) g.flen[static_cast<std::size_t>(k)] = kDx * std::sqrt(2.0);
    }
    return g;
}

std::array<PathwayProduction, kNuclides> production(bool on)
{
    std::array<PathwayProduction, kNuclides> p{};
    const double lambda[3] = {4.99e-7, 9.83e-7, 1.21e-4};
    const double P0[3] = {5.0, 30.0, 15.0};
    for (int n = 0; n < kNuclides; ++n)
    {
        p[n].lambda = on ? lambda[n] : 0.0;
        p[n].P[0] = on ? P0[n] * 0.97 : 0.0; p[n].Gamma[0] = 160.0;
        p[n].P[1] = on ? P0[n] * 0.02 : 0.0; p[n].Gamma[1] = 1500.0;
        p[n].P[2] = on ? P0[n] * 0.01 : 0.0; p[n].Gamma[2] = 4320.0;
        p[n].P[3] = 0.0; p[n].Gamma[3] = 1.0;
    }
    return p;
}

double max_atom_rel(const Flux& a, const Flux& b)
{
    double w = 0.0;
    for (int n = 0; n < kNuclides; ++n) w = std::max(w, rel(a.atoms[n], b.atoms[n]));
    return w;
}

}  // namespace

int main()
{
    const Case g = build();
    const StorageNetwork& net0 = *g.net;
    const std::vector<std::array<PathwayProduction, kNuclides>> prod_on{production(true)}, prod_off{production(false)};
    double amax = 0.0;
    for (double a : g.area) amax = std::max(amax, a);
    std::cout << "network: " << net0.links().size() << " links, outlet area max " << amax * 1e-6 << " km^2\n";

    // ---- R1 ----
    BendaDunneRoutingParams rp;
    {
        BendaDunneRoutingModel m(net0, g.src, g.area, g.flen, prod_on, rp);
        const bool anchors = rel(m.travel_distance_m(10e6), 140.0) < 1e-12 && rel(m.travel_distance_m(50e6), 100.0) < 1e-12;
        check(rel(m.channel_width_m(3.0e6), 3.0) < 1e-12, "R1 default width 3 m at 3 km^2");
        bool lengths = true;
        long nseg = 0;
        for (std::int32_t l : net0.links())
        {
            const auto& px = net0.link_pixels(l);
            double L = 0.0;
            for (std::int64_t k : px) L += g.flen[k];
            const double A = g.area[px.back()];
            const int n = std::max(1, static_cast<int>(std::lround(L / m.travel_distance_m(A))));
            lengths = lengths && m.n_segments(l) == n && rel(m.segments()[m.first_segment(l)].length_m, L / n) < 1e-12;
            nseg += n;
        }
        std::cout << "R1: dx(3 km^2) " << m.travel_distance_m(3e6) << " m, dx(215 km^2) " << m.travel_distance_m(215e6)
                  << " m; " << nseg << " segments\n";
        check(anchors && lengths, "R1 travel anchors and segment lengths");

        // ---- R2 ----
        const std::int32_t l0 = net0.links().front(), l1 = net0.links().back();
        double s = 0.0, s1 = 0.0, s2 = 0.0;
        bool same = true;
        const int ny = 20000;
        for (int y = 0; y < ny; ++y)
        {
            const double e = m.transport_g(l0, y);
            same = same && rel(e / m.segments()[m.first_segment(l0)].area_m2,
                               m.transport_g(l1, y) / m.segments()[m.first_segment(l1)].area_m2) < 1e-14;
            s += e;
            const double lg = std::log10(e);
            s1 += lg; s2 += lg * lg;
        }
        const double mean = s / ny / (150.0e6 * m.segments()[m.first_segment(l0)].area_m2 * 1e-6);
        const double sd = std::sqrt(s2 / ny - (s1 / ny) * (s1 / ny));
        BendaDunneRoutingParams pl = rp;
        pl.basin_wide = false;
        BendaDunneRoutingModel ml(net0, g.src, g.area, g.flen, prod_on, pl);
        const bool differ = rel(ml.transport_g(l0, 7) / m.segments()[m.first_segment(l0)].area_m2,
                                ml.transport_g(l1, 7) / m.segments()[m.first_segment(l1)].area_m2) > 1e-6;
        std::cout << "R2: mean / (150 t A) " << mean << ", log10 s.d. " << sd << "\n";
        check(std::fabs(mean - 1.0) < 0.02 && std::fabs(sd / 0.24 - 1.0) < 0.03, "R2 lognormal mean and spread");
        check(same && differ, "R2 basin-wide draws shared, per-link draws not");
    }

    // ---- R3 ---- one year in the first segment of a first-order link
    {
        std::int32_t lf = -1;
        for (std::int32_t l : net0.links())
            if (net0.is_first_order(l)) { lf = l; break; }
        BendaDunneRoutingModel m(net0, g.src, g.area, g.flen, prod_off, rp);
        const Flux lat = net0.link_lateral(lf);
        Flux inflow, latc = lat, f;
        m.begin_year(3.0);
        m.enter_link(lf, inflow, latc, 3.0);
        m.exchange(lf, f, 3.0);
        const int n = m.n_segments(lf);
        const double I = lat.bulk / n, Vw = 0.14 * I, Vb = 0.86 * I, Vt = Vw + Vb;
        const double eta = m.transport_g(lf, 3);
        const double Kw = std::min(Vw, eta * Vw / Vt), Kb = std::min(Vb, eta * Vb / Vt);
        const double adx = 0.2 * m.segments()[m.first_segment(lf)].length_m * 1e-3;
        const auto& S0 = m.segments()[m.first_segment(lf)];
        const double want_left = Vt - Kw - Kb;
        const double got_left = S0.coll_wash.bulk + S0.coll_bed.bulk + S0.alluvium.bulk;
        const double want_next = n > 1 ? Kb * (1.0 - adx) : 0.0;
        const double got_next = n > 1 ? m.segments()[m.first_segment(lf) + 1].arriving.bulk : 0.0;
        std::cout << "R3: link " << lf << ", " << n << " segments, eta " << eta << " g, I " << I << " g\n";
        check(rel(got_left, want_left) < 1e-12 && (n == 1 || rel(got_next, want_next) < 1e-12),
              "R3 eqs. 1-8, 15 by hand");
    }

    // ---- R4 ---- one segment a year, abrasion per segment
    {
        std::int32_t lf = -1;
        int best = 0;
        BendaDunneRoutingParams big = rp;
        big.transport_capacity_t_km2_yr = 1.0e9;
        big.transport_log10_sd = 0.0;
        BendaDunneRoutingModel m(net0, g.src, g.area, g.flen, prod_off, big);
        for (std::int32_t l : net0.links())
            if (net0.is_first_order(l) && m.n_segments(l) > best) { best = m.n_segments(l); lf = l; }
        const int n = best;
        const Flux lat = net0.link_lateral(lf);
        const double ab = 0.2 * m.segments()[m.first_segment(lf)].length_m * 1e-3;
        double worst = 0.0;
        for (int y = 0; y <= n; ++y)
        {
            Flux inflow, latc = y == 0 ? lat : Flux{}, f;
            m.begin_year(y);
            m.enter_link(lf, inflow, latc, y);
            m.exchange(lf, f, y);
            // Bed from segment j reaches the outlet in year n - 1 - j; wash at once.
            const int j = n - 1 - y;
            double want = 0.0;
            if (j >= 0) want += 0.86 * lat.bulk / n * std::pow(1.0 - ab, n - j);
            if (y == 0) want += 0.14 * lat.bulk;
            // The bed of segment jj is in segment jj + y this year; what it
            // loses to abrasion there joins the wash.
            for (int jj = 0; jj + y < n; ++jj) want += 0.86 * lat.bulk / n * std::pow(1.0 - ab, y) * ab;
            worst = std::max(worst, rel(f.bulk, want));
        }
        std::cout << "R4: link " << lf << " with " << n << " segments, worst " << worst << "\n";
        check(n >= 3 && worst < 1e-12, "R4 one segment a year with abrasion");
    }

    // ---- R5 ---- routing alone, constant lateral
    {
        StorageNetwork net = net0;
        BendaDunneRoutingModel m(net, g.src, g.area, g.flen, prod_off, rp);
        Flux in, out;
        for (int y = 0; y < 3000; ++y)
        {
            net.run_year(y, &m);
            for (std::int32_t l : net.links())
            {
                in += net.link_lateral(l);
                if (net.link_receiver(l) < 0) out += net.last_flux(net.link_pixels(l).back());
            }
        }
        Flux bal = out;
        bal += m.total_stock();
        std::cout << "R5: in " << in.bulk << " g, out " << out.bulk << ", stock " << m.total_stock().bulk
                  << "; bulk " << rel(bal.bulk, in.bulk) << ", atoms " << max_atom_rel(bal, in) << "\n";
        check(rel(bal.bulk, in.bulk) < 1e-9 && max_atom_rel(bal, in) < 1e-9 && rel(m.totals().out_g, out.bulk) < 1e-12,
              "R5 routing conserves mass and atoms");
    }

    // ---- R6 / R7 ---- upland coupled
    BendaDunneUplandParams up;
    up.supply_spinup_yr = 4000;
    up.supply.seed = 3;
    for (int pass = 0; pass < 2; ++pass)
    {
        const bool on = pass == 0;
        StorageNetwork net = net0;
        BendaDunneUplandModel u(net, g.src, kN, kN, kDx, g.flen, on ? prod_on : prod_off, on ? prod_on : prod_off, up);
        BendaDunneRoutingModel r(net, g.src, g.area, g.flen, on ? prod_on : prod_off, rp);
        if (on)
        {
            // R6: tau = 1500 yr against a fine numerical integration.
            const int ci = 0;
            const double tau = 1500.0;
            const Flux H = u.hollow_content(ci, tau);
            const Flux& B = u.cell_budget(ci);
            const double s = u.hollow_share(ci) / 100.0;
            const double dt = 0.01;
            const auto& sp = u.supply();
            const double rho = 1.8;
            std::array<double, kNuclides> A{};
            double W = 0.0;
            const long nsteps = std::lround(tau / dt);
            for (long k = 0; k < nsteps; ++k)
            {
                const double t = k * dt;
                const double Z = sp.depth_from_area((t + 0.5 * dt) * sp.params().hollow_fill_rate_m2_yr);
                for (int n = 0; n < kNuclides; ++n)
                {
                    const auto& p = prod_on[0][n];
                    const double pbar = layer_average_production(p, 0.0, Z * 100.0 * rho);
                    A[n] = A[n] * std::exp(-p.lambda * dt) + (B.atoms[n] * s + (W + 0.5 * B.weight * s * dt) * pbar) * dt;
                }
                W += B.weight * s * dt;
            }
            double w = 0.0;
            for (int n = 0; n < kNuclides; ++n) w = std::max(w, rel(H.atoms[n], A[n]));
            std::cout << "R6: hollow bulk " << H.bulk << " (" << B.bulk * s * tau << "), weight " << rel(H.weight, W)
                      << ", atoms worst " << w << "\n";
            check(rel(H.bulk, B.bulk * s * tau) < 1e-12 && rel(H.weight, W) < 1e-9 && w < 1e-5, "R6 hollow content");
            bool shares = true;
            for (int ci2 = 0; ci2 < u.supply().n_cells(); ++ci2)
                shares = shares && std::fabs(u.hollow_share(ci2) + u.low_order_share(ci2) + u.toeslope_share(ci2) - 1.0) < 1e-12;
            check(shares, "R7 path shares sum to 1");
        }
        CompositeStorageModel chain({&u, &r});
        const Flux s0 = u.total_stock();
        Flux budget, out;
        const int years = 3000;
        for (int y = 0; y < years; ++y)
        {
            if (y == 1500) u.reset_totals();
            net.run_year(y, &chain);
            for (std::int32_t l : net.links())
            {
                budget += net.link_lateral(l);
                if (net.link_receiver(l) < 0) out += net.last_flux(net.link_pixels(l).back());
            }
        }
        Flux lhs = out;
        lhs += u.total_stock();
        lhs += r.total_stock();
        Flux rhs = budget;
        rhs += s0;
        const double rb = rel(lhs.bulk, rhs.bulk), ra = max_atom_rel(lhs, rhs);
        std::cout << "R7 (" << (on ? "production" : "no production") << "): cells " << u.supply().n_cells()
                  << ", failures/hollow-yr " << u.failures_per_hollow_year() << ", shares h/lo/toe "
                  << u.hollow_share(0) << "/" << u.low_order_share(0) << "/" << u.toeslope_share(0)
                  << "; delivered/budget " << u.totals().delivered_g / u.totals().budget_g << "; failures "
                  << u.totals().n_failures << ", debris flows " << u.totals().n_debris_flows << "; bulk balance " << rb
                  << ", atoms " << ra << "; low-order residence release " << u.totals().from_low_order_g / u.totals().budget_g
                  << " of the budget\n";
        if (on)
        {
            Flux inst;
            for (std::int32_t l : net.links())
                if (net.link_receiver(l) < 0) inst += net.instantaneous()[net.link_pixels(l).back()];
            std::cout << "    outlet Be-10 last year / instantaneous " << out.concentration(0) / inst.concentration(0) << "\n";
            check(rb < 1e-9, "R7 coupled mass balance");
        }
        else check(rb < 1e-9 && ra < 1e-9, "R7 coupled mass and atom balance, no production");
        check(u.totals().from_low_order_g > 0.0, "R10 low-order stores release by residence");
        check(std::fabs(u.totals().delivered_g / u.totals().budget_g - 1.0) < 0.15,
              "R7 delivery near the budget once the stores have filled (years 1500-3000)");
    }

    // ---- R9 ----
    {
        StorageNetwork net = net0;
        BendaDunneRoutingParams zp = rp;
        zp.transport_capacity_t_km2_yr = 0.0;
        zp.max_storage_thickness_m = 0.5;
        BendaDunneRoutingModel m(net, g.src, g.area, g.flen, prod_off, zp);
        Flux in, out;
        double worst = 0.0;
        for (int y = 0; y < 300; ++y)
        {
            net.run_year(y, &m);
            for (std::int32_t l : net.links())
            {
                in += net.link_lateral(l);
                if (net.link_receiver(l) < 0) out += net.last_flux(net.link_pixels(l).back());
            }
            for (const auto& sg : m.segments())
            {
                const double held = sg.coll_wash.bulk + sg.coll_bed.bulk + sg.alluvium.bulk + sg.arriving.bulk;
                const double cap = 0.5 * sg.width_m * sg.length_m * 1.8e6;
                worst = std::max(worst, (held - cap) / cap);
            }
        }
        Flux bal = out;
        bal += m.total_stock();
        std::cout << "R9: worst excess over capacity " << worst << ", overflow " << m.totals().overflow_g << " g, balance "
                  << rel(bal.bulk, in.bulk) << "\n";
        check(worst < 1e-12 && m.totals().overflow_g > 0.0 && rel(bal.bulk, in.bulk) < 1e-9 && out.bulk > 0.0,
              "R9 segment capacity and overflow");
        BendaDunneUplandModel u(net0, g.src, kN, kN, kDx, g.flen, prod_on, prod_on, up);
        const double geo = u.supply().params().hollow_fill_rate_m2_yr * up.hollow_length_m * 1.8e6;
        bool ok = true;
        int capped = 0;
        for (int ci = 0; ci < u.supply().n_cells(); ++ci)
        {
            const double rate = u.cell_budget(ci).bulk * u.hollow_share(ci) / 100.0;
            if (u.hollow_share(ci) < 1.0) ok = ok && rel(rate, geo) < 1e-12;
            else ++capped;
        }
        std::cout << "    hollow fill " << geo / 1.8e6 << " m^3/yr each; cells with the budget all in hollows " << capped << "\n";
        check(ok, "R9 hollows fill at their geometric rate");
    }

    // ---- R10 ----
    {
        BendaDunneUplandParams p0 = up;
        p0.supply_spinup_yr = 2;
        BendaDunneUplandModel u(net0, g.src, kN, kN, kDx, g.flen, prod_off, prod_off, p0);
        double worst = 0.0;
        for (int c = 0; c < kResidenceClasses; ++c)
        {
            const double z = normal_quantile((c + 0.5) / kResidenceClasses);
            worst = std::max(worst, std::fabs(std::log10(u.fan_residence_yr(c) / 500.0) - 0.3 * z));
            worst = std::max(worst, std::fabs(std::log10(u.low_order_residence_yr(c) / 1000.0) - 0.3 * z));
            worst = std::max(worst, rel(u.fan_residence_yr(c) * u.fan_residence_yr(kResidenceClasses - 1 - c), 500.0 * 500.0));
        }
        BendaDunneUplandParams p1 = p0;
        p1.fan_terrace_residence_log10_sd = 0.0;
        BendaDunneUplandModel u1(net0, g.src, kN, kN, kDx, g.flen, prod_off, prod_off, p1);
        bool flat = true;
        for (int c = 0; c < kResidenceClasses; ++c) flat = flat && rel(u1.fan_residence_yr(c), 500.0) < 1e-15;
        // One deposit, one class, no production or decay: V0 e^{-t/tau}.
        Flux st, dep;
        dep.bulk = 1.0e6;
        const std::array<double, kNuclides> z0{0.0, 0.0, 0.0};
        const double tau = u.fan_residence_yr(3);
        Flux out = linear_reservoir_year(st, Flux{}, tau, z0, z0);
        st = dep;
        double dw = 0.0;
        for (int y = 1; y <= 50; ++y)
        {
            linear_reservoir_year(st, Flux{}, tau, z0, z0);
            dw = std::max(dw, rel(st.bulk, 1.0e6 * std::exp(-y / tau)));
        }
        (void)out;
        std::cout << "R10: class quantile error " << worst << ", tau range " << u.fan_residence_yr(0) << "-"
                  << u.fan_residence_yr(kResidenceClasses - 1) << " yr (fans), decay error " << dw << "\n";
        check(worst < 1e-12 && flat && dw < 1e-12, "R10 lognormal residence classes and decay");
    }

    // ---- R11 ----
    {
        BendaDunneUplandParams p0 = up;
        p0.supply_spinup_yr = 2;
        BendaDunneUplandModel u(net0, g.src, kN, kN, kDx, g.flen, prod_off, prod_off, p0);
        const double cs = p0.cell_size_m;
        const int gc = BendaDunneUplandModel::grid_dim(kN, kDx, cs);
        std::map<int, double> ref;
        std::map<int, std::set<std::int32_t>> ref_links;
        for (std::int64_t k = 0; k < static_cast<std::int64_t>(kN) * kN; ++k)
        {
            const std::int32_t l = net0.drainage_link(k);
            if (l < 0 || g.src.pixel[k].bulk <= 0.0) continue;
            const int r = static_cast<int>(k / kN), c = static_cast<int>(k % kN);
            const int gg = std::min(gc - 1, static_cast<int>(r * kDx / cs)) * gc + std::min(gc - 1, static_cast<int>(c * kDx / cs));
            ref[gg] += g.src.pixel[k].bulk;
            ref_links[gg].insert(l);
        }
        double wb = 0.0;
        bool links_ok = static_cast<int>(ref.size()) == u.supply().n_cells();
        std::map<std::int32_t, double> per_link;
        for (int ci = 0; ci < u.supply().n_cells(); ++ci)
        {
            const int gg = u.grid_cell(ci);
            wb = std::max(wb, rel(u.cell_budget(ci).bulk, ref[gg]));
            std::set<std::int32_t> got;
            for (const auto& cl : u.cell_links(ci))
            {
                got.insert(cl.link);
                per_link[cl.link] += cl.beta * u.cell_budget(ci).bulk;
            }
            links_ok = links_ok && got == ref_links[gg];
        }
        double wl = 0.0;
        for (std::int32_t l : net0.links()) wl = std::max(wl, rel(per_link[l], net0.link_lateral(l).bulk));
        std::cout << "R11: cell budget error " << wb << ", link lateral error " << wl << "\n";
        check(wb < 1e-12 && wl < 1e-12 && links_ok, "R11 cells by hillslope location");
    }

    // ---- R12 ----
    {
        BendaDunneUplandParams pb = up;
        pb.supply_spinup_yr = 400;
        pb.fan_terrace_release = FanTerraceRelease::bank_erosion;
        StorageNetwork net = net0;
        BendaDunneUplandModel u(net, g.src, kN, kN, kDx, g.flen, prod_off, prod_off, pb);
        std::size_t nl = 0;
        for (std::int32_t l : net.links()) nl = std::max(nl, static_cast<std::size_t>(l) + 1);
        std::vector<double> S_prev(nl, 0.0), cum_in(nl, 0.0), cum_out(nl, 0.0);
        double worst = 0.0;
        bool never_more = true;
        long n_limited = 0, n_full = 0;
        const int years = 1500;
        for (int y = 1; y <= years; ++y)
        {
            net.run_year(y, &u);
            for (std::int32_t l : net.links())
            {
                const double R = u.bank_release_g_yr(l);
                const double in = R * y - cum_in[l];
                const double S = u.bank_store(l).bulk;
                const double out = S_prev[l] + in - S;
                const double want = std::min(S_prev[l] + in, R);
                const double scale = std::max({R, S_prev[l] + in, 1.0});
                worst = std::max(worst, std::fabs(out - want) / scale);
                if (want < R) ++n_limited; else if (R > 0.0) ++n_full;
                cum_in[l] += in;
                cum_out[l] += out;
                never_more = never_more && cum_out[l] <= cum_in[l] * (1.0 + 1e-12) + 1e-6;
                S_prev[l] = S;
            }
        }
        double wlen = 0.0, tin = 0.0, tout = 0.0;
        int nf = 0, nt = 0;
        for (std::int32_t l : net.links())
        {
            tin += cum_in[l]; tout += cum_out[l];
            if (!(u.bank_release_g_yr(l) > 0.0)) continue;
            (u.is_terrace(l) ? nt : nf)++;
            const double e = u.is_terrace(l) ? 0.06 : 0.02;
            wlen = std::max(wlen, rel(u.bank_length_m(l), u.bank_release_g_yr(l) / (pb.fill_density_kg_m3 * 1.0e3) / (e * pb.fan_terrace_thickness_m)));
        }
        BendaDunneUplandParams pr = pb;
        pr.fan_terrace_release = FanTerraceRelease::residence;
        StorageNetwork net2 = net0;
        BendaDunneUplandModel u2(net2, g.src, kN, kN, kDx, g.flen, prod_off, prod_off, pr);
        for (int y = 1; y <= 300; ++y) net2.run_year(y, &u2);
        std::cout << "R12: release rule error " << worst << " (" << n_full << " link-years at R, " << n_limited
                  << " content-limited); release / input over " << years << " yr " << tout / tin << "; fans " << nf
                  << ", terraces " << nt << "; bank length error " << wlen << "\n";
        check(worst < 1e-9 && n_full > 0 && n_limited > 0 && never_more, "R12 bank erosion releases min(content, mean input)");
        check(wlen < 1e-12 && nf > 0 && nt > 0, "R12 implied bank length");
        check(u2.totals().to_fans_g > 0.0 && u2.totals().from_fans_g > 0.0 && u2.bank_release_g_yr(net2.links().front()) == 0.0,
              "R12 residence release does not use the bank stores");
    }

    // ---- R13 ----
    {
        double alluv[2] = {0.0, 0.0}, worst = 0.0, bal = 0.0, sum_err = 0.0;
        for (int mode = 0; mode < 2; ++mode)
        {
            StorageNetwork net = net0;
            BendaDunneRoutingParams zp = rp;
            zp.transport_capacity_t_km2_yr = 0.0;
            zp.max_storage_thickness_m = 0.5;
            zp.overflow_material = mode == 0 ? BendaDunneRoutingParams::OverflowMaterial::colluvium
                                             : BendaDunneRoutingParams::OverflowMaterial::alluvium;
            BendaDunneRoutingModel m(net, g.src, g.area, g.flen, prod_off, zp);
            Flux in, out;
            for (int y = 0; y < 300; ++y)
            {
                net.run_year(y, &m);
                for (std::int32_t l : net.links())
                {
                    in += net.link_lateral(l);
                    if (net.link_receiver(l) < 0) out += net.last_flux(net.link_pixels(l).back());
                }
                for (const auto& sg : m.segments())
                {
                    alluv[mode] += sg.alluvium.bulk + sg.arriving.bulk;
                    if (mode == 0)
                    {
                        const double held = sg.coll_wash.bulk + sg.coll_bed.bulk + sg.alluvium.bulk + sg.arriving.bulk;
                        const double cap = 0.5 * sg.width_m * sg.length_m * 1.8e6;
                        worst = std::max(worst, (held - cap) / cap);
                    }
                }
            }
            if (mode == 0)
            {
                Flux b = out;
                b += m.total_stock();
                bal = rel(b.bulk, in.bulk);
                double ss = 0.0;
                for (const auto& sg : m.segments()) ss += sg.overflow_g;
                sum_err = rel(ss, m.totals().overflow_g);
            }
        }
        std::cout << "R13: colluvium mode worst excess " << worst << ", balance " << bal << ", per-segment overflow sum error "
                  << sum_err << ", alluvium held (summed over years) colluvium mode " << alluv[0] << " g, alluvium mode "
                  << alluv[1] << " g\n";
        check(worst < 1e-12 && bal < 1e-9 && sum_err < 1e-12, "R13 colluvium overflow: capacity, balance, per-segment totals");
        check(alluv[0] == 0.0 && alluv[1] > 0.0, "R13 spilled colluvium stays colluvium");
    }

    // ---- R8 ----
    {
        BendaDunneRoutingParams bad = rp;
        bad.travel_anchor_area_2_km2 = bad.travel_anchor_area_1_km2;
        check(throws([&] { BendaDunneRoutingModel m(net0, g.src, g.area, g.flen, prod_on, bad); }), "R8 equal anchors");
        BendaDunneRoutingParams bw = rp;
        bw.wash_load_fraction = 1.5;
        check(throws([&] { BendaDunneRoutingModel m(net0, g.src, g.area, g.flen, prod_on, bw); }), "R8 wash fraction");
        check(throws([&] { BendaDunneRoutingModel m(net0, g.src, std::vector<double>(5), g.flen, prod_on, rp); }),
              "R8 area raster size");
        BendaDunneUplandParams ub = up;
        ub.fan_fraction = 1.2;
        check(throws([&] { BendaDunneUplandModel u(net0, g.src, kN, kN, kDx, g.flen, prod_on, prod_on, ub); }), "R8 fan fraction");
        check(throws([&] { BendaDunneUplandModel u(net0, g.src, kN, kN - 1, kDx, g.flen, prod_on, prod_on, up); }),
              "R8 grid size");
    }

    std::cout << g_checks << " checks, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}
