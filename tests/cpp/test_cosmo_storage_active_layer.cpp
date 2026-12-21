// test_cosmo_storage_active_layer.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Active layer (the active-bed reference run) of the cosmogenic sand-storage
// tracer.
//
//   R1  one year of the linear reservoir, closed form, equals RK4 integration
//       of the same ODEs (dt = 1e-4 yr) for residence times 0.05-50 yr, from
//       a non-steady start                                   (exact_solution)
//   R2  mass is conserved: outflow = inflow + start - end      (property)
//   R3  under constant inflow the outflow concentration tends to
//       (C_in + P_a tau) / (1 + lambda tau)                  (exact_solution)
//   R4  a 30 km chain of 30 m pixels at 130 m/yr in a 0.5 m layer, 1 mm/yr at
//       sea level, 60 N: Be-10 gain in transit (characterisation; printed)
//   Z1  infinite virtual velocity: the reference run equals the instantaneous
//       routing exactly at every channel pixel (transit signal zero)
//                                                            (metamorphic)
//   Z2  active layer + reach_capacity with no floods equals the active layer
//       alone exactly at every channel pixel (storage signal zero)
//                                                            (metamorphic)
//   Y   Yanites et al. (2009) eq. 29, scenario 2 (production in transit, no
//       dilution): with uniform production and no decay, the atoms gained in
//       transit across the network equal P_a times the stored quartz, i.e.
//       C_T = P_o m_t with m_t = storage / throughput (Little's law), to 1e-9
//       after spin-up                                         (exact_solution)
//   V   production in transit raises the outlet Be-10 above the instantaneous
//       value, by less at a higher virtual velocity            (property)
//   Z1, Z2, Y and V run at both resolutions (reach and pixel).
//   L   reach vs pixel resolution: with no decay, the reach form (a head and a
//       lateral reservoir per link) gives the pixel chain's concentration at
//       every link outlet to 1e-9 after spin-up (same stored quartz, Little's
//       law); with decay the difference is printed (C-14)   (metamorphic)
//   G   a reach active layer with a per-pixel model is refused  (negative)
//   N   out-of-range parameters are refused                    (negative)
//
// Usage: lsdtt-test-cosmo-storage-active-layer <crn_parameters.nc>
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_cosmo_storage_active_layer_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_detectability_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_reach_capacity_cpu.hpp"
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

bool close_rel(double a, double b, double tol)
{
    if (a == b) return true;
    const double s = std::max(std::fabs(a), std::fabs(b));
    return std::fabs(a - b) <= tol * s;
}

bool same_flux(const Flux& a, const Flux& b)
{
    bool ok = a.bulk == b.bulk && a.weight == b.weight && a.stored == b.stored;
    for (int n = 0; n < 3; ++n) ok = ok && a.atoms[n] == b.atoms[n];
    return ok;
}

std::array<PathwayProduction, kNuclides> site(const CrnNcData& nc, double lat, double lon, double elev)
{
    ProductionChoice choice;
    SiteSpec s;
    s.latitude_deg = lat; s.longitude_deg = lon; s.elevation_m = elev;
    const SiteProduction sp = build_site_production(s, choice, nc);
    return {sp.of(Nuclide::Be10), sp.of(Nuclide::Al26), sp.of(Nuclide::C14)};
}

// RK4 of the reservoir ODEs over one year; state = W, A[3], outflow W, outflow A[3].
void rk4_year(double W0, const std::array<double, 3>& A0, double IW, const std::array<double, 3>& IA,
              double tau, const std::array<double, 3>& lam, const std::array<double, 3>& P,
              double& W1, std::array<double, 3>& A1, double& OW, std::array<double, 3>& OA)
{
    const double k = 1.0 / tau;
    std::array<double, 8> y{W0, A0[0], A0[1], A0[2], 0, 0, 0, 0};
    auto f = [&](const std::array<double, 8>& s) {
        std::array<double, 8> d{};
        d[0] = IW - k * s[0];
        for (int n = 0; n < 3; ++n) d[1 + n] = IA[n] - (k + lam[n]) * s[1 + n] + P[n] * s[0];
        d[4] = k * s[0];
        for (int n = 0; n < 3; ++n) d[5 + n] = k * s[1 + n];
        return d;
    };
    const int steps = 10000;
    const double h = 1.0 / steps;
    for (int i = 0; i < steps; ++i)
    {
        auto add = [&](const std::array<double, 8>& a, const std::array<double, 8>& b, double c) {
            std::array<double, 8> r{}; for (int j = 0; j < 8; ++j) r[j] = a[j] + c * b[j]; return r; };
        const auto k1 = f(y), k2 = f(add(y, k1, h / 2)), k3 = f(add(y, k2, h / 2)), k4 = f(add(y, k3, h));
        for (int j = 0; j < 8; ++j) y[j] += h / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]);
    }
    W1 = y[0]; OW = y[4];
    for (int n = 0; n < 3; ++n) { A1[n] = y[1 + n]; OA[n] = y[5 + n]; }
}

}  // namespace

int main(int argc, char* argv[])
{
    if (argc < 2)
    {
        std::cerr << "Usage: lsdtt-test-cosmo-storage-active-layer <crn_parameters.nc>\n";
        return 2;
    }
    try
    {
        const CrnNcData nc = lsdtt_crn_parameters::load_nc_data(argv[1]);
        const auto sea = site(nc, 60.4, 5.3, 0.0);
        std::array<double, 3> lam{sea[0].lambda, sea[1].lambda, sea[2].lambda};
        std::array<double, 3> P{};
        for (int n = 0; n < 3; ++n) P[n] = layer_average_production(sea[n], 0.0, 90.0);

        // ---- R1, R2, R3 ---------------------------------------------------------
        for (double tau : {0.05, 0.23, 3.0, 50.0})
        {
            Flux in; in.bulk = 7.0; in.weight = 5.0; in.stored = 1.5;
            in.atoms = {5.0 * 4.0e4, 5.0 * 2.7e5, 5.0 * 9.0e4};
            Flux s; s.bulk = 2.0 * tau; s.weight = 9.0 * tau; s.stored = 0.3 * tau;
            s.atoms = {9.0 * tau * 1.0e5, 9.0 * tau * 6.0e5, 9.0 * tau * 1.5e4};
            const Flux s0 = s;
            const Flux out = linear_reservoir_year(s, in, tau, lam, P);
            double W1, OW; std::array<double, 3> A1, OA;
            rk4_year(s0.weight, s0.atoms, in.weight, in.atoms, tau, lam, P, W1, A1, OW, OA);
            bool ok = close_rel(out.weight, OW, 1e-9) && close_rel(s.weight, W1, 1e-9);
            for (int n = 0; n < 3; ++n) ok = ok && close_rel(out.atoms[n], OA[n], 1e-9) && close_rel(s.atoms[n], A1[n], 1e-9);
            check(ok, "R1 closed form = RK4, tau " + std::to_string(tau));
            check(close_rel(out.bulk, in.bulk + s0.bulk - s.bulk, 1e-13)
                  && close_rel(out.weight, in.weight + s0.weight - s.weight, 1e-13)
                  && close_rel(out.stored, in.stored + s0.stored - s.stored, 1e-13),
                  "R2 mass conserved, tau " + std::to_string(tau));
            // R3: run to steady state.
            Flux st{};
            Flux o;
            for (int y = 0; y < 2000; ++y) o = linear_reservoir_year(st, in, tau, lam, P);
            bool ok3 = true;
            for (int n = 0; n < 3; ++n)
            {
                const double expect = (in.atoms[n] / in.weight + P[n] * tau) / (1.0 + lam[n] * tau);
                ok3 = ok3 && close_rel(o.atoms[n] / o.weight, expect, 1e-11);
            }
            check(ok3, "R3 steady state = (C_in + P tau)/(1 + lambda tau), tau " + std::to_string(tau));
        }

        // ---- R4: 30 km chain at 130 m/yr ---------------------------------------
        {
            const double eps = 0.1 * 2.65;    // 1 mm/yr = 0.1 cm/yr x 2.65 g cm^-3
            double c = steady_state_conc(sea[0], eps);
            const double c0 = c, tau = 30.0 / 130.0;
            for (int i = 0; i < 1000; ++i) c = (c + P[0] * tau) / (1.0 + lam[0] * tau);
            std::cout << "R4: 30 km at 130 m/yr in a 0.5 m layer, 1 mm/yr, sea level 60N: Be-10 +"
                      << 100.0 * (c / c0 - 1.0) << " % (transit time " << 1000 * tau << " yr)\n";
            check(c > c0, "R4 transit adds Be-10");
        }

        // ---- network checks ---------------------------------------------------------
        const auto tc = cosmo_storage_test::build(false);
        const std::vector<std::array<PathwayProduction, kNuclides>> prod{site(nc, 46.5, 8.0, 1500.0)};

        using Res = ActiveLayerParams::Resolution;
        for (Res res : {Res::reach, Res::pixel})
        {
        const std::string rn = res == Res::reach ? "[reach] " : "[pixel] ";
            // Z1: infinite velocity = instantaneous.
            {
                StorageNetwork a(*tc.flow, *tc.junctions, tc.sources), b(*tc.flow, *tc.junctions, tc.sources);
                ActiveLayerParams ap; ap.resolution = res; ap.virtual_velocity_m_yr = INFINITY;
                ActiveLayerModel al(a, tc.flow_length_m, prod, ap);
                if (res == Res::pixel) b.use_pixel_stepping();
                bool ok = true;
                for (int y = 0; y < 5; ++y)
                {
                    a.run_year(y, &al); b.run_year(y, nullptr);
                    for (std::int64_t k : a.channel_order()) ok = ok && same_flux(a.last_flux(k), b.last_flux(k));
                }
                check(ok, rn + "Z1 infinite virtual velocity: reference = instantaneous exactly");
            }
            // Z2: active layer + reach_capacity with no floods = active layer alone.
            {
                StorageNetwork a(*tc.flow, *tc.junctions, tc.sources), b(*tc.flow, *tc.junctions, tc.sources);
                ActiveLayerParams ap; ap.resolution = res;
                ActiveLayerModel al_a(a, tc.flow_length_m, prod, ap), al_b(b, tc.flow_length_m, prod, ap);
                ReachCapacityParams rp;
                rp.flood_anchor_return_period_1_yr = 1.0e12;
                rp.flood_anchor_return_period_2_yr = 2.0e12;
                ReachCapacityModel rc(a, tc.sources, tc.drainage_area_m2, tc.flow_length_m, prod, rp);
                CompositeStorageModel full({&al_a, &rc});
                bool ok = true;
                for (int y = 0; y < 100; ++y)
                {
                    a.run_year(y, &full); b.run_year(y, &al_b);
                    for (std::int64_t k : a.channel_order()) ok = ok && same_flux(a.last_flux(k), b.last_flux(k));
                }
                check(ok, rn + "Z2 no floods: full run = active-bed reference exactly");
            }
            // Y: Yanites eq. 29 at network scale.
            {
                auto p = prod;
                for (int n = 0; n < kNuclides; ++n) p[0][n].lambda = 0.0;
                StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
                ActiveLayerParams ap; ap.resolution = res;
                ActiveLayerModel al(net, tc.flow_length_m, p, ap);
                al.initialise_at_instantaneous(net);
                for (int y = 0; y < 6000; ++y) net.run_year(y, &al);
                double gained = 0.0, stored_w = 0.0, out_bulk = 0.0, stored_bulk = 0.0;
                for (std::int64_t k : net.channel_order())
                {
                    if (net.receiver(k) < 0)
                    {
                        gained += net.last_flux(k).atoms[0] - net.instantaneous()[k].atoms[0];
                        out_bulk += net.last_flux(k).bulk;
                    }
                }
                stored_w = al.total_stock().weight;
                stored_bulk = al.total_stock().bulk;
                const double Pa = al.production(net.links().front(), 0);
                std::cout << rn << "Y: network transit gain " << gained << " atoms/yr-units, P_a x stored quartz "
                          << Pa * stored_w << "; m_t = storage / throughput = " << stored_bulk / out_bulk << " yr\n";
                check(close_rel(gained, Pa * stored_w, 1e-9), rn + "Y Yanites eq. 29: C_T = P_o m_t (Little's law)");
            }

            // V: transit signal sign and velocity dependence.
            {
                std::int64_t outlet = -1;
                StorageNetwork probe(*tc.flow, *tc.junctions, tc.sources);
                for (std::int64_t k : probe.channel_order())
                    if (outlet < 0 || probe.instantaneous()[k].bulk > probe.instantaneous()[outlet].bulk) outlet = k;
                auto gain = [&](double v) {
                    StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
                    ActiveLayerParams ap; ap.resolution = res; ap.virtual_velocity_m_yr = v;
                    ActiveLayerModel al(net, tc.flow_length_m, prod, ap);
                    al.initialise_at_instantaneous(net);
                    for (int y = 0; y < 400; ++y) net.run_year(y, &al);
                    net.reset_report();
                    for (int y = 400; y < 500; ++y) net.run_year(y, &al);
                    return net.reported_concentration(0)[outlet] / net.instantaneous()[outlet].concentration(0) - 1.0;
                };
                const double g130 = gain(130.0), g1300 = gain(1300.0);
                std::cout << rn << "V: outlet Be-10 transit gain: " << 100 * g130 << " % at 130 m/yr, "
                          << 100 * g1300 << " % at 1300 m/yr\n";
                check(g130 > 0.0 && g1300 > 0.0 && g1300 < g130, rn + "V transit gain positive, smaller at higher velocity");
            }
        }

        // L: reach vs pixel resolution.
        {
            auto run = [&](Res res, const std::vector<std::array<PathwayProduction, kNuclides>>& p) {
                auto net = std::make_unique<StorageNetwork>(*tc.flow, *tc.junctions, tc.sources);
                ActiveLayerParams ap; ap.resolution = res;
                ActiveLayerModel al(*net, tc.flow_length_m, p, ap);
                al.initialise_at_instantaneous(*net);
                for (int y = 0; y < 3000; ++y) net->run_year(y, &al);
                net->reset_report();
                for (int y = 3000; y < 3100; ++y) net->run_year(y, &al);
                return std::array<std::vector<double>, 2>{net->reported_concentration(0), net->reported_concentration(2)};
            };
            auto p0 = prod;
            for (int n = 0; n < kNuclides; ++n) p0[0][n].lambda = 0.0;
            const auto a0 = run(Res::reach, p0), b0 = run(Res::pixel, p0);
            const auto a = run(Res::reach, prod), b = run(Res::pixel, prod);
            StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
            double worst0 = 0.0, worst_be = 0.0, worst_c = 0.0, worst_interior = 0.0;
            int n_out = 0;
            for (std::int64_t k : net.channel_order())
            {
                const double inst = net.instantaneous()[k].concentration(0);
                if (net.is_link_outlet(k))
                {
                    ++n_out;
                    worst0 = std::max({worst0, std::fabs(a0[0][k] / b0[0][k] - 1.0), std::fabs(a0[1][k] / b0[1][k] - 1.0)});
                    worst_be = std::max(worst_be, std::fabs(a[0][k] / b[0][k] - 1.0));
                    worst_c = std::max(worst_c, std::fabs(a[1][k] / b[1][k] - 1.0));
                }
                else
                    worst_interior = std::max(worst_interior, std::fabs((a[0][k] - b[0][k]) / inst));
            }
            std::cout << "L: " << n_out << " link outlets; no decay worst rel diff " << worst0
                      << "; with decay Be-10 " << worst_be << ", C-14 " << worst_c
                      << "; interior pixels Be-10 diff / instantaneous up to " << worst_interior << "\n";
            check(n_out > 50 && worst0 < 1e-9, "L reach = pixel at every link outlet with no decay");
        }
        // G: reach active layer with a per-pixel model is refused.
        {
            struct PerPixel : StorageModel { bool acts_on_pixels() const override { return true; } } pp;
            StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
            ActiveLayerParams ap;
            ActiveLayerModel al(net, tc.flow_length_m, prod, ap);
            CompositeStorageModel both({&al, &pp});
            bool refused = false;
            try { net.run_year(0.0, &both); } catch (const std::invalid_argument&) { refused = true; }
            check(refused, "G reach active layer with a per-pixel model refused");
        }
        // N
        {
            StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
            auto refused = [&](ActiveLayerParams q) {
                try { ActiveLayerModel m(net, tc.flow_length_m, prod, q); }
                catch (const std::invalid_argument&) { return true; }
                return false;
            };
            ActiveLayerParams q; q.virtual_velocity_m_yr = 0.0;
            check(refused(q), "N zero virtual velocity refused");
            q = {}; q.water_depth_m = -1.0;
            check(refused(q), "N negative water depth refused");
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
