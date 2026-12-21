// test_cosmo_storage_reach_capacity.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// reach_capacity storage model on the shared synthetic network.
//
//   G   width law: W_c(4 km^2) = 1 m and W_c(694 km^2) = 10 m with the default
//       back-fitted coefficients; a link's floor area is the sum over its
//       pixels of 10 W_c(A) times the flow length             (exact_solution)
//   Z   with no events the routed flux is the instantaneous flux at every
//       channel pixel: the storage signal is exactly zero      (metamorphic)
//   B   sediment budget: summed over the run, network outflow = supply +
//       borrowed event supply - withheld - change in storage, to 1e-9 (property)
//   E   equilibrium: after spin-up the network fill stays near the target
//       fraction; individual links both gain and lose           (property)
//   X   relaxed mode raises the fill when the target drifts up (property)
//   S   same seed -> identical outflow; another seed -> different
//                                                               (metamorphic)
//   F   stored fraction is in [0, 1] everywhere and non-zero at the outlet;
//       every residence time is >= 0 and the residence record covers the
//       released mass                                           (property)
//   L   flood law: the Gumbel reduced variate of a return period T is
//       -ln(-ln(1 - 1/T)); the package (years of mean load) passes through
//       both anchors and is zero below the threshold flood (about 7.8 yr by
//       default); with packages in years of load the long-term supply equals
//       the erosion budget (outflow / supply within 2 %); in
//       basin-wide mode the share of years with a flood above the threshold
//       matches the Gumbel exceedance probability; per-link floods give a
//       different history                        (exact_solution, property)
//   N   out-of-range parameters are refused                     (negative)
//
// Usage: lsdtt-test-cosmo-storage-reach-capacity <crn_parameters.nc>
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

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

std::vector<std::array<PathwayProduction, kNuclides>> production(const CrnNcData& nc)
{
    ProductionChoice choice;
    SiteSpec site;
    site.latitude_deg = 46.5; site.longitude_deg = 8.0; site.elevation_m = 1500.0;
    const SiteProduction sp = build_site_production(site, choice, nc);
    return {{sp.of(Nuclide::Be10), sp.of(Nuclide::Al26), sp.of(Nuclide::C14)}};
}

struct RunResult
{
    double outflow_g = 0.0, supply_g = 0.0;
    std::vector<double> fill_samples;
    double stored_start = 0.0, stored_end = 0.0;
    ReachCapacityTotals totals;
    int links_gained = 0, links_lost = 0;
    std::vector<double> outlet_stored_fraction;
    double outlet_be10_ratio = 0.0;   // routed / instantaneous at the largest outlet
};

RunResult run(const cosmo_storage_test::TestCase& tc,
              const std::vector<std::array<PathwayProduction, kNuclides>>& prod,
              const ReachCapacityParams& p, int spin_up, int years, bool relaxed = false)
{
    StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
    ReachCapacityModel m(net, tc.sources, tc.drainage_area_m2, tc.flow_length_m, prod, p);
    for (int y = 0; y < spin_up; ++y) net.run_year(y, &m);
    if (relaxed) m.start_relaxed(spin_up);
    net.reset_report();
    m.reset_totals();

    std::vector<std::int64_t> outlets;
    double supply_per_year = 0.0;
    for (std::int64_t k : net.channel_order())
    {
        supply_per_year += net.lateral(k).bulk;
        const std::int64_t r = tc.flow->receiver_of_unchecked(k);
        if (r < 0 || !tc.junctions->is_channel(r)) outlets.push_back(k);
    }
    std::int64_t big = outlets.front();
    for (std::int64_t k : outlets)
        if (net.instantaneous()[k].bulk > net.instantaneous()[big].bulk) big = k;

    RunResult rr;
    rr.stored_start = m.total_stored_g();
    std::vector<double> link_start;
    for (std::int32_t l : net.links()) link_start.push_back(m.stored_g(l));
    for (int y = spin_up; y < spin_up + years; ++y)
    {
        net.run_year(y, &m);
        for (std::int64_t k : outlets) rr.outflow_g += net.last_flux(k).bulk;
        if ((y - spin_up) % 200 == 199) rr.fill_samples.push_back(m.total_stored_g() / m.total_capacity_g());
    }
    rr.supply_g = supply_per_year * years;
    rr.stored_end = m.total_stored_g();
    rr.totals = m.totals();
    for (std::size_t i = 0; i < net.links().size(); ++i)
    {
        const double d = m.stored_g(net.links()[i]) - link_start[i];
        if (d > 0.0) ++rr.links_gained;
        if (d < 0.0) ++rr.links_lost;
    }
    rr.outlet_stored_fraction = net.reported_stored_fraction();
    const std::vector<double> be = net.reported_concentration(0);
    rr.outlet_be10_ratio = be[big] / net.instantaneous()[big].concentration(0);
    // Residence record covers the released mass.
    double res_mass = 0.0;
    bool res_ok = true;
    for (const auto& piece : m.residence()) { res_mass += piece.first; res_ok = res_ok && piece.second >= 0.0; }
    check(res_ok && close_rel(res_mass, rr.totals.released_g, 1e-9),
          "F residence record covers the released mass, all ages >= 0");
    std::vector<double> ages;
    for (const auto& piece : m.residence()) ages.push_back(piece.second);
    std::sort(ages.begin(), ages.end());
    if (!ages.empty())
        std::cout << "  residence pieces " << ages.size() << ": median " << ages[ages.size() / 2]
                  << " yr, 90th " << ages[ages.size() * 9 / 10] << " yr, max " << ages.back() << " yr\n";
    return rr;
}

}  // namespace

int main(int argc, char* argv[])
{
    if (argc < 2)
    {
        std::cerr << "Usage: lsdtt-test-cosmo-storage-reach-capacity <crn_parameters.nc>\n";
        return 2;
    }
    try
    {
        const CrnNcData nc = lsdtt_crn_parameters::load_nc_data(argv[1]);
        const auto prod = production(nc);
        const auto tc = cosmo_storage_test::build(false);

        // ---- G ---------------------------------------------------------------
        {
            StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
            ReachCapacityParams p;
            ReachCapacityModel m(net, tc.sources, tc.drainage_area_m2, tc.flow_length_m, prod, p);
            check(close_rel(m.channel_width_m(4.0e6), 1.0, 1e-3), "G W_c(4 km^2) = 1 m");
            check(close_rel(m.channel_width_m(694.0e6), 10.0, 1e-3), "G W_c(694 km^2) = 10 m");
            bool area_ok = true;
            for (std::int32_t l : net.links())
            {
                double a = 0.0;
                for (std::int64_t k : net.link_pixels(l))
                    a += 10.0 * 1.1265e-3 * std::pow(tc.drainage_area_m2[k], 0.4466) * tc.flow_length_m[k];
                area_ok = area_ok && close_rel(m.floor_area_m2(l), a, 1e-12);
            }
            check(area_ok, "G link floor area = sum of 10 W_c(A) x flow length");
        }

        // ---- L: flood law -----------------------------------------------------
        {
            StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
            ReachCapacityParams p;
            ReachCapacityModel m(net, tc.sources, tc.drainage_area_m2, tc.flow_length_m, prod, p);
            const double y10 = ReachCapacityModel::gumbel_reduced_variate(10.0);
            const double y100 = ReachCapacityModel::gumbel_reduced_variate(100.0);
            check(close_rel(y10, -std::log(-std::log(0.9)), 1e-14)
                  && close_rel(y100, -std::log(-std::log(0.99)), 1e-14), "L Gumbel reduced variate");
            check(close_rel(m.flood_load_years(y10), 0.5, 1e-12)
                  && close_rel(m.flood_load_years(y100), 5.0, 1e-12), "L package passes the anchors");
            // Threshold: L(y0) = 0.
            const double b = 4.5 / (y100 - y10), y0 = y10 - 0.5 / b;
            const double T0 = 1.0 / (1.0 - std::exp(-std::exp(-y0)));
            std::cout << "  threshold flood: " << T0 << " yr\n";
            check(m.flood_load_years(y0 - 1e-6) == 0.0 && m.flood_load_years(y0 + 1e-3) > 0.0,
                  "L no package below the threshold flood");
            const int years = 20000;
            for (int y = 0; y < years; ++y) net.run_year(y, &m);
            const double share = double(m.totals().n_flood_years) / years;
            const double expect = 1.0 / T0;
            const double sd = std::sqrt(expect * (1.0 - expect) / years);
            std::cout << "  share of years with a flood above the threshold: " << share
                      << " (Gumbel " << expect << ")\n";
            check(std::fabs(share - expect) < 4.0 * sd, "L basin-wide flood frequency matches Gumbel (4 sd)");
        }

        // ---- Z ---------------------------------------------------------------
        {
            StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
            ReachCapacityParams p;
            p.flood_anchor_return_period_1_yr = 1.0e12;   // threshold far beyond any draw
            p.flood_anchor_return_period_2_yr = 2.0e12;
            ReachCapacityModel m(net, tc.sources, tc.drainage_area_m2, tc.flow_length_m, prod, p);
            for (int y = 0; y < 50; ++y) net.run_year(y, &m);
            bool z_ok = m.totals().n_deposits == 0;
            for (std::int64_t k : net.channel_order())
            {
                const Flux& a = net.last_flux(k);
                const Flux& b = net.instantaneous()[k];
                z_ok = z_ok && close_rel(a.bulk, b.bulk, 1e-12) && a.stored == 0.0;
                for (int n = 0; n < 3; ++n) z_ok = z_ok && close_rel(a.atoms[n], b.atoms[n], 1e-12);
            }
            check(z_ok, "Z no events: storage signal is zero at every channel pixel");
        }

        // ---- B, E, F, S --------------------------------------------------------
        ReachCapacityParams p;
        std::cout << "equilibrium run (spin-up 3000 yr, 5000 yr reported):\n";
        const RunResult a = run(tc, prod, p, 3000, 5000);
        const double rhs = a.supply_g + a.totals.borrowed_g - a.totals.withheld_g
                           - (a.stored_end - a.stored_start);
        std::cout << "  outflow / supply " << a.outflow_g / a.supply_g
                  << "; borrowed " << a.totals.borrowed_g / a.supply_g
                  << ", withheld " << a.totals.withheld_g / a.supply_g << " of supply; deposits "
                  << a.totals.n_deposits << ", removals " << a.totals.n_removals << "\n";
        check(close_rel(a.outflow_g, rhs, 1e-9), "B outflow = supply + borrowed - withheld - d(storage)");
        check(std::fabs(a.outflow_g / a.supply_g - 1.0) < 0.02, "L long-term outflow = supply within 2 %");

        double fmin = 1.0, fmax = 0.0;
        for (double f : a.fill_samples) { fmin = std::min(fmin, f); fmax = std::max(fmax, f); }
        std::cout << "  network fill " << fmin << " .. " << fmax << " (target 0.5); links gained "
                  << a.links_gained << ", lost " << a.links_lost << "\n";
        check(fmin > 0.35 && fmax < 0.65, "E network fill stays near the target after spin-up");
        check(a.links_gained > 0 && a.links_lost > 0, "E some links gain while others lose");
        bool f_ok = true;
        double f_max = 0.0;
        for (double f : a.outlet_stored_fraction) { f_ok = f_ok && f >= 0.0 && f <= 1.0 + 1e-12; f_max = std::max(f_max, f); }
        check(f_ok && f_max > 0.0, "F stored fraction in [0, 1] and non-zero somewhere");
        std::cout << "  largest outlet: routed / instantaneous Be-10 = " << a.outlet_be10_ratio << "\n";

        const RunResult a2 = run(tc, prod, p, 3000, 5000);
        check(a2.outflow_g == a.outflow_g, "S same seed gives identical outflow");
        ReachCapacityParams p3 = p;
        p3.seed = 99;
        const RunResult a3 = run(tc, prod, p3, 3000, 5000);
        check(a3.outflow_g != a.outflow_g, "S another seed gives a different outflow");

        ReachCapacityParams pl = p;
        pl.basin_wide_floods = false;
        std::cout << "per-link floods:\n";
        const RunResult al = run(tc, prod, pl, 3000, 5000);
        std::cout << "  outflow / supply " << al.outflow_g / al.supply_g << "; borrowed "
                  << al.totals.borrowed_g / al.supply_g << " of supply\n";
        check(al.outflow_g != a.outflow_g, "L per-link floods give a different history");

        // ---- X: relaxed mode ---------------------------------------------------
        ReachCapacityParams pr = p;
        pr.target_fill_drift_per_kyr = 0.1;
        std::cout << "relaxed run (target +0.1 per kyr):\n";
        const RunResult r = run(tc, prod, pr, 3000, 3000, true);
        std::cout << "  fill at end " << r.fill_samples.back() << " (start "
                  << r.fill_samples.front() << ")\n";
        check(r.fill_samples.back() > r.fill_samples.front() + 0.15, "X relaxed mode raises the fill");

        // ---- N -------------------------------------------------------------------
        {
            StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
            auto refused = [&](ReachCapacityParams q) {
                try { ReachCapacityModel m(net, tc.sources, tc.drainage_area_m2, tc.flow_length_m, prod, q); }
                catch (const std::invalid_argument&) { return true; }
                return false;
            };
            ReachCapacityParams q = p; q.max_storage_thickness_m = 0.0;
            check(refused(q), "N zero storage thickness refused");
            q = p; q.withhold_fraction = 0.0;
            check(refused(q), "N zero withhold fraction refused");
            q = p; q.target_fill_fraction = 1.5;
            check(refused(q), "N target fill above 1 refused");
            q = p; q.flood_anchor_return_period_2_yr = 5.0;
            check(refused(q), "N flood anchors out of order refused");
            q = p; q.flood_anchor_load_years_2 = 0.1;
            check(refused(q), "N flood thickness not increasing refused");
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
