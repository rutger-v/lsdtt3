// test_cosmo_storage_detectability.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Stage 0 of the cosmogenic sand-storage tracer (detectability). The closed forms in lsdtt_cosmo_storage_detectability_cpu are
// written against per-pathway production so that the CRONUS emulator schemes
// can use them; for every non-emulator scheme they must be the particle's own
// numbers.
//
//   V1   burial, steady state (point and depth-averaged) and step change equal
//        lsdtt_crn_particle for Braucher, BraucherBorchers, Granger, Schaller
//        and newCRONUS, all three nuclides, at S = 1, 3 and 10, to 1e-12
//        relative                                                 (metamorphic)
//   V1a  tau_eff is the surface steady state over total production, equals
//        sum_i F_i Gamma_i / (eps + Gamma_i lambda) written independently, and
//        the two nuclides' tau_eff are equal at the reported crossover
//                                                    (exact_solution, property)
//   V1b  inverting a steady-state concentration returns the erosion rate;
//        the steady-erosion and constant-exposure lines both end at the
//        saturation concentration sum P / lambda; exposure starts as P t;
//        burial with no production is pure decay                (exact_solution)
//   V1c  stone: one scaling factor for every nuclide, so P_C14 / P_Be10 is the
//        same at every site; lsdn: nuclide-specific, so it varies; emulator
//        spallation is p0_spallation * S * topo and its muon terms are the
//        site's cronus_emulator_terms                       (property, metamorphic)
//   N    unknown schemes, mismatched emulator/scaling pairs and lsdn without
//        the grids are refused                                         (negative)
//
// Usage: lsdtt-test-cosmo-storage-detectability <crn_parameters.nc>
// -----------------------------------------------------------------------------

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_cosmo_storage_detectability_cpu.hpp"
#include "../../src/cpu/lsdtt_crn_parameters.hpp"
#include "../../src/cpu/lsdtt_crn_particle.hpp"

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

std::string num(double v) { return std::to_string(v); }

const char* kNames[3] = {"Be10", "Al26", "C14"};
const Nuclide kNuc[3] = {Nuclide::Be10, Nuclide::Al26, Nuclide::C14};

double particle_conc(const lsdtt_crn_particle& p, int k)
{
    return k == 0 ? p.get_conc_10Be() : k == 1 ? p.get_conc_26Al() : p.get_conc_14C();
}

PathwayProduction production_like_particle(const std::string& scheme, double S, int k)
{
    lsdtt_crn_parameters p;
    p.reset_scaling(scheme);
    p.scale_F_values(S, kNames[k]);
    PathwayProduction out;
    const double P0 = k == 0 ? p.get_P0_10Be() : k == 1 ? p.get_P0_26Al() : p.get_P0_14C();
    out.lambda = k == 0 ? p.get_lambda_10Be() : k == 1 ? p.get_lambda_26Al()
                                                       : p.get_lambda_14C();
    for (int i = 0; i < 4; ++i)
    {
        const double F = k == 0 ? p.get_F_10Be(i) : k == 1 ? p.get_F_26Al(i) : p.get_F_14C(i);
        out.P[i] = P0 * F;
        out.Gamma[i] = p.get_Gamma(i);
    }
    return out;
}

// ---- V1 -------------------------------------------------------------------
void test_v1_matches_particle()
{
    const std::vector<std::string> schemes = {"Braucher", "BraucherBorchers", "Granger",
                                              "Schaller", "newCRONUS"};
    const double eps_list[] = {2.65e-3, 2.65e-2, 2.65e-1};   // 0.01, 0.1, 1 mm/yr at 2650
    const double d_list[]   = {0.0, 90.0, 360.0, 1800.0};    // g cm^-2
    const double t_list[]   = {10.0, 1000.0, 30000.0};
    const double S_list[]   = {1.0, 3.0, 10.0};

    for (const std::string& scheme : schemes)
        for (double S : S_list)
        {
            // One params object per nuclide, as the kernels do.
            for (int k = 0; k < 3; ++k)
            {
                lsdtt_crn_parameters pk;
                pk.reset_scaling(scheme);
                pk.scale_F_values(S, kNames[k]);
                const PathwayProduction pp = production_like_particle(scheme, S, k);
                const std::string tag = scheme + " S=" + num(S) + " " + kNames[k];

                for (double eps : eps_list)
                {
                    for (double d : d_list)
                    {
                        // steady state at depth
                        lsdtt_crn_particle part(d);
                        part.init_ss_all(eps, pk);
                        check(close_rel(steady_state_conc(pp, eps, d), particle_conc(part, k), 1e-12),
                              "V1 steady state " + tag + " eps " + num(eps) + " d " + num(d));

                        // depth-averaged slab 0..d
                        if (d > 0.0)
                        {
                            lsdtt_crn_particle slab;
                            if (k == 0) slab.update_10Be_ss(eps, pk, 0.0, d);
                            if (k == 1) slab.update_26Al_ss(eps, pk, 0.0, d);
                            if (k == 2) slab.update_14C_ss(eps, pk, 0.0, d);
                            check(close_rel(steady_state_conc_depth_average(pp, eps, 0.0, d),
                                            particle_conc(slab, k), 1e-12),
                                  "V1 slab average " + tag + " d " + num(d));
                        }

                        // burial at fixed depth (the particle's update_conc with
                        // zero erosion), starting from the surface steady state
                        for (double t : t_list)
                        {
                            lsdtt_crn_particle b(d);
                            b.set_conc_10Be(1.0e5); b.set_conc_26Al(7.0e5); b.set_conc_14C(2.0e5);
                            const double c0 = particle_conc(b, k);
                            b.update_conc(t, 0.0, pk);
                            check(close_rel(buried_conc(pp, c0, d, t), particle_conc(b, k), 1e-12),
                                  "V1 burial " + tag + " d " + num(d) + " t " + num(t));
                        }
                    }
                    // step change: particle starts at eps_new * t in the old profile
                    for (double fac : {0.25, 4.0})
                        for (double t : t_list)
                        {
                            const double eps_new = eps * fac;
                            lsdtt_crn_particle s(eps_new * t);
                            s.init_ss_all(eps, pk);
                            s.update_conc(t, eps_new, pk);
                            check(close_rel(step_change_conc(pp, eps, eps_new, t),
                                            particle_conc(s, k), 1e-12),
                                  "V1 step change " + tag + " x" + num(fac) + " t " + num(t));
                        }
                }
            }
        }
}

// ---- V1a ------------------------------------------------------------------
void test_v1a_tau_eff()
{
    for (double S : {1.0, 3.0, 10.0})
    {
        const PathwayProduction be = production_like_particle("BraucherBorchers", S, 0);
        const PathwayProduction c  = production_like_particle("BraucherBorchers", S, 2);
        for (double eps : {1e-4, 2.65e-3, 2.65e-2, 2.65e-1, 2.0})
        {
            for (const PathwayProduction* p : {&be, &c})
            {
                double indep = 0.0;
                for (int i = 0; i < 4; ++i)
                    indep += (p->P[i] / p->total()) * p->Gamma[i]
                           / (eps + p->Gamma[i] * p->lambda);
                check(close_rel(tau_eff(*p, eps), indep, 1e-13),
                      "V1a tau_eff independent form S=" + num(S) + " eps " + num(eps));
                const double ms = muon_share_of_inherited(*p, eps);
                check(ms > 0.0 && ms < 1.0, "V1a muon share in (0,1)");
            }
        }
        const double x = tau_crossover_eff_erate(c, be);
        check(std::isfinite(x), "V1a crossover found S=" + num(S));
        if (std::isfinite(x))
            check(close_rel(tau_eff(c, x), tau_eff(be, x), 1e-9),
                  "V1a tau_eff equal at crossover S=" + num(S));
        // below the crossover C-14 integrates faster, above it slower
        if (std::isfinite(x))
        {
            check(tau_eff(c, 0.3 * x) < tau_eff(be, 0.3 * x), "V1a C14 faster below crossover");
            check(tau_eff(c, 3.0 * x) > tau_eff(be, 3.0 * x), "V1a C14 slower above crossover");
        }
    }
    // spallation only: no muon share
    PathwayProduction sp;
    sp.lambda = 5e-7; sp.P[0] = 4.0; sp.Gamma[0] = 160.0;
    sp.Gamma[1] = sp.Gamma[2] = sp.Gamma[3] = 1000.0;
    check(muon_share_of_inherited(sp, 0.01) == 0.0, "V1a spallation-only muon share is 0");
    check(close_rel(tau_eff(sp, 0.01), 160.0 / (0.01 + 160.0 * 5e-7), 1e-14),
          "V1a spallation-only tau = Gamma/(eps + Gamma lambda)");
}

// ---- V1b ------------------------------------------------------------------
void test_v1b_inversion_and_island()
{
    for (const char* scheme_c : {"BraucherBorchers", "Granger"})
        for (int k = 0; k < 3; ++k)
        {
            const std::string scheme = scheme_c;
            const PathwayProduction p = production_like_particle(scheme, 3.0, k);
            for (double eps : {1e-5, 3e-4, 2.65e-3, 2.65e-2, 0.3, 5.0})
            {
                const double c = steady_state_conc(p, eps);
                check(close_rel(apparent_eff_erate(p, c), eps, 1e-9),
                      "V1b inversion round trip " + scheme + " " + kNames[k] + " eps " + num(eps));
            }
            const double sat = p.total() / p.lambda;
            check(close_rel(steady_state_conc(p, 0.0), sat, 1e-12),
                  "V1b steady line ends at saturation " + std::string(kNames[k]));
            check(close_rel(exposure_conc(p, 1e12), sat, 1e-9),
                  "V1b exposure line ends at saturation " + std::string(kNames[k]));
            check(close_rel(exposure_conc(p, 1e-3), p.total() * 1e-3, 1e-6),
                  "V1b exposure starts as P t " + std::string(kNames[k]));
            check(close_rel(buried_conc(p, 1000.0, 1e9, 5000.0),
                            1000.0 * std::exp(-p.lambda * 5000.0), 1e-12),
                  "V1b deep burial is pure decay " + std::string(kNames[k]));
            check(std::isnan(apparent_eff_erate(p, 2.0 * sat)),
                  "V1b concentration above saturation is not invertible");
        }
}

// ---- V1c and N --------------------------------------------------------------
void test_v1c_production_choices(const CrnNcData& nc)
{
    const std::vector<SiteSpec> sites = {
        {60.4, 5.3, 0.0, 1.0}, {46.5, 8.0, 2000.0, 1.0}, {-17.0, -67.5, 4000.0, 1.0}};

    ProductionChoice stone{"stone", "BraucherBorchers", "ERA40"};
    std::vector<double> r_stone;
    for (const SiteSpec& s : sites)
    {
        const SiteProduction sp = build_site_production(s, stone, nc);
        check(sp.scaling[0] == sp.scaling[1] && sp.scaling[1] == sp.scaling[2],
              "V1c stone: one scaling factor for every nuclide");
        lsdtt_crn_parameters ref;
        check(sp.scaling[0] == ref.stone2000sp(s.latitude_deg, sp.pressure_hpa, 1.0),
              "V1c stone scaling is stone2000sp at the site pressure");
        r_stone.push_back(sp.of(Nuclide::C14).total() / sp.of(Nuclide::Be10).total());
    }
    // Under stone the Vermeesch redistribution keeps total = P0 * S for both
    // nuclides, so the production ratio is the same everywhere.
    for (double r : r_stone)
        check(close_rel(r, r_stone[0], 1e-9), "V1c stone: P_C14/P_Be10 site-independent");

    if (nc.lsdn_loaded)
    {
        ProductionChoice lsdn{"lsdn", "BraucherBorchers", "ERA40"};
        std::vector<double> r_lsdn;
        for (const SiteSpec& s : sites)
        {
            const SiteProduction sp = build_site_production(s, lsdn, nc);
            lsdtt_crn_parameters ref;
            for (int k = 0; k < 3; ++k)
                check(close_rel(sp.scaling[k],
                                ref.lsdn_scaling(kNames[k], s.latitude_deg, s.longitude_deg,
                                                 sp.pressure_hpa, 0.0, nc), 1e-15),
                      "V1c lsdn scaling is lsdn_scaling per nuclide");
            r_lsdn.push_back(sp.of(Nuclide::C14).total() / sp.of(Nuclide::Be10).total());
        }
        double spread = 0.0;
        for (double r : r_lsdn) spread = std::max(spread, std::fabs(r / r_lsdn[0] - 1.0));
        std::cout << "  V1c lsdn: max relative spread of P_C14/P_Be10 over sites = "
                  << spread << "\n";
        check(spread > 1e-4, "V1c lsdn: P_C14/P_Be10 varies between sites");

        // emulator, LSDn spallation
        ProductionChoice emu{"lsdn", "cronusEmulatorLSDn", "ERA40"};
        SiteSpec s = sites[2]; s.topo_shielding = 0.9;
        const SiteProduction sp = build_site_production(s, emu, nc);
        for (int k = 0; k < 3; ++k)
        {
            const CronusEmulatorTerms e = lsdtt_crn_parameters::cronus_emulator_terms(
                kNames[k], sp.pressure_hpa, true,
                lsdtt_crn_parameters::cronus_emulator_lsdn_slhl_reference(nc, kNames[k]));
            check(close_rel(sp.nuclide[k].P[0], e.p0_spallation * sp.scaling[k] * 0.9, 1e-15),
                  "V1c emulator spallation = p0_sp * S * topo");
            for (int m = 0; m < 3; ++m)
                check(sp.nuclide[k].P[m + 1] == e.p_mu[m] &&
                      sp.nuclide[k].Gamma[m + 1] == e.gamma_mu[m],
                      "V1c emulator muon terms are cronus_emulator_terms (no topo)");
        }
    }
    else
    {
        std::cerr << "FAIL: the crn_parameters.nc given has no LSDn grids\n";
        ++g_checks; ++g_failures;
    }

    // emulator, Stone spallation
    {
        ProductionChoice emu{"stone", "cronusEmulatorSt", "ERA40"};
        const SiteProduction sp = build_site_production(sites[1], emu, nc);
        const CronusEmulatorTerms e = lsdtt_crn_parameters::cronus_emulator_terms(
            "Be10", sp.pressure_hpa, false, 0.0);
        check(close_rel(sp.nuclide[0].P[0], e.p0_spallation * sp.scaling[0], 1e-15),
              "V1c cronusEmulatorSt spallation = p0_sp * S");
    }

    // N: refusals
    auto refused = [&](const ProductionChoice& c, const CrnNcData& n, const std::string& what)
    {
        bool threw = false;
        try { (void)build_site_production(sites[0], c, n); }
        catch (const std::invalid_argument&) { threw = true; }
        check(threw, "N refused: " + what);
    };
    refused({"stone", "NoSuchScheme", "ERA40"}, nc, "unknown muon scheme");
    refused({"mystery", "BraucherBorchers", "ERA40"}, nc, "unknown scaling scheme");
    refused({"stone", "BraucherBorchers", "moon"}, nc, "unknown atmosphere");
    refused({"lsdn", "cronusEmulatorSt", "ERA40"}, nc, "cronusEmulatorSt with lsdn");
    refused({"stone", "cronusEmulatorLSDn", "ERA40"}, nc, "cronusEmulatorLSDn with stone");
    CrnNcData empty;
    refused({"lsdn", "BraucherBorchers", "ERA40"}, empty, "lsdn without grids");
}

}  // namespace

int main(int argc, char* argv[])
{
    if (argc < 2)
    {
        std::cerr << "Usage: lsdtt-test-cosmo-storage-detectability <crn_parameters.nc>\n";
        return 2;
    }
    try
    {
        test_v1_matches_particle();
        test_v1a_tau_eff();
        test_v1b_inversion_and_island();
        const CrnNcData nc = lsdtt_crn_parameters::load_nc_data(argv[1]);
        test_v1c_production_choices(nc);
    }
    catch (const std::exception& e)
    {
        std::cerr << "FAIL: unexpected exception: " << e.what() << "\n";
        return 1;
    }
    std::cout << g_checks << " checks, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}
