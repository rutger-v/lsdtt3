// test_cosmo_storage_event_fill.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// event_fill storage model of the cosmogenic sand-storage tracer.
//
// Part F, the floor primitives (EventFillFloor):
//   F1    splitting a strip gives two strips bitwise equal to it whose widths
//         sum to it; merge_neighbours restores one strip; bare strips merge,
//         strips with different stacks do not; a split within 1e-12 of a
//         boundary snaps to it                                  (metamorphic)
//   F2    2000 random operations (seed 20261209, inert production): per
//         class, deposited mass and atoms = released + stored to 1e-12;
//         widths sum to 1 and none is negative                  (property)
//   T-V5  (primitive) a uniform fill cut down by delta a year in the slot:
//         exported bulk s F delta and quartz atoms against the closed form
//         X_k, to 1e-12, Be-10, Al-26, C-14; one cut to bedrock = the whole
//         column after T + 1 yr                                 (exact_solution)
//   T-V6a a cut to bedrock through three different strips delivers the
//         strips' atoms per unit area times the removed area (1e-13); the
//         uncut part of the split strip is bitwise the original (exact_solution)
//   T-V6b proportional removal of whole columns, k = 0.02 a year, new columns
//         of 360 g cm^-2 at the far side: the exported concentration is
//         C_in E + Pbar (1 - E) / lambda (Yanites et al. 2009, exact annual
//         form) to 1e-10; the continuous Yanites value is reported
//                                                               (exact_solution)
//   T-V8  transit time T vs inventory age (inert production), each to 1e-12
//         on its closed form: (a) constant hazard: g(n) = S(n) / E[T],
//         M0 = Q0 E[T] (Little); (b) increasing hazard: every T = N, g
//         uniform, mean age (N - 1)/2 < E[T]; (c) decreasing hazard (two
//         floors pooled): hazard = closed form over 1..500, strictly
//         decreasing where double precision resolves it (n <= 46), CV > 1,
//         mean age > E[T]; in all three sum_n n S(n) = E[T(T - 1)] / 2
//                                                     (exact_solution, property)
//
// Part R, one link (EventFillReach) and residence statistics:
//   T-V5  (reach) deposit H, then evolve_year with riser 0 and no flush: the
//         T-V5 closed form with T = 0, to 1e-12                 (exact_solution)
//   R1    phase 1 then phase 2 (Croissant et al. 2017), uniform fill: exported
//         share s0 min(n delta, H)/H for n < K1 = ceil(H/delta), then
//         min(1, s0 + (n - K1 + 1) 2 r_b / W) every year to 1e-12, for H/delta
//         integer and not, and for the proportional order       (exact_solution)
//   R2    stranded fraction 0.1: after 1e4 yr (with a debris flow over the
//         whole floor and flushes) the floor keeps exactly the outer 0.1, its
//         stack bitwise untouched, in both orders               (property)
//   R3    nearest_first and proportional export the same mass every year and
//         different atoms when the strips differ in age (> 1e-3) (metamorphic)
//   R4    flushes on GumbelFloodForcing(seed 7, basin), T_f = 10, over
//         20 000 yr: 2000 +- 4 sqrt(20000 0.1 0.9) = +- 170 flush years
//                                                               (property)
//   R5    residence_statistics on geometric weights p(1-p)^(m-1), p = 0.01:
//         mean 100 and CV sqrt(1 - p) to 1e-9, median 69 and P90 230 exactly;
//         tail slope of an exactly sampled power law t^-0.777 to 1e-9
//                                                               (exact_solution)
//   T-V11 (seed 20261209, 200 000 yr, inert): events with probability 0.01 a
//         year, each scouring the whole floor and depositing 90 g cm^-2:
//         geometric transit, mean 100 within 4 sigma_T / sqrt(n); CV 0.995
//         and P90/median 230/69 within 4 batch-means SE (20 batches of
//         10 000 yr); mass conserved                            (property)
//   A2    same stream, a 5 m path in a 20 m floor, incision 0.1 m/yr, riser
//         0.02 m/yr per bank: margins survive (Lancaster & Casebeer 2007), so
//         CV - 1 > 4 SE and P90/median - 3.32 > 4 SE; tail slope for
//         t >= 126 yr reported                                  (property)
//   N     out-of-range arguments are refused                    (negative)
//
// Part N, the network model (EventFillModel) on a tilted 129 x 129
// diamond-square network (threshold 40 pixels, reach active bed, hollows of
// 2000 m^3 failing in storms of T_s = 10 yr, R = 200 yr, seed 7):
//   N1  link_mean_gradient on a 40 x 60 plane falling 0.05 m/m: every link
//       = 0.05 to 1e-12; the one-pixel outlet links on the edge are 0
//                                                               (exact_solution)
//   N2  run_three, event_fill with no hollows and no events: full = reference
//       bitwise at every pixel, all nuclides; storage signal and stored
//       fraction exactly 0 (T-V14). Hollows that never fail (R = 0):
//       event_fill + hollows = none + hollows, bitwise        (metamorphic)
//   N3  inert production, 2000 yr, failures and two landslides (one on the
//       trunk, one in a steep hollow link in a year its hollow fails, so it is
//       scoured): lateral + borrowed - withheld = outlets + active bed +
//       hollows + event fill, mass and atoms, 1e-12; floor balance per class
//       and in bulk, 1e-12                                       (property)
//   N4  sheet, G_dep = the median link gradient, landslides in steep hollow
//       links and one prescribed debris flow: every year, the debris-flow
//       deposit in each link with g < G_dep = the wedges and prescribed flows
//       whose first link with g < G_dep (walking link_receiver, found here) it
//       is, plus the scour of the steep links on their way (1e-12); export
//       likewise; no deposit in steep links; no scour where flows stop
//                                                               (property)
//   N4b a debris-flow path narrower than the slot (0.25 < 0.3) leaves fill in
//       [0.25, 0.3) above z_c = 0; the next incision takes it in one cut; with
//       no incision and proportional retreat it stays          (exact_solution)
//   N5  wedge, l = 500 m, first failure year (empty floors, no scour):
//       deposit per link = M0 prod exp(-L_j/l) (1 - exp(-L_k/l)), terminus the
//       rest, 1e-12                                             (exact_solution)
//   N6  G_dep = 0: every year the outlet flux exceeds that of a run whose sink
//       discards the wedges by exactly the wedges (1e-12 of the outlet flux);
//       debris_flow_exported_g = the wedges; nothing stored      (metamorphic)
//   N7  immediate release: active bed v = 1e24 m/yr, incision and riser 1e9
//       m/yr, no flush, G_dep = 10: event_fill + hollows = none + hollows at
//       every channel pixel every year (bulk, Be-10, C-14) to 1e-12. (v must
//       make tau x wedge negligible against a first-order link's flux in the
//       year after a failure: the wedge is ~1e5 times that flux.) (metamorphic)
//   N8  the failure log is bitwise the same with event_fill and with none; the
//       flood log is identical when r_i changes and bitwise equal to the
//       hollows' storm stream (same seed, D18), every failure in a year whose
//       variate reaches T_s; same seed twice gives a bitwise identical outlet
//       history, seed + 1 differs                         (metamorphic, property)
//   N9  two prescribed landslides: borrowed = their mass (1e-12), the debt is
//       repaid, then cumulative outlet = supply - storage (1e-9); negative
//       rates, slot fraction 0 or > 1, sigma = 1 - s0, withhold 0, events off
//       the network or with negative volume, unknown event type: refused
//                                                     (property, negative)
//   N10 path fraction: with G_dep = 0, a landslide fill on the trunk link then
//       a debris flow there: scoured = min(1 - sigma, w_path / W) x fill for
//       w_path = 0.5 W and 10 W (sigma 0.1), W from the width law found here;
//       the margin stays; exported = flow + scour (1e-12)      (exact_solution)
//   N11 each floor uses its own link's production: 2P at the trunk only =
//       2P everywhere (outlet history bitwise), and differs from P everywhere
//                                                               (metamorphic)
//   N12 residence pieces (with landslide fills in steep hollow links, so
//       flows scour): none before record_from_yr; transit pieces sum to each
//       year's release, scour included (1e-12); inventory snapshots only in the last year
//       of each interval, summing to the floor store (1e-12)    (property)
//
// Part V, validation reports:
//   T-D6 one link, W = 200 m, L = 5 km, 1e7 m^3 (H = 10 m), default rates, no
//       flush: exported share every year = the R1 closed form (1e-12).
//       Printed, not asserted: t50 (383 yr), the share at the vertical-to-
//       lateral transition (0.3; Croissant et al. 2017 report 50-70 %), and the
//       (r_i, r_b) curve H/r_i + 0.2 W/(2 r_b) = 5 yr with simulated t50 on it,
//       against Mount Adams (~50 % of ~1e7 m^3 in < 5 yr, as reported by
//       Croissant et al. 2017)              (exact_solution, characterisation)
//
// References: Yanites, B. J., Tucker, G. E. and Anderson, R. S. (2009),
// Numerical and analytical models of cosmogenic radionuclide dynamics in
// landslide-dominated drainage basins, JGR 114, F01007; Croissant, T., Lague,
// D., Steer, P. and Davy, P. (2017), Nature Geoscience 10, 680-684,
// doi:10.1038/ngeo3005; Lancaster, S. T. and Casebeer, N. E. (2007), Geology
// 35(11), 1027-1030.
//
// Usage: lsdtt-test-cosmo-storage-event-fill <crn_parameters.nc>
// -----------------------------------------------------------------------------

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_cosmo_storage_active_layer_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_detectability_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_event_fill_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_hollow_cpu.hpp"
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

double rel_err(double a, double b)
{
    if (a == b) return 0.0;
    return std::fabs(a - b) / std::max(std::fabs(a), std::fabs(b));
}

// Worst relative error per named check, reported at the end.
std::map<std::string, double> g_worst;

bool close_rel(double a, double b, double tol, const std::string& family)
{
    const double e = rel_err(a, b);
    double& w = g_worst[family];
    if (!(e <= w)) w = e;
    return e <= tol;
}

std::string num(double v) { return std::to_string(v); }

const char* kNames[3] = {"Be10", "Al26", "C14"};

using Prod = std::array<PathwayProduction, kNuclides>;
using Conc = std::vector<std::array<double, kNuclides>>;

Prod site_production(const CrnNcData& nc)
{
    ProductionChoice choice;            // stone + BraucherBorchers
    SiteSpec site;
    site.latitude_deg = 46.5; site.longitude_deg = 8.0; site.elevation_m = 1500.0;
    const SiteProduction sp = build_site_production(site, choice, nc);
    return {sp.of(Nuclide::Be10), sp.of(Nuclide::Al26), sp.of(Nuclide::C14)};
}

// All P = 0, lambda = 0: atoms are only carried, so conservation is exact.
Prod inert_production() { return Prod{}; }

// (1 - e^{-lambda x}) / lambda, x when lambda = 0.
double gfun(double lambda, double x) { return lambda > 0.0 ? -std::expm1(-lambda * x) / lambda : x; }

constexpr double kFloorM2 = 2.0e4;            // 20 m wide, 1 km long
constexpr double kFloorCm2 = kFloorM2 * 1.0e4;
const std::vector<double> kQ = {0.4, 0.6};    // quartz share 0.4
const Conc kInherited = {{2.0e4, 1.4e5, 1.1e5}, {0.0, 0.0, 0.0}};

template <class F> bool throws(F f)
{
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}

double width_sum(const EventFillFloor& f)
{
    double s = 0.0;
    for (const auto& st : f.strips()) s += st.width_fraction;
    return s;
}

// ---- F1: split and merge ----------------------------------------------------
void test_split_merge(const Prod& P)
{
    EventFillFloor f(kFloorM2, P, 0.0);
    f.deposit_sheet(10.0, 300.0, kQ, kInherited);
    const StratigraphicStack original = f.strips()[0].stack;
    const std::size_t i = f.split_at(0.37);
    check(i == 1 && f.strips().size() == 2, "F1 split at 0.37 gives two strips");
    check(same_column(f.strips()[0].stack, original) && same_column(f.strips()[1].stack, original),
          "F1 both halves bitwise equal to the original stack");
    check(f.strips()[0].width_fraction + f.strips()[1].width_fraction == 1.0,
          "F1 widths sum to the original exactly");
    check(f.split_at(0.37 + 1e-13) == 1 && f.strips().size() == 2, "F1 a split within 1e-12 snaps");
    check(f.split_at(1.0) == 2 && f.split_at(0.0) == 0 && f.strips().size() == 2,
          "F1 splits at the edges add nothing");
    f.merge_neighbours();
    check(f.strips().size() == 1 && f.strips()[0].width_fraction == 1.0
          && same_column(f.strips()[0].stack, original), "F1 merge restores one strip");

    EventFillFloor b(kFloorM2, P, 0.0);
    b.split_at(0.5);
    b.split_at(0.8);
    check(b.strips().size() == 3, "F1 bare floor split in three");
    b.merge_neighbours();
    check(b.strips().size() == 1, "F1 bare strips merge");

    f.cut_to_level(50.0, 0.5, 100.0);
    f.merge_neighbours();
    check(f.strips().size() == 2, "F1 strips with different stacks do not merge");
    f.cut_to_level(60.0, 0.25, 0.0);
    f.merge_neighbours();
    check(f.strips().size() == 3, "F1 a bare strip does not merge with a full one");
}

// ---- F2: conservation under random operations -------------------------------
void test_conservation()
{
    const Prod P = inert_production();
    EventFillFloor f(kFloorM2, P, 0.0);
    std::mt19937_64 rng(20261209ull);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    double dep_m[2] = {0, 0}, rel_m[2] = {0, 0}, dep_a[2][3] = {}, rel_a[2][3] = {};
    double t = 0.0;
    bool widths_ok = true;
    int n_ops[5] = {0, 0, 0, 0, 0};
    for (int k = 0; k < 2000; ++k)
    {
        t += 1.0 + std::floor(10.0 * u(rng));
        const int op = std::min(4, int(5.0 * u(rng)));
        const double q = u(rng);
        const std::vector<double> frac = {q, 1.0 - q};
        Conc conc(2);
        for (int c = 0; c < 2; ++c)
            for (int n = 0; n < 3; ++n) conc[c][n] = 1.0e5 * u(rng);
        FloorRelease r;
        if (op == 0)
        {
            const double h = 200.0 * u(rng);
            const double w = width_sum(f);
            f.deposit_sheet(t, h, frac, conc);
            for (int c = 0; c < 2; ++c)
            {
                dep_m[c] += h * frac[c] * w * kFloorCm2;
                for (int n = 0; n < 3; ++n) dep_a[c][n] += h * frac[c] * w * kFloorCm2 * conc[c][n];
            }
        }
        else if (op == 1)
            r = f.cut_to_level(t, u(rng), 300.0 * u(rng) * (u(rng) < 0.3 ? 0.0 : 1.0));
        else if (op == 2)
        {
            const double x0 = u(rng), x1 = x0 + (1.0 - x0) * u(rng);
            r = f.remove_columns_proportional(t, x0, x1, u(rng));
        }
        else if (op == 3)
        {
            double bare = 0.0;
            for (const auto& s : f.strips())
                if (s.stack.deposits().empty()) bare += s.width_fraction;
            const double w = 0.2 * u(rng) * bare;
            if (w > 0.0)
            {
                const double h = 400.0 * u(rng);
                const double placed = f.add_far_strip(t, w, h, frac, conc);
                for (int c = 0; c < 2; ++c)
                {
                    dep_m[c] += h * frac[c] * placed * kFloorCm2;
                    for (int n = 0; n < 3; ++n) dep_a[c][n] += h * frac[c] * placed * kFloorCm2 * conc[c][n];
                }
            }
        }
        else
            f.merge_neighbours();
        ++n_ops[op];
        for (int c = 0; c < 2; ++c)
        {
            rel_m[c] += r.mass_g[c];
            for (int n = 0; n < 3; ++n) rel_a[c][n] += r.atoms[c][n];
        }
        for (const auto& s : f.strips()) widths_ok = widths_ok && s.width_fraction > 0.0;
        widths_ok = widths_ok && std::fabs(width_sum(f) - 1.0) <= 1e-12;
    }
    check(widths_ok, "F2 widths positive and summing to 1 (1e-12) after every operation");
    for (int c = 0; c < 2; ++c)
    {
        check(close_rel(dep_m[c], rel_m[c] + f.class_mass_g(c), 1e-12, "F2 mass"),
              "F2 class " + num(c) + " mass: deposited = released + stored");
        for (int n = 0; n < 3; ++n)
            check(close_rel(dep_a[c][n], rel_a[c][n] + f.atoms(c, n), 1e-12, "F2 atoms"),
                  "F2 class " + num(c) + " " + kNames[n] + " atoms: deposited = released + stored");
    }
    check(rel_m[0] > 0.0 && f.class_mass_g(0) > 0.0, "F2 material both released and stored");
    std::cout << "F2 ops (deposit/cut/proportional/add/merge): " << n_ops[0] << "/" << n_ops[1] << "/"
              << n_ops[2] << "/" << n_ops[3] << "/" << n_ops[4] << ", strips at end "
              << f.strips().size() << ", width sum - 1 = " << width_sum(f) - 1.0 << "\n";
}

// ---- T-V5 (primitive): annual slot cuts through a buried uniform fill ---------
// X_k = s F q [a0 e^{-lambda(T+k+1)} delta
//              + sum_i P_i Gamma_i e^{-k delta/Gamma_i} (1 - e^{-delta/Gamma_i}) B_ik],
// B_ik = g(T) e^{-lambda(k+1)} + g(1) sum_{j=0..k} e^{j delta/Gamma_i} e^{-lambda(k-j)}.
// Written with e^{-(k-j) delta/Gamma_i} so no factor overflows.
double tv5_closed_form(const PathwayProduction& p, double a0, double s, double q, double T,
                       double delta, int k)
{
    double x = a0 * std::exp(-p.lambda * (T + k + 1)) * delta;
    for (int i = 0; i < 4; ++i)
    {
        const double G = p.Gamma[i];
        double B = gfun(p.lambda, T) * std::exp(-p.lambda * (k + 1)) * std::exp(-k * delta / G);
        for (int j = 0; j <= k; ++j)
            B += gfun(p.lambda, 1.0) * std::exp(-(k - j) * delta / G) * std::exp(-p.lambda * (k - j));
        x += p.P[i] * G * (-std::expm1(-delta / G)) * B;
    }
    return s * kFloorCm2 * q * x;
}

void tv5_run(const Prod& P, double T, double t0, double H, double delta, const std::string& tag)
{
    const double s = 0.3;
    EventFillFloor f(kFloorM2, P, t0);
    f.deposit_sheet(t0, H, kQ, kInherited);
    const int K = int(std::llround(H / delta));
    for (int k = 0; k < K; ++k)
    {
        const double t = t0 + T + k + 1;
        const FloorRelease r = f.cut_to_level(t, s, std::max(0.0, H - (k + 1) * delta));
        check(close_rel(r.bulk_g(), s * kFloorCm2 * delta, 1e-12, "T-V5 bulk"),
              "T-V5 " + tag + " bulk year " + num(k));
        for (int n = 0; n < kNuclides; ++n)
            check(close_rel(r.atoms[0][n], tv5_closed_form(P[n], kInherited[0][n], s, kQ[0], T, delta, k),
                            1e-12, "T-V5 quartz atoms"),
                  "T-V5 " + tag + " " + kNames[n] + " year " + num(k));
    }
    check(std::fabs(f.thickness_at(0.1)) == 0.0 && f.thickness_at(0.5) == H, "T-V5 slot cut to bedrock, margin intact");
}

void test_tv5_primitive(const Prod& P)
{
    tv5_run(P, 1000.0, 100.0, 900.0, 36.0, "delta 36");
    tv5_run(P, 1000.0, 100.0, 900.0, 900.0, "one cut (whole column)");
}

// ---- T-V6a: cut to bedrock through three strips -----------------------------
void test_tv6a(const Prod& P)
{
    EventFillFloor f(kFloorM2, P, 0.0);
    f.deposit_sheet(0.0, 400.0, kQ, kInherited);
    f.cut_to_level(300.0, 0.2, 150.0);
    f.deposit_sheet(600.0, 200.0, kQ, {{5.0e4, 3.0e5, 9.0e4}, {1.0e3, 2.0e3, 3.0e3}});
    f.cut_to_level(800.0, 0.5, 250.0);
    f.merge_neighbours();
    check(f.strips().size() == 3, "T-V6a three strips");
    if (f.strips().size() != 3) return;
    const double t = 1500.0, x = 0.8;
    std::vector<StratigraphicStack> copies;
    std::vector<double> removed = {0.0, 0.0, 0.0};
    double left = 0.0;
    for (std::size_t j = 0; j < 3; ++j)
    {
        copies.push_back(f.strips()[j].stack);
        removed[j] = std::max(0.0, std::min(left + f.strips()[j].width_fraction, x) - left);
        left += f.strips()[j].width_fraction;
    }
    const StratigraphicStack third = f.strips()[2].stack;
    const FloorRelease r = f.cut_to_level(t, x, 0.0);
    f.merge_neighbours();
    for (int c = 0; c < 2; ++c)
        for (int n = 0; n < kNuclides; ++n)
        {
            double expect = 0.0;
            for (std::size_t j = 0; j < 3; ++j)
            {
                StratigraphicStack s = copies[j];
                s.advance_to(t);
                expect += s.atoms(c, n) * removed[j] * kFloorCm2;
            }
            check(close_rel(r.atoms[c][n], expect, 1e-13, "T-V6a atoms"),
                  "T-V6a class " + num(c) + " " + kNames[n] + " delivered = strips x removed area");
        }
    check(f.strips().size() == 2 && f.strips()[0].stack.deposits().empty()
          && same_column(f.strips()[1].stack, third),
          "T-V6a uncut part of the split strip bitwise the original");
    check(close_rel(f.strips()[1].width_fraction, 1.0 - x, 1e-14, "T-V6a width"), "T-V6a uncut width 1 - x");
}

// ---- T-V6b: Yanites (2009) exact annual form ---------------------------------
void test_tv6b(const Prod& P)
{
    const double k = 0.02, w0 = 0.01, h = 360.0;
    EventFillFloor f(kFloorM2, P, 0.0);
    FloorRelease last;
    for (int y = 1; y <= 2000; ++y)
    {
        const double t = y;
        last = f.remove_columns_proportional(t, 0.0, 1.0, k);
        f.add_far_strip(t, w0, h, kQ, kInherited);
        f.merge_neighbours();
    }
    for (int n = 0; n < kNuclides; ++n)
    {
        const PathwayProduction& p = P[n];
        double Pbar = 0.0;
        for (int i = 0; i < 4; ++i) Pbar += p.P[i] * p.Gamma[i] * (-std::expm1(-h / p.Gamma[i])) / h;
        const double C_in = kInherited[0][n];
        const double E = k * std::exp(-p.lambda) / (1.0 - (1.0 - k) * std::exp(-p.lambda));
        const double expect = p.lambda > 0.0 ? C_in * E + Pbar * (1.0 - E) / p.lambda : C_in + Pbar / k;
        const double got = last.atoms[0][n] / last.mass_g[0];
        check(close_rel(got, expect, 1e-10, "T-V6b concentration"),
              std::string("T-V6b exported quartz concentration ") + kNames[n]);
        const double tau = 1.0 / k;
        const double yanites = (C_in + Pbar * tau) / (1.0 + p.lambda * tau);
        std::cout << "T-V6b " << kNames[n] << ": exported " << std::setprecision(10) << got
                  << ", exact annual " << expect << ", continuous Yanites " << yanites
                  << " (rel diff " << std::setprecision(3) << (yanites - expect) / expect << ")\n";
    }
}

// ---- T-V8: transit time vs inventory age ------------------------------------
using Hist = std::map<long, double>;   // integer years -> mass g

void add_pieces(Hist& h, const std::vector<std::pair<double, double>>& pieces)
{
    for (const auto& p : pieces) h[std::lround(p.second)] += p.first;
}

// sum_n n * inventory(n) vs sum_m release(m) m (m - 1) / 2: both normalised by
// the same annual input, so the identity sum_n n S(n) = E[T(T-1)]/2.
void check_identity(const Hist& inv, const Hist& transit, const std::string& tag)
{
    double lhs = 0.0, rhs = 0.0;
    for (const auto& e : inv) lhs += double(e.first) * e.second;
    for (const auto& e : transit) rhs += e.second * double(e.first) * double(e.first - 1) / 2.0;
    check(close_rel(lhs, rhs, 1e-12, "T-V8 identity"), "T-V8 " + tag + " sum n S(n) = E[T(T-1)]/2");
}

// Runs the constant-hazard floor (proportional share k, input w0 at the far
// side) for n_years; returns the last year's release and the inventory just
// after the last input; q0 = the last input mass.
void run_constant_hazard(double k, double w0, double h, int n_years, Hist& inv, Hist& transit, double& q0)
{
    EventFillFloor f(kFloorM2, inert_production(), 0.0);
    FloorRelease last;
    for (int y = 1; y <= n_years; ++y)
    {
        last = f.remove_columns_proportional(double(y), 0.0, 1.0, k);
        const double placed = f.add_far_strip(double(y), w0, h, kQ, kInherited);
        q0 = placed * h * kFloorCm2;
        f.merge_neighbours();
    }
    add_pieces(transit, last.pieces);
    std::vector<std::pair<double, double>> pieces;
    f.inventory(double(n_years), pieces);
    add_pieces(inv, pieces);
}

void test_tv8()
{
    const double h = 360.0;
    // (a) constant hazard, the T-V6b set-up.
    {
        const double k = 0.02;
        Hist inv, transit;
        double q0 = 0.0;
        run_constant_hazard(k, 0.01, h, 2000, inv, transit, q0);
        double M = 0.0;
        for (const auto& e : inv) M += e.second;
        check(close_rel(M, q0 / k, 1e-12, "T-V8a Little"), "T-V8a M0 = Q0 E[T] (Little)");
        int n_checked = 0;
        for (int n = 0; n < 2000; ++n)
        {
            const double S = std::pow(1.0 - k, n);
            if (!(S > 1e-15)) break;
            ++n_checked;
            check(close_rel(inv[n] / M, (q0 / (q0 / k)) * S, 1e-12, "T-V8a g(n)"), "T-V8a g(" + num(n) + ")");
            if (n >= 1)
                check(close_rel(transit[n] / q0, k * std::pow(1.0 - k, n - 1), 1e-12, "T-V8a f(n)"),
                      "T-V8a f(" + num(n) + ")");
        }
        check(n_checked > 1500, "T-V8a checked every n with S(n) > 1e-15");
        check_identity(inv, transit, "(a)");
    }
    // (b) increasing hazard: oldest (nearest) strip removed whole every year.
    {
        const double w0 = 0.01;
        const int N = 100;
        EventFillFloor f(kFloorM2, inert_production(), 0.0);
        bool all_N = true;
        long n_pieces = 0;
        Hist inv, transit;
        double q0 = 0.0;
        for (int y = 1; y <= 300; ++y)
        {
            const FloorRelease r = f.cut_to_level(double(y), w0, 0.0);
            if (y > N)
                for (const auto& p : r.pieces) { all_N = all_N && p.second == double(N) && p.first > 0.0; ++n_pieces; }
            else
                all_N = all_N && r.pieces.empty();
            q0 = f.add_far_strip(double(y), w0, h, kQ, kInherited) * h * kFloorCm2;
            f.merge_neighbours();
            if (y == 300) add_pieces(transit, r.pieces);
        }
        check(all_N && n_pieces == 300 - N, "T-V8b every transit time is N = 100");
        std::vector<std::pair<double, double>> pieces;
        f.inventory(300.0, pieces);
        add_pieces(inv, pieces);
        double M = 0.0, mean_age = 0.0;
        for (const auto& e : inv) M += e.second;
        bool uniform = inv.size() == std::size_t(N);
        for (const auto& e : inv)
        {
            uniform = uniform && e.first >= 0 && e.first < N;
            check(close_rel(e.second / M, 1.0 / N, 1e-12, "T-V8b g(n)"), "T-V8b g(" + num(e.first) + ") = 1/N");
            mean_age += double(e.first) * e.second / M;
        }
        check(uniform, "T-V8b ages are 0..N-1");
        check(close_rel(mean_age, (N - 1) / 2.0, 1e-12, "T-V8b mean age") && mean_age < N,
              "T-V8b mean age (N - 1)/2 < E[T] = N");
        check(close_rel(transit[N], q0, 1e-12, "T-V8b release"), "T-V8b the year's release is one input");
        check_identity(inv, transit, "(b)");
    }
    // (c) decreasing hazard: two constant-hazard floors pooled, equal input.
    {
        const double k1 = 0.5, k2 = 0.01, w0 = 0.005;
        Hist inv, transit;
        double q1 = 0.0, q2 = 0.0;
        // Each floor runs until its own survival is far below what the checks
        // resolve: (1 - k1)^200 = 6e-61, (1 - k2)^3500 = 5e-16 (every n with
        // pooled S(n) > 1e-15 is below 3368). Cohorts are independent, so a
        // floor's state at ages below its run length is its steady state.
        run_constant_hazard(k1, w0, h, 200, inv, transit, q1);
        run_constant_hazard(k2, w0, h, 3500, inv, transit, q2);
        check(q1 == q2, "T-V8c equal input in both floors");
        const double q0 = q1, ET = 0.5 * (1.0 / k1 + 1.0 / k2);
        auto S = [&](int n) { return 0.5 * (std::pow(1.0 - k1, n) + std::pow(1.0 - k2, n)); };
        auto fT = [&](int n) {
            return 0.5 * (k1 * std::pow(1.0 - k1, n - 1) + k2 * std::pow(1.0 - k2, n - 1));
        };
        double M = 0.0;
        for (const auto& e : inv) M += e.second;
        check(close_rel(M, 2.0 * q0 * ET, 1e-12, "T-V8c Little"), "T-V8c M0 = Q0 E[T] (Little)");
        for (int n = 0; S(n) > 1e-15; ++n)
        {
            check(close_rel(inv[n] / M, S(n) / ET, 1e-12, "T-V8c g(n)"), "T-V8c g(" + num(n) + ")");
            if (n >= 1)
                check(close_rel(transit[n] / (2.0 * q0), fT(n), 1e-12, "T-V8c f(n)"), "T-V8c f(" + num(n) + ")");
        }
        // Hazard f(n)/S(n-1). Its closed form decreases strictly for every n,
        // but towards k2 so fast that in double precision it stops changing
        // (the k1 term is below 1e-16 of it from n = 61). So: measured = closed
        // form to 1e-12 over 1..500; strictly decreasing wherever the closed
        // form's step exceeds 1e-12 relative; nowhere increasing by more than
        // 1e-12 relative.
        auto hz_closed = [&](int n) { return fT(n) / S(n - 1); };
        bool decreasing = true, never_up = true;
        int n_strict = 0;
        for (int n = 1; n <= 500; ++n)
        {
            const double hz = transit[n] / inv[n - 1];   // f(n) / S(n - 1), same normalisation
            check(close_rel(hz, hz_closed(n), 1e-12, "T-V8c hazard"), "T-V8c hazard(" + num(n) + ")");
            const double hz_next = transit[n + 1] / inv[n];
            if (hz_closed(n) - hz_closed(n + 1) > 1e-12 * hz_closed(n))
            {
                decreasing = decreasing && hz_next < hz;
                ++n_strict;
            }
            never_up = never_up && hz_next <= hz * (1.0 + 1e-12);
        }
        check(decreasing && n_strict >= 40, "T-V8c hazard strictly decreasing where resolvable (n = 1.."
                                            + std::to_string(n_strict) + ")");
        check(never_up, "T-V8c hazard never increasing over n = 1..500 (1e-12)");
        double W = 0.0, m1 = 0.0, m2 = 0.0, mean_age = 0.0;
        for (const auto& e : transit) { W += e.second; m1 += e.first * e.second; m2 += double(e.first) * e.first * e.second; }
        m1 /= W; m2 /= W;
        const double cv = std::sqrt(m2 - m1 * m1) / m1;
        for (const auto& e : inv) mean_age += double(e.first) * e.second / M;
        const double ET2 = 0.5 * ((2.0 - k1) / (k1 * k1) + (2.0 - k2) / (k2 * k2));
        check(cv > 1.0, "T-V8c CV > 1 (measured " + num(cv) + ")");
        check(close_rel(mean_age, (ET2 - ET) / (2.0 * ET), 1e-12, "T-V8c mean age") && mean_age > ET,
              "T-V8c mean age = E[T(T-1)]/(2E[T]) > E[T] (measured " + num(mean_age) + ")");
        check_identity(inv, transit, "(c)");
    }
}

// ---- N: refused arguments ---------------------------------------------------
void test_negative_floor(const Prod& P)
{
    check(throws([&] { EventFillFloor f(0.0, P, 0.0); }), "N zero floor area refused");
    EventFillFloor f(kFloorM2, P, 0.0);
    f.deposit_sheet(1.0, 100.0, kQ, kInherited);
    check(throws([&] { f.cut_to_level(2.0, 0.5, -1.0); }), "N negative level refused");
    check(throws([&] { f.remove_columns_proportional(2.0, 0.0, 1.0, 1.5); }), "N share > 1 refused");
    check(throws([&] { f.remove_columns_proportional(2.0, 0.6, 0.4, 0.5); }), "N x1 < x0 refused");
    check(throws([&] { f.add_far_strip(2.0, 0.1, 10.0, kQ, kInherited); }), "N add_far_strip without bare floor refused");
    check(throws([&] { f.cut_to_level(0.5, 0.5, 0.0); }), "N time running backwards refused");
}

// ==== Part R: one link's pathways (EventFillReach) and residence statistics ====

constexpr double kLengthM = 1000.0;           // with kFloorM2: mean width 20 m

EventFillReachParams quiet_params()
{
    EventFillReachParams p;
    p.riser_retreat_rate_m_yr = 0.0;
    p.flood_scour_depth = 0.0;
    return p;
}

// ---- T-V5 (reach): deposit, then slot incision a year at a time -------------
void test_tv5_reach(const Prod& P)
{
    EventFillReachParams p = quiet_params();       // incision 36 g cm^-2/yr, riser 0, flush 0
    const double t0 = 100.0, H = 900.0, delta = p.incision_rate;
    EventFillReach reach(kFloorM2, kLengthM, P, p, t0);
    reach.deposit(t0, H, kQ, kInherited);
    check(reach.channel_level() == H && reach.slot_fraction() == 0.3, "T-V5r deposit sets z_c = H, s = s0");
    for (int k = 0; k < 30; ++k)
    {
        const FloorRelease r = reach.evolve_year(t0 + k + 1);
        if (k < 25)
        {
            check(close_rel(r.bulk_g(), 0.3 * kFloorCm2 * delta, 1e-12, "T-V5r bulk"),
                  "T-V5r bulk year " + num(k));
            for (int n = 0; n < kNuclides; ++n)
                check(close_rel(r.atoms[0][n], tv5_closed_form(P[n], kInherited[0][n], 0.3, kQ[0], 0.0, delta, k),
                                1e-12, "T-V5r quartz atoms"),
                      std::string("T-V5r ") + kNames[n] + " year " + num(k));
            if (k == 0)
            {
                Flux f;
                add_release(f, r, 2.0);
                check(f.bulk == r.bulk_g() && f.stored == r.bulk_g() && f.weight == r.mass_g[0] / 2.0
                      && f.atoms[0] == r.atoms[0][0] / 2.0, "T-V5r add_release: bulk, stored, weight, atoms");
            }
        }
        else
            check(r.bulk_g() == 0.0, "T-V5r nothing after the slot reaches bedrock with riser 0");
    }
    check(reach.channel_level() == 0.0, "T-V5r slot at bedrock");
    check(close_rel(reach.terrace_g(), 0.7 * kFloorCm2 * H, 1e-12, "T-V5r terrace"), "T-V5r terrace = margins");
}

// ---- R1: phase 1 then phase 2, closed form ------------------------------------
void run_r1(const Prod& P, double delta, RiserRetreatOrder order, const std::string& tag)
{
    EventFillReachParams p;
    p.incision_rate = delta;
    p.riser_retreat_rate_m_yr = 0.06;
    p.flood_scour_depth = 0.0;
    p.order = order;
    const double H = 900.0, s0 = 0.3;
    EventFillReach reach(kFloorM2, kLengthM, P, p, 0.0);
    reach.deposit(0.0, H, kQ, kInherited);
    const double ds = 2.0 * 0.06 / reach.mean_valley_width_m();
    const int K1 = int(std::ceil(H / delta));
    double out = 0.0, worst = 0.0;
    bool ok = true;
    int n_full = -1;
    for (int n = 1; n <= K1 + 200; ++n)
    {
        out += reach.evolve_year(double(n)).bulk_g();
        const double share = out / (H * kFloorCm2);
        const double expect = n < K1 ? s0 * std::min(n * delta, H) / H
                                     : std::min(1.0, s0 + (n - K1 + 1) * ds);
        worst = std::max(worst, std::fabs(share - expect));
        ok = ok && std::fabs(share - expect) <= 1e-12;
        if (n_full < 0 && expect == 1.0) n_full = n;
        if (n == K1 - 1)
            check(close_rel(reach.terrace_g(), (1.0 - s0) * kFloorCm2 * (H - reach.channel_level()), 1e-12,
                            "R1 terrace"), "R1 " + tag + " terrace = fill above z_c outside the slot");
    }
    check(ok, "R1 " + tag + " exported share every year to 1e-12 (worst " + std::to_string(worst) + ")");
    double& w = g_worst["R1 share (abs)"];
    w = std::max(w, worst);
    check(n_full > 0 && reach.floor().stored_g() <= 1e-12 * H * kFloorCm2, "R1 " + tag + " floor emptied");
}

void test_r1(const Prod& P)
{
    run_r1(P, 36.0, RiserRetreatOrder::nearest_first, "delta 36 (H/delta = 25)");
    run_r1(P, 40.0, RiserRetreatOrder::nearest_first, "delta 40 (H/delta = 22.5)");
    run_r1(P, 36.0, RiserRetreatOrder::proportional, "delta 36 proportional");
}

// ---- R2: stranded fraction ----------------------------------------------------
void test_r2(const Prod& P)
{
    for (RiserRetreatOrder order : {RiserRetreatOrder::nearest_first, RiserRetreatOrder::proportional})
    {
        const std::string tag = order == RiserRetreatOrder::nearest_first ? "nearest_first" : "proportional";
        EventFillReachParams p;
        p.stranded_fraction = 0.1;
        p.order = order;
        const double H = 900.0;
        EventFillReach reach(kFloorM2, kLengthM, P, p, 0.0);
        reach.deposit(0.0, H, kQ, kInherited);
        reach.floor().split_at(0.9);
        const StratigraphicStack outer = reach.floor().strips().back().stack;
        for (int y = 1; y <= 10000; ++y)
        {
            if (y == 5000) reach.debris_flow_scour(double(y), 1.0);   // capped at 1 - sigma
            if (y % 10 == 0) reach.flood_flush(double(y));
            reach.evolve_year(double(y));
        }
        check(close_rel(reach.floor().stored_g(), 0.1 * kFloorCm2 * H, 1e-12, "R2 stranded mass"),
              "R2 " + tag + " floor keeps exactly the outer 0.1 of the fill");
        check(close_rel(reach.slot_fraction(), 0.9, 1e-15, "R2 slot") && reach.floor().strips().size() == 2
              && same_column(reach.floor().strips().back().stack, outer),
              "R2 " + tag + " outer strip never touched (bitwise the stack as deposited)");
    }
}

// ---- R3: the two riser orders -------------------------------------------------
void test_r3(const Prod& P)
{
    const double H = 360.0;
    const Conc conc_b = {{1.0e4, 7.0e4, 5.0e4}, {0.0, 0.0, 0.0}};
    std::vector<FloorRelease> rel[2];
    for (int o = 0; o < 2; ++o)
    {
        EventFillReachParams p;
        p.flood_scour_depth = 0.0;
        p.order = o == 0 ? RiserRetreatOrder::nearest_first : RiserRetreatOrder::proportional;
        EventFillReach reach(kFloorM2, kLengthM, P, p, 0.0);
        reach.deposit(0.0, H, kQ, kInherited);                       // deposit A
        reach.floor().cut_to_level(1000.0, 0.5, 0.0);
        reach.floor().add_far_strip(1000.0, 0.5, H, kQ, conc_b);     // deposit B, same thickness
        reach.floor().merge_neighbours();
        for (int y = 1001; y <= 1200; ++y) rel[o].push_back(reach.evolve_year(double(y)));
        check(reach.floor().stored_g() == 0.0, "R3 floor emptied");
    }
    bool same_mass = true, differ = false;
    double max_diff = 0.0;
    for (std::size_t k = 0; k < rel[0].size(); ++k)
    {
        same_mass = same_mass && close_rel(rel[0][k].bulk_g(), rel[1][k].bulk_g(), 1e-12, "R3 mass");
        if (rel[0][k].mass_g[0] > 0.0)
        {
            const double d = rel_err(rel[0][k].atoms[0][0], rel[1][k].atoms[0][0]);
            max_diff = std::max(max_diff, d);
            differ = differ || d > 1e-3;
        }
    }
    check(same_mass, "R3 nearest_first and proportional export the same mass every year");
    check(differ, "R3 ... and different atoms (max Be-10 rel diff " + num(max_diff) + ")");
    std::cout << "R3 max yearly Be-10 rel difference between orders: " << max_diff << "\n";
}

// ---- R4: flush frequency ------------------------------------------------------
void test_r4(const Prod& P)
{
    EventFillReachParams p = quiet_params();
    p.flood_scour_depth = 90.0;
    p.incision_rate = 0.0;
    EventFillReach reach(kFloorM2, kLengthM, P, p, 0.0);
    const GumbelFloodForcing forcing(7, true);
    long n_flush = 0, n_first = 0;
    bool first_ok = true, fresh = false;
    for (int y = 1; y <= 20000; ++y)
    {
        const double t = y;
        if (y % 1000 == 1) { reach.deposit(t, 900.0, kQ, kInherited); fresh = true; }
        if (reach.flood_flushes(forcing.variate(y, -1)))
        {
            ++n_flush;
            const FloorRelease r = reach.flood_flush(t);
            if (fresh)   // first flush since a 900 g cm^-2 fill: the slot loses d_f
            {
                first_ok = first_ok && close_rel(r.bulk_g(), 0.3 * kFloorCm2 * 90.0, 1e-12, "R4 flush");
                ++n_first;
            }
            fresh = false;
        }
        reach.evolve_year(t);
    }
    const double expect = 20000.0 * 0.1, tol = 4.0 * std::sqrt(20000.0 * 0.1 * 0.9);
    check(std::fabs(n_flush - expect) <= tol,
          "R4 flush years " + std::to_string(n_flush) + " = 2000 +- 170");
    check(first_ok && n_first >= 15, "R4 the first flush of each fresh fill removes s0 F d_f ("
                                     + std::to_string(n_first) + " of 20 fills)");
    std::cout << "R4 flush years in 20000: " << n_flush << " (expected 2000 +- " << tol << ")\n";
}

// ---- R5: statistics exact cases ----------------------------------------------
void test_r5()
{
    const double p = 0.01;
    std::vector<std::pair<double, double>> geo;
    for (int m = 1; m <= 5000; ++m) geo.emplace_back(p * std::pow(1.0 - p, m - 1), double(m));
    const ResidenceStatistics s = residence_statistics(geo, 1.0);
    check(close_rel(s.mean_yr, 1.0 / p, 1e-9, "R5 mean"), "R5 geometric mean 100");
    check(s.median_yr == 69.0 && s.p90_yr == 230.0, "R5 median 69, P90 230 exactly");
    check(close_rel(s.cv, std::sqrt(1.0 - p), 1e-9, "R5 CV"), "R5 CV = sqrt(1 - p)");
    check(s.n_pieces == 5000, "R5 piece count");

    // Pure power law P(T >= t) = t^-a, sampled exactly at the tail grid.
    const double a = 0.777;
    const std::vector<double> grid = residence_tail_grid(1.0, 1000.0);
    std::vector<std::pair<double, double>> pw;
    for (std::size_t j = 0; j < grid.size(); ++j)
    {
        const double next = j + 1 < grid.size() ? std::pow(grid[j + 1], -a) : 0.0;
        pw.emplace_back(std::pow(grid[j], -a) - next, grid[j]);
    }
    const ResidenceStatistics q = residence_statistics(pw, 1.0);
    check(close_rel(q.tail_slope, -a, 1e-9, "R5 tail slope"), "R5 tail slope of a pure power law = -0.777");
    check(std::isnan(residence_statistics({}, 1.0).mean_yr), "R5 no pieces: NaN");
    check(std::isnan(residence_statistics(geo, 1.0e4).tail_slope), "R5 tail_min above every t: NaN slope");
}

// ---- T-V11 and its A2 counterpart: statistics of a run --------------------------
struct RunStats
{
    ResidenceStatistics all;
    double se_cv = 0.0, se_ratio = 0.0, se_mean = 0.0;
    long n_events = 0;
    double conservation_err = 0.0;
    // Released mass that outlived the first event after its deposition (it
    // survived a debris flow beside the path), as a share of all released.
    double survivor_share = 0.0;
};

double batch_se(const std::vector<double>& v)
{
    double m = 0.0;
    for (double x : v) m += x;
    m /= v.size();
    double s2 = 0.0;
    for (double x : v) s2 += (x - m) * (x - m);
    return std::sqrt(s2 / (v.size() - 1)) / std::sqrt(double(v.size()));
}

RunStats event_run(const EventFillReachParams& p, double path_fraction, double tail_min)
{
    const double prob = 0.01, d = 90.0;
    const int years = 200000, n_batches = 20;
    const GumbelFloodForcing forcing(20261209ull, true);
    EventFillReach reach(kFloorM2, kLengthM, inert_production(), p, 0.0);
    std::vector<std::vector<std::pair<double, double>>> batch(n_batches);
    RunStats out;
    double deposited = 0.0, released = 0.0, survived = 0.0;
    std::vector<int> events;
    std::vector<std::pair<int, std::pair<double, double>>> dated;   // (release year, piece)
    for (int y = 1; y <= years; ++y)
    {
        const double t = y;
        FloorRelease r;
        if (forcing.uniform(y, 11) < prob)
        {
            r += reach.debris_flow_scour(t, path_fraction);
            reach.deposit(t, d, kQ, kInherited);
            deposited += d * kFloorCm2;
            ++out.n_events;
            events.push_back(y);
        }
        r += reach.evolve_year(t);
        released += r.bulk_g();
        auto& b = batch[(y - 1) / (years / n_batches)];
        b.insert(b.end(), r.pieces.begin(), r.pieces.end());
        for (const auto& piece : r.pieces) dated.push_back({y, piece});
    }
    for (const auto& e : dated)
    {
        const int laid = e.first - int(std::lround(e.second.second));
        const auto next = std::upper_bound(events.begin(), events.end(), laid);
        if (next != events.end() && *next < e.first) survived += e.second.first;
    }
    out.survivor_share = survived / released;
    out.conservation_err = rel_err(deposited, released + reach.floor().stored_g());
    std::vector<std::pair<double, double>> all;
    std::vector<double> cv, ratio, mean;
    for (const auto& b : batch)
    {
        all.insert(all.end(), b.begin(), b.end());
        const ResidenceStatistics s = residence_statistics(b, tail_min);
        cv.push_back(s.cv); ratio.push_back(s.p90_over_median); mean.push_back(s.mean_yr);
    }
    out.all = residence_statistics(all, tail_min);
    out.se_cv = batch_se(cv); out.se_ratio = batch_se(ratio); out.se_mean = batch_se(mean);
    return out;
}

void test_tv11()
{
    const double p = 0.01;
    // T-V11: each deposit leaves whole at the next event: geometric transit.
    {
        EventFillReachParams q;
        q.incision_rate = 0.0; q.riser_retreat_rate_m_yr = 0.0; q.flood_scour_depth = 0.0;
        const RunStats r = event_run(q, 1.0, 126.0);
        const double sigma_T = std::sqrt(1.0 - p) / p;
        const double n = double(r.all.n_pieces);
        const double tol_mean = 4.0 * sigma_T / std::sqrt(n);
        check(r.conservation_err <= 1e-12, "T-V11 mass conserved (deposited = released + stored)");
        check(r.all.n_pieces + 1 == std::size_t(r.n_events), "T-V11 one piece per deposit, every deposit but the last released");
        check(std::fabs(r.all.mean_yr - 1.0 / p) < tol_mean, "T-V11 mean transit 100 +- 4 sigma_T/sqrt(n)");
        check(std::fabs(r.all.cv - std::sqrt(1.0 - p)) < 4.0 * r.se_cv, "T-V11 CV = 0.995 within 4 SE (batch means)");
        check(std::fabs(r.all.p90_over_median - 230.0 / 69.0) < 4.0 * r.se_ratio,
              "T-V11 P90/median = 3.33 within 4 SE (batch means)");
        std::cout << std::setprecision(4) << "T-V11: " << r.n_events << " events, " << r.all.n_pieces
                  << " deposits released; mean " << r.all.mean_yr << " (100 +- " << tol_mean << "), CV "
                  << r.all.cv << " (0.995, 4 SE = " << 4.0 * r.se_cv << "), median " << r.all.median_yr
                  << ", P90 " << r.all.p90_yr << ", P90/median " << r.all.p90_over_median << " (3.333, 4 SE = "
                  << 4.0 * r.se_ratio << "), tail slope t>=126 " << r.all.tail_slope
                  << ", mass balance rel err " << r.conservation_err << "\n";
    }
    // A2 counterpart: a 5 m path in a 20 m floor; margins survive until a quiet
    // interval lets the riser reach them.
    {
        EventFillReachParams q;
        q.incision_rate = 18.0;                 // 0.1 m/yr at 1800 kg m^-3
        q.riser_retreat_rate_m_yr = 0.02;       // per bank
        q.flood_scour_depth = 0.0;
        q.order = RiserRetreatOrder::nearest_first;
        const RunStats r = event_run(q, 5.0 / 20.0, 126.0);
        // Control: the same, but every flow scours the whole floor, so nothing
        // survives an event. The CV and P90/median tests above are passed by
        // the control too (the riser alone spreads transit times within one
        // interval between events), so the survivors are tested directly: they
        // exist with the 5 m path, are exactly absent in the control, and
        // lengthen the tail beyond the control's.
        const RunStats c = event_run(q, 1.0, 126.0);
        const double se_cv = std::sqrt(r.se_cv * r.se_cv + c.se_cv * c.se_cv);
        const double se_ratio = std::sqrt(r.se_ratio * r.se_ratio + c.se_ratio * c.se_ratio);
        check(r.survivor_share > 0.0 && c.survivor_share == 0.0,
              "A2 margins survive debris flows (survivor share " + num(r.survivor_share) + "), control none");
        check(r.all.cv - c.all.cv > 4.0 * se_cv, "A2 CV above the no-survivor control by > 4 SE");
        check(r.all.p90_over_median - c.all.p90_over_median > 4.0 * se_ratio,
              "A2 P90/median above the no-survivor control by > 4 SE");
        std::cout << std::setprecision(4) << "A2 control (path = whole floor): mean " << c.all.mean_yr << ", CV "
                  << c.all.cv << " (A2 - control = " << r.all.cv - c.all.cv << ", 4 SE = " << 4.0 * se_cv
                  << "), P90/median " << c.all.p90_over_median << " (A2 - control = "
                  << r.all.p90_over_median - c.all.p90_over_median << ", 4 SE = " << 4.0 * se_ratio
                  << "), tail slope t>=126 " << c.all.tail_slope << "; survivor share A2 "
                  << r.survivor_share << ", control " << c.survivor_share << "\n";
        check(r.conservation_err <= 1e-12, "A2 mass conserved (deposited = released + stored)");
        check(r.all.cv - 1.0 > 4.0 * r.se_cv, "A2 CV - 1 > 4 SE (survivors make the tail heavier than geometric)");
        check(r.all.p90_over_median - 3.32 > 4.0 * r.se_ratio, "A2 P90/median - 3.32 > 4 SE");
        std::cout << std::setprecision(4) << "A2: " << r.n_events << " events, " << r.all.n_pieces
                  << " pieces; mean " << r.all.mean_yr << ", CV " << r.all.cv << " (CV - 1 = " << r.all.cv - 1.0
                  << ", 4 SE = " << 4.0 * r.se_cv << "), median " << r.all.median_yr << ", P90 " << r.all.p90_yr
                  << ", P90/median " << r.all.p90_over_median << " (- 3.32 = " << r.all.p90_over_median - 3.32
                  << ", 4 SE = " << 4.0 * r.se_ratio << "), tail slope t>=126 " << r.all.tail_slope
                  << ", mass balance rel err " << r.conservation_err << "\n";
    }
}

void test_negative_reach(const Prod& P)
{
    EventFillReachParams p;
    check(throws([&] { EventFillReach r(kFloorM2, 0.0, P, p, 0.0); }), "N zero length refused");
    p.stranded_fraction = 0.8;
    check(throws([&] { EventFillReach r(kFloorM2, kLengthM, P, p, 0.0); }), "N s0 + sigma > 1 refused");
    p = EventFillReachParams(); p.incision_rate = -1.0;
    check(throws([&] { EventFillReach r(kFloorM2, kLengthM, P, p, 0.0); }), "N negative incision refused");
    p = EventFillReachParams(); p.flood_return_period_yr = 1.0;
    check(throws([&] { EventFillReach r(kFloorM2, kLengthM, P, p, 0.0); }), "N flood return period <= 1 refused");
}

// ---- Part N: the network model -----------------------------------------------

struct NNet
{
    lsdtt_raster_cpu dem;
    std::unique_ptr<lsdtt_flowinfo> flow;
    std::unique_ptr<lsdtt_junction_network_cpu> jn;
    NetworkSources src;
    std::unique_ptr<StorageNetwork> net;
    std::vector<double> area, len, elev, grad;
    std::int32_t max_link = -1;
};

double erate_n(int, int, double) { return 0.02; }

NNet make_nnet(lsdtt_raster_cpu dem, int threshold)
{
    NNet g;
    g.dem = std::move(dem);
    lsdtt_flowinfo_options fo;
    fo.boundary_conditions = "bbbb";
    fo.build_topological_order = true;
    fo.build_s_vector = true;
    g.flow = std::make_unique<lsdtt_flowinfo>(g.dem.get_data_array(), g.dem.get_mask_array(), g.dem.get_meta(), fo);
    g.jn = std::make_unique<lsdtt_junction_network_cpu>(*g.flow, g.flow->get_sources_index_threshold(threshold));
    const MultiNuclideRasters c{cosmo_storage_test::field(g.dem, cosmo_storage_test::be10),
                                cosmo_storage_test::field(g.dem, cosmo_storage_test::al26),
                                cosmo_storage_test::field(g.dem, cosmo_storage_test::c14)};
    const lsdtt_raster_cpu e = cosmo_storage_test::field(g.dem, erate_n);
    g.src = build_network_sources(c, e, WeightKind::erosion_eff, e);
    g.net = std::make_unique<StorageNetwork>(*g.flow, *g.jn, g.src);
    const lsdtt_raster_meta& m = g.dem.get_meta();
    const std::int64_t n = static_cast<std::int64_t>(m.n_rows) * m.n_cols;
    g.area = g.flow->accumulate();
    g.len.assign(static_cast<std::size_t>(n), m.cell_size);
    g.elev.assign(static_cast<std::size_t>(n), 0.0);
    for (std::int64_t k = 0; k < n; ++k)
    {
        const int r = static_cast<int>(k / m.n_cols), cc = static_cast<int>(k % m.n_cols);
        g.elev[k] = g.dem.get_data_array()(r, cc);
        const std::int64_t rc = g.flow->is_valid_cell(k) ? g.flow->receiver_of_unchecked(k) : -1;
        if (rc >= 0 && (rc / m.n_cols) != (k / m.n_cols) && (rc % m.n_cols) != (k % m.n_cols))
            g.len[k] = m.cell_size * std::sqrt(2.0);
    }
    g.grad = link_mean_gradient(*g.net, g.elev, g.len);
    g.max_link = g.net->links().back();
    return g;
}

lsdtt_raster_cpu diamond_square_n()
{
    const int nr = 129, nc = 129;
    lsdtt_raster_cpu ds = generate_diamond_square_surface(nr, nc, 30.0, 7, 0.55, 1.0, 0.0, 25.0);
    auto& z = ds.get_data_array();
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c) z(r, c) += static_cast<float>(0.08 * 30.0 * (nr - r));
    return fill_pits(ds, 0.0001f);
}

double median_gradient(const NNet& g)
{
    std::vector<double> v;
    for (std::int32_t l : g.net->links()) v.push_back(g.grad[l]);
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

struct ChainOpts
{
    bool hollows = true;
    double Ts = 10.0, R = 200.0, capacity_m3 = 2000.0;
    bool sink_to_event_fill = true;
    HollowFailureSink* other_sink = nullptr;   // used when not sinking to event_fill
    bool event_fill = true;
    // The walk tests were written for sheet geometry; pin it so they do not
    // follow the library default (wedge since 2026-12-09).
    EventFillParams ep = [] { EventFillParams p; p.geometry = EventFillGeometry::sheet; return p; }();
    std::vector<EventFillEvent> events;
    ActiveLayerParams ap;
    std::uint64_t seed = 7;
    bool inert = false;
};

struct Chain
{
    StorageNetwork n;
    HollowSet set;
    std::unique_ptr<ActiveLayerModel> al;
    std::unique_ptr<HollowModel> hm;
    std::unique_ptr<EventFillModel> ef;
    std::unique_ptr<CompositeStorageModel> comp;
    std::vector<HollowModel::FailureRecord> log;
    explicit Chain(const StorageNetwork& base) : n(base) {}
};

std::unique_ptr<Chain> make_chain(const NNet& g, const Prod& P, ChainOpts o)
{
    auto c = std::make_unique<Chain>(*g.net);
    const Prod prod = o.inert ? inert_production() : P;
    const std::vector<Prod> lp(static_cast<std::size_t>(g.max_link + 1), prod);
    c->al = std::make_unique<ActiveLayerModel>(c->n, g.len, lp, o.ap);
    std::vector<StorageModel*> chain;
    if (o.hollows)
    {
        HollowPlacementParams hp;
        hp.capacity_m3 = o.capacity_m3;
        c->set = place_hollows(*g.flow, *g.net, nullptr, hp);
        HollowStoreParams hs;
        hs.trigger_return_period_yr = o.Ts;
        hs.mean_recurrence_yr = o.R;
        hs.seed = o.seed;
        c->hm = std::make_unique<HollowModel>(c->n, g.src, c->set, std::vector<Prod>(c->set.hollows.size(), prod), hs);
        c->hm->set_failure_log(&c->log);
        chain.push_back(c->hm.get());
    }
    chain.push_back(c->al.get());
    if (o.event_fill)
    {
        o.ep.seed = o.seed;
        c->ef = std::make_unique<EventFillModel>(c->n, g.src, g.area, g.len, g.grad, lp, o.events, o.ep);
        chain.push_back(c->ef.get());
        if (c->hm && o.sink_to_event_fill) c->hm->set_failure_sink(c->ef.get());
    }
    if (c->hm && !o.sink_to_event_fill && o.other_sink) c->hm->set_failure_sink(o.other_sink);
    c->comp = std::make_unique<CompositeStorageModel>(chain);
    return c;
}

Flux outlet_sum(const StorageNetwork& n, const NNet& g)
{
    Flux s;
    for (std::int32_t l : g.net->links())
        if (g.net->link_receiver(l) < 0) s += n.last_flux(g.net->link_pixels(l).back());
    return s;
}

// The link where a debris flow entering link l stops (first link at or below
// l with gradient < G_dep), -1 if it leaves the network.
std::int32_t terminus(const NNet& g, std::int32_t l, double gdep)
{
    for (; l >= 0; l = g.net->link_receiver(l))
        if (g.grad[l] < gdep) return l;
    return -1;
}

// A trunk link: the network-outlet link with the largest outflow, then up
// three links along the largest donor.
std::int32_t trunk_link(const NNet& g)
{
    std::int32_t out = -1;
    for (std::int32_t l : g.net->links())
        if (g.net->link_receiver(l) < 0
            && (out < 0 || g.net->instantaneous()[g.net->link_pixels(l).back()].bulk
                               > g.net->instantaneous()[g.net->link_pixels(out).back()].bulk))
            out = l;
    for (int step = 0; step < 3; ++step)
    {
        std::int32_t best = -1;
        for (std::int32_t l : g.net->links())
            if (g.net->link_receiver(l) == out
                && (best < 0 || g.net->instantaneous()[g.net->link_pixels(l).back()].bulk
                                    > g.net->instantaneous()[g.net->link_pixels(best).back()].bulk))
                best = l;
        if (best < 0) break;
        out = best;
    }
    return out;
}

// Steep links (g >= gdep) that hollows' debris flows pass, upstream first.
std::vector<std::int32_t> steep_hollow_links(const NNet& g, double gdep)
{
    HollowPlacementParams hp;
    const HollowSet set = place_hollows(*g.flow, *g.net, nullptr, hp);
    std::vector<std::int32_t> out;
    for (const Hollow& h : set.hollows)
        if (g.grad[h.link] >= gdep) out.push_back(h.link);
    return out;
}

// (year, link): the first failure at or after from_year of a hollow in a
// steep link (failures are stateless, so a model built here agrees with the
// run's; seed 7, T_s = 10, R = 200 as ChainOpts).
std::pair<std::int64_t, std::int32_t> steep_failure(const NNet& g, double gdep, std::int64_t from_year)
{
    HollowPlacementParams hp;
    hp.capacity_m3 = 2000.0;
    const HollowSet set = place_hollows(*g.flow, *g.net, nullptr, hp);
    HollowStoreParams hs;
    hs.trigger_return_period_yr = 10.0;
    hs.mean_recurrence_yr = 200.0;
    hs.seed = 7;
    StorageNetwork n = *g.net;
    const HollowModel m(n, g.src, set, std::vector<Prod>(set.hollows.size(), inert_production()), hs);
    for (std::int64_t y = from_year; y < from_year + 100000; ++y)
        for (std::size_t i = 0; i < set.hollows.size(); ++i)
            if (g.grad[set.hollows[i].link] >= gdep && m.fails(i, y)) return {y, set.hollows[i].link};
    throw std::runtime_error("steep_failure: none found");
}

struct DiscardSink : public HollowFailureSink
{
    std::vector<double> bulk_by_year;
    void receive_failure(std::int32_t, std::int64_t, const Flux& wedge, double t) override
    {
        const std::size_t y = static_cast<std::size_t>(std::llround(t));
        if (bulk_by_year.size() <= y) bulk_by_year.resize(y + 1, 0.0);
        bulk_by_year[y] += wedge.bulk;
    }
};

// N1: link gradient on a plane.
void test_n1()
{
    const int nr = 40, nc = 60;
    lsdtt_raster_cpu ds = generate_diamond_square_surface(nr, nc, 30.0, 1, 0.5, 1.0, 0.0, 0.0);
    auto& z = ds.get_data_array();
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c) z(r, c) = static_cast<float>(0.05 * 30.0 * (nr - 1 - r));   // exact in float
    const NNet g = make_nnet(ds, 5);
    // Each column is a channel ending in a one-pixel outlet link on the base-
    // level edge; those have gradient 0 by definition.
    double worst = 0.0;
    long one_pixel = 0, multi = 0;
    bool one_ok = true;
    for (std::int32_t l : g.net->links())
    {
        if (g.net->link_pixels(l).size() < 2)
        {
            ++one_pixel;
            one_ok = one_ok && g.net->link_receiver(l) < 0 && g.grad[l] == 0.0;
            continue;
        }
        ++multi;
        worst = std::max(worst, rel_err(g.grad[l], 0.05));
        close_rel(g.grad[l], 0.05, 1e-12, "N1 plane gradient");
    }
    std::cout << "N1: " << g.net->links().size() << " links (" << one_pixel << " one-pixel outlet links), worst rel "
              << "error " << worst << "\n";
    check(multi > 10 && worst <= 1e-12, "N1 every link gradient on the plane = 0.05 (1e-12)");
    check(one_ok, "N1 one-pixel links are network outlets with gradient 0");
}

// N2: no events = reference, bit for bit.
void test_n2(const NNet& g, const Prod& P)
{
    ThreeRunParams tp;
    tp.spin_up_yr = 1000;
    tp.report_yr = 500;
    const std::vector<Prod> lp(static_cast<std::size_t>(g.max_link + 1), P);
    auto same_vec = [](const std::vector<double>& a, const std::vector<double>& b) {
        if (a.size() != b.size()) return false;
        for (std::size_t k = 0; k < a.size(); ++k)
            if (!(a[k] == b[k] || (std::isnan(a[k]) && std::isnan(b[k])))) return false;
        return true;
    };
    {
        StorageNetwork in = *g.net, rn = *g.net;
        ActiveLayerModel ar(rn, g.len, lp, ActiveLayerParams{});
        ChainOpts o;
        o.hollows = false;
        auto full = make_chain(g, P, o);
        const ThreeRunResult r = run_three(in, rn, ar, full->n, *full->comp, tp);
        const Signals s = compute_signals(r);
        bool same = true, zero = true;
        for (int c = 0; c < kNuclides; ++c) same = same && same_vec(r.conc[kFull][c], r.conc[kReference][c]);
        for (std::int64_t k : g.net->channel_order())
            zero = zero && s.storage[0][k] == 0.0 && s.storage[2][k] == 0.0 && s.storage_c14_be10[k] == 0.0
                   && r.stored_fraction[k] == 0.0;
        std::cout << "N2: no hollows, no events: full = reference " << same << ", storage signal zero " << zero
                  << " (" << g.net->channel_order().size() << " channel pixels, " << g.net->links().size()
                  << " links)\n";
        check(same, "N2 no events: full = reference at every pixel, all nuclides, bitwise");
        check(zero && full->ef->total_stored_g() == 0.0, "N2 no events: storage signal and stored fraction exactly 0");
    }
    {
        // Hollows that never fail (R = 0): event_fill + hollows = none + hollows.
        ChainOpts a, b;
        a.R = 0.0;
        b.R = 0.0;
        b.event_fill = false;
        StorageNetwork in1 = *g.net, rn1 = *g.net, in2 = *g.net, rn2 = *g.net;
        ActiveLayerModel ar1(rn1, g.len, lp, ActiveLayerParams{}), ar2(rn2, g.len, lp, ActiveLayerParams{});
        auto fa = make_chain(g, P, a);
        auto fb = make_chain(g, P, b);
        const ThreeRunResult ra = run_three(in1, rn1, ar1, fa->n, *fa->comp, tp);
        const ThreeRunResult rb = run_three(in2, rn2, ar2, fb->n, *fb->comp, tp);
        bool same = same_vec(ra.stored_fraction, rb.stored_fraction) && same_vec(ra.bulk_per_year, rb.bulk_per_year);
        for (int c = 0; c < kNuclides; ++c) same = same && same_vec(ra.conc[kFull][c], rb.conc[kFull][c]);
        std::cout << "N2: hollows with R = 0 (" << fa->set.hollows.size() << " hollows): event_fill = none "
                  << same << "\n";
        check(same && !fa->set.hollows.empty(), "N2 hollows that never fail: event_fill full run = none full run, bitwise");
    }
}

// N3: conservation of mass and atoms, inert production.
void test_n3(const NNet& g, const Prod& P)
{
    ChainOpts o;
    o.inert = true;
    o.ep.deposition_gradient = median_gradient(g);
    // One landslide on the trunk, and one in a steep hollow link in a year
    // its hollow fails, so the debris flow scours it.
    const std::int32_t tl = trunk_link(g);
    const auto sf = steep_failure(g, o.ep.deposition_gradient, 900);
    o.events = {{300, tl, 500.0, EventFillEvent::Type::landslide},
                {sf.first, sf.second, 800.0, EventFillEvent::Type::landslide}};
    auto c = make_chain(g, P, o);
    const int years = 2000;
    Flux out;
    for (int y = 0; y < years; ++y)
    {
        c->n.run_year(y, c->comp.get());
        out += outlet_sum(c->n, g);
    }
    Flux lat;
    for (std::int32_t l : g.net->links()) lat += g.net->link_lateral(l);
    const EventFillTotals& t = c->ef->totals();
    const Flux al = c->al->total_stock();
    const double in_m = lat.bulk * years + t.borrowed_g - t.withheld_g;
    const double out_m = out.bulk + al.bulk + c->hm->total_stored_g() + c->ef->total_stored_g();
    const double em = rel_err(in_m, out_m);
    close_rel(in_m, out_m, 1e-12, "N3 network mass");
    double ea = 0.0;
    for (int n = 0; n < kNuclides; ++n)
    {
        double hold = 0.0;
        for (std::size_t i = 0; i < c->hm->n_hollows(); ++i) hold += c->hm->atoms(i, n);
        const double in_a = lat.atoms[n] * years + t.borrowed_atoms[n] - t.withheld_atoms[n];
        const double out_a = out.atoms[n] + al.atoms[n] + hold + c->ef->total_atoms(n);
        ea = std::max(ea, rel_err(in_a, out_a));
        close_rel(in_a, out_a, 1e-12, "N3 network atoms");
    }
    double ec = 0.0;
    for (int k = 0; k < kEventFillClasses; ++k)
    {
        const double d = c->ef->class_deposited_g(k), r = c->ef->class_released_g(k) + c->ef->class_stored_g(k);
        ec = std::max(ec, rel_err(d, r));
        close_rel(d, r, 1e-12, "N3 floor per class");
    }
    const double released = t.scoured_g + t.flushed_g + t.incised_g + t.riser_g;
    const double ef_bal = rel_err(t.deposited_g, released + c->ef->total_stored_g());
    close_rel(t.deposited_g, released + c->ef->total_stored_g(), 1e-12, "N3 floor bulk");
    std::cout << "N3: " << c->log.size() << " failures, " << t.n_debris_flows << " debris flows, " << t.n_landslides
              << " landslides; deposited " << t.deposited_g / 1e6 << " t, scoured " << t.scoured_g / 1e6
              << " t, flushed " << t.flushed_g / 1e6 << " t, incised " << t.incised_g / 1e6 << " t, riser "
              << t.riser_g / 1e6 << " t, stored " << c->ef->total_stored_g() / 1e6 << " t, debt left "
              << c->ef->total_debt_g() / 1e6 << " t; rel errors: mass " << em << ", atoms " << ea
              << ", floor classes " << ec << ", floor bulk " << ef_bal << "\n";
    check(c->log.size() > 10 && t.n_landslides == 2 && t.deposited_g > 0.0 && t.scoured_g > 0.0,
          "N3 the run has failures, landslides, deposits and scour");
    check(em <= 1e-12 && ea <= 1e-12, "N3 lateral + borrowed - withheld = outlets + stores (mass, atoms) to 1e-12");
    check(ec <= 1e-12 && ef_bal <= 1e-12, "N3 floor balance per class and in bulk to 1e-12");
}

// N4: the walk, sheet geometry.
void test_n4(const NNet& g, const Prod& P)
{
    ChainOpts o;
    const double gdep = median_gradient(g);
    o.ep.deposition_gradient = gdep;
    // Landslides in steep hollow links give the passing flows something to
    // scour; one prescribed debris flow joins the walk.
    const std::vector<std::int32_t> steep = steep_hollow_links(g, gdep);
    for (std::size_t i = 0; i < steep.size(); ++i)
        o.events.push_back({static_cast<std::int64_t>(10 + 7 * i), steep[i], 300.0, EventFillEvent::Type::landslide});
    const std::int32_t df_link = steep.back();
    o.events.push_back({700, df_link, 400.0, EventFillEvent::Type::debris_flow});
    auto c = make_chain(g, P, o);
    const std::size_t nl = static_cast<std::size_t>(g.max_link + 1);
    std::vector<EventFillLinkTotals> before(nl);
    double worst = 0.0, export_err = 0.0;
    bool steep_no_deposit = true, gentle_no_scour = true;
    long n_years = 0, n_termini = 0;
    std::size_t seen = 0;
    double exported_before = 0.0;
    for (int y = 0; y < 1500; ++y)
    {
        for (std::int32_t l : g.net->links()) before[l] = c->ef->link_totals(l);
        exported_before = c->ef->totals().debris_flow_exported_g;
        c->n.run_year(y, c->comp.get());
        std::vector<double> pred(nl, 0.0);
        double pred_export = 0.0;
        if (y == 700)
        {
            const std::int32_t tl = terminus(g, df_link, gdep);
            (tl >= 0 ? pred[tl] : pred_export) += 400.0 * o.ep.fill_density_kg_m3 * 1.0e3;
        }
        for (; seen < c->log.size(); ++seen)
        {
            const auto& f = c->log[seen];
            const std::int32_t tl = terminus(g, c->set.hollows[f.hollow].link, gdep);
            (tl >= 0 ? pred[tl] : pred_export) += f.released_g;
        }
        for (std::int32_t l : g.net->links())
        {
            const double ds = c->ef->link_totals(l).scoured_g - before[l].scoured_g;
            const double dd = c->ef->link_totals(l).deposited_debris_flow_g - before[l].deposited_debris_flow_g;
            if (g.grad[l] >= gdep)
            {
                steep_no_deposit = steep_no_deposit && dd == 0.0;
                if (ds > 0.0)
                {
                    const std::int32_t tl = terminus(g, l, gdep);
                    (tl >= 0 ? pred[tl] : pred_export) += ds;
                }
            }
            else
                gentle_no_scour = gentle_no_scour && ds == 0.0;
        }
        bool any = false;
        for (std::int32_t l : g.net->links())
        {
            const double dd = c->ef->link_totals(l).deposited_debris_flow_g - before[l].deposited_debris_flow_g;
            if (g.grad[l] >= gdep) continue;
            if (pred[l] > 0.0 || dd > 0.0)
            {
                any = true;
                ++n_termini;
                worst = std::max(worst, rel_err(dd, pred[l]));
                close_rel(dd, pred[l], 1e-12, "N4 deposit at terminus");
            }
        }
        const double dx = c->ef->totals().debris_flow_exported_g - exported_before;
        if (pred_export > 0.0 || dx > 0.0)
        {
            export_err = std::max(export_err, rel_err(dx, pred_export));
            close_rel(dx, pred_export, 1e-12, "N4 exported");
        }
        n_years += any;
    }
    const EventFillTotals& t = c->ef->totals();
    std::cout << "N4: G_dep = median link gradient " << gdep << "; " << c->log.size() << " failures in " << n_years
              << " years, " << t.n_debris_flows << " debris flows (1 prescribed), " << t.n_landslides
              << " landslides in steep hollow links, " << n_termini << " terminus deposits; scoured "
              << t.scoured_g / 1e6 << " t; worst rel error at termini " << worst << ", exported " << export_err << "\n";
    check(n_termini > 10 && t.scoured_g > 0.0 && t.n_debris_flows == static_cast<long>(c->log.size()) + 1
              && worst <= 1e-12 && export_err <= 1e-12,
          "N4 deposit at the first link with g < G_dep = wedges + scour on the way (1e-12)");
    check(steep_no_deposit, "N4 sheet: no debris-flow deposit in links the flows pass through");
    check(gentle_no_scour, "N4 no scour in a link where flows stop");
}

// N4b: a debris-flow path narrower than the slot (findings of WP 3a/3b).
void test_n4b(const Prod& P)
{
    EventFillReachParams p;                 // s0 = 0.3, incision 36 g cm^-2 yr^-1
    p.riser_retreat_rate_m_yr = 0.0;
    p.flood_scour_depth = 0.0;
    EventFillReach r(kFloorM2, kLengthM, P, p, 0.0);
    r.deposit(0.0, 90.0, kQ, kInherited);
    r.debris_flow_scour(1.0, 0.25);         // 5 m path in a 20 m floor
    const double sliver = r.floor().fill_width(0.25, 0.3);
    const double zc = r.channel_level(), s = r.slot_fraction();
    const double held = r.floor().mass_above(0.0, 0.3, 0.0);
    const FloorRelease ev = r.evolve_year(2.0);
    const double left = r.floor().fill_width(0.0, 0.3);
    std::cout << "N4b: path 0.25 < slot 0.3: after the flow z_c = " << zc << ", s = " << s << ", fill in [0.25, 0.3) "
              << sliver << " of the width; the next incision takes " << ev.bulk_g() / 1e6 << " t (held "
              << held / 1e6 << " t), leaving " << left << "\n";
    check(zc == 0.0 && s == 0.3 && rel_err(sliver, 0.05) < 1e-12, "N4b narrow path leaves fill in [path, s) above z_c = 0");
    check(left == 0.0 && rel_err(ev.bulk_g(), held) < 1e-12 && rel_err(held, 0.05 * kFloorCm2 * 90.0) < 1e-12,
          "N4b the next slot incision takes that fill in one cut");
    // With no incision, no flush and proportional retreat it is never taken.
    EventFillReachParams q = p;
    q.incision_rate = 0.0;
    q.riser_retreat_rate_m_yr = 0.06;
    q.order = RiserRetreatOrder::proportional;
    EventFillReach r2(kFloorM2, kLengthM, P, q, 0.0);
    r2.deposit(0.0, 90.0, kQ, kInherited);
    r2.debris_flow_scour(1.0, 0.25);
    for (int y = 2; y < 200; ++y) r2.evolve_year(y);
    std::cout << "N4b: no incision, proportional retreat: after 200 yr fill in [0.25, 0.3) "
              << r2.floor().fill_width(0.25, 0.3) << ", outside the slot " << r2.floor().fill_width(0.3, 1.0) << "\n";
    check(rel_err(r2.floor().fill_width(0.25, 0.3), 0.05) < 1e-12,
          "N4b no incision, proportional order: the sliver in the slot stays");
}

// N5: the walk, wedge geometry, first failure year (empty floors: no scour).
void test_n5(const NNet& g, const Prod& P)
{
    ChainOpts o;
    const double gdep = median_gradient(g);
    o.ep.deposition_gradient = gdep;
    o.ep.geometry = EventFillGeometry::wedge;
    o.ep.wedge_length_m = 500.0;
    auto c = make_chain(g, P, o);
    int y = 0;
    for (; y < 2000 && c->log.empty(); ++y) c->n.run_year(y, c->comp.get());
    const std::size_t nl = static_cast<std::size_t>(g.max_link + 1);
    std::vector<double> pred(nl, 0.0);
    double pred_export = 0.0;
    std::vector<double> L(nl, 0.0);
    for (std::int32_t l : g.net->links())
        for (std::int64_t k : g.net->link_pixels(l)) L[l] += g.len[k];
    for (const auto& f : c->log)
    {
        double M = f.released_g;
        std::int32_t l = c->set.hollows[f.hollow].link;
        for (; l >= 0; l = g.net->link_receiver(l))
        {
            if (g.grad[l] < gdep) { pred[l] += M; M = 0.0; break; }
            pred[l] += M * (1.0 - std::exp(-L[l] / 500.0));
            M *= std::exp(-L[l] / 500.0);
        }
        pred_export += M;
    }
    double worst = 0.0;
    long n = 0;
    for (std::int32_t l : g.net->links())
    {
        const double d = c->ef->link_totals(l).deposited_debris_flow_g;
        if (pred[l] > 0.0 || d > 0.0)
        {
            ++n;
            worst = std::max(worst, rel_err(d, pred[l]));
            close_rel(d, pred[l], 1e-12, "N5 wedge deposit");
        }
    }
    const double ex = c->ef->totals().debris_flow_exported_g;
    if (pred_export > 0.0 || ex > 0.0) worst = std::max(worst, rel_err(ex, pred_export));
    std::cout << "N5: first failure year " << y - 1 << ": " << c->log.size() << " failures, " << n
              << " links with wedge deposits, exported " << ex / 1e6 << " t, scoured "
              << c->ef->totals().scoured_g << " g; worst rel error " << worst << "\n";
    check(n > 1 && c->ef->totals().scoured_g == 0.0 && worst <= 1e-12,
          "N5 wedge deposits M0 prod exp(-L_j/l)(1 - exp(-L_k/l)), terminus the rest (1e-12)");
}

// N6: G_dep = 0, every flow leaves the outlet in its year.
void test_n6(const NNet& g, const Prod& P)
{
    ChainOpts a, b;
    a.ep.deposition_gradient = 0.0;
    DiscardSink discard;
    b.event_fill = false;
    b.sink_to_event_fill = false;
    b.other_sink = &discard;
    auto ca = make_chain(g, P, a);
    auto cb = make_chain(g, P, b);
    double worst = 0.0, wedges = 0.0;
    long years_with = 0;
    for (int y = 0; y < 1000; ++y)
    {
        ca->n.run_year(y, ca->comp.get());
        cb->n.run_year(y, cb->comp.get());
        const double fa = outlet_sum(ca->n, g).bulk, fb = outlet_sum(cb->n, g).bulk;
        const double w = static_cast<std::size_t>(y) < discard.bulk_by_year.size() ? discard.bulk_by_year[y] : 0.0;
        wedges += w;
        years_with += w > 0.0;
        const double e = std::fabs((fa - fb) - w) / fa;
        worst = std::max(worst, e);
    }
    g_worst["N6 outlet rise"] = std::max(g_worst["N6 outlet rise"], worst);
    const double ex = ca->ef->totals().debris_flow_exported_g;
    std::cout << "N6: G_dep = 0: " << years_with << " failure years, wedges " << wedges / 1e6 << " t, exported "
              << ex / 1e6 << " t; worst |rise - wedges| / outlet flux " << worst << ", floor stored "
              << ca->ef->total_stored_g() << " g\n";
    check(years_with > 5 && worst <= 1e-12, "N6 the outlet flux rises by the failures' bulk in their year (1e-12)");
    check(rel_err(ex, wedges) <= 1e-12 && ca->ef->total_stored_g() == 0.0,
          "N6 debris_flow_exported_g = the wedges; nothing stored");
}

// N7: immediate release (metamorphic): event_fill + hollows = none + hollows.
void test_n7(const NNet& g, const Prod& P)
{
    // Active bed instantaneous: the none run's lateral reservoir releases
    // tau x the wedge in the year after a failure, and a wedge is ~1e5 times a
    // first-order link's annual flux, so tau must be < ~1e-18 yr for 1e-12.
    ChainOpts a, b;
    a.ap.virtual_velocity_m_yr = 1.0e24;
    b.ap.virtual_velocity_m_yr = 1.0e24;
    a.ep.reach.incision_rate = 1.0e9 * a.ep.fill_density_kg_m3 / 10.0;   // 1e9 m/yr in g cm^-2 yr^-1
    a.ep.reach.riser_retreat_rate_m_yr = 1.0e9;
    a.ep.reach.flood_scour_depth = 0.0;
    a.ep.deposition_gradient = 10.0;
    b.event_fill = false;
    auto ca = make_chain(g, P, a);
    auto cb = make_chain(g, P, b);
    double worst = 0.0;
    for (int y = 0; y < 1000; ++y)
    {
        ca->n.run_year(y, ca->comp.get());
        cb->n.run_year(y, cb->comp.get());
        for (std::int64_t k : g.net->channel_order())
        {
            const Flux fa = ca->n.last_flux(k), fb = cb->n.last_flux(k);
            worst = std::max({worst, rel_err(fa.bulk, fb.bulk), rel_err(fa.atoms[0], fb.atoms[0]),
                              rel_err(fa.atoms[2], fb.atoms[2])});
        }
    }
    g_worst["N7 immediate release"] = std::max(g_worst["N7 immediate release"], worst);
    const EventFillTotals& t = ca->ef->totals();
    std::cout << "N7: " << ca->log.size() << " failures, deposited " << t.deposited_g / 1e6 << " t, released "
              << (t.incised_g + t.riser_g) / 1e6 << " t, stored " << ca->ef->total_stored_g()
              << " g; worst rel difference (bulk, Be-10, C-14) at every channel pixel and year " << worst << "\n";
    check(ca->log.size() > 5 && t.deposited_g > 0.0 && worst <= 1e-12,
          "N7 immediate release: event_fill + hollows = none + hollows at every channel pixel (1e-12)");
}

// N8: D18 and determinism.
void test_n8(const NNet& g, const Prod& P)
{
    const int years = 2000;
    auto run = [&](ChainOpts o, std::vector<double>* flood_log, std::vector<Flux>* hist) {
        auto c = make_chain(g, P, o);
        if (flood_log && c->ef) c->ef->set_flood_log(flood_log);
        for (int y = 0; y < years; ++y)
        {
            c->n.run_year(y, c->comp.get());
            if (hist) hist->push_back(outlet_sum(c->n, g));
        }
        return c;
    };
    ChainOpts base;
    base.ep.deposition_gradient = median_gradient(g);
    ChainOpts none = base;
    none.event_fill = false;
    std::vector<double> log1, log2;
    std::vector<Flux> h1, h2, h3;
    auto ca = run(base, &log1, &h1);
    auto cb = run(none, nullptr, nullptr);
    bool fail_same = ca->log.size() == cb->log.size();
    for (std::size_t k = 0; fail_same && k < ca->log.size(); ++k)
        fail_same = ca->log[k].year == cb->log[k].year && ca->log[k].hollow == cb->log[k].hollow
                    && ca->log[k].released_g == cb->log[k].released_g;
    check(fail_same && !ca->log.empty(), "N8 hollow failure log bitwise identical in the event_fill and none full runs");

    ChainOpts slow = base;
    slow.ep.reach.incision_rate = 9.0;
    auto cs = run(slow, &log2, nullptr);
    check(log1 == log2 && log1.size() == static_cast<std::size_t>(years), "N8 flood log identical when r_i changes");
    // D18: the flood stream is the hollows' storm stream.
    const GumbelFloodForcing storms(base.seed, true);
    const double ys = ReachCapacityModel::gumbel_reduced_variate(base.Ts);
    bool stream = true, in_storm = true;
    for (int y = 0; y < years; ++y) stream = stream && log1[static_cast<std::size_t>(y)] == storms.variate(y, -1);
    for (const auto& f : ca->log) in_storm = in_storm && log1[static_cast<std::size_t>(f.year)] >= ys;
    check(stream, "N8 D18: flood variates = the hollows' storm stream (same seed), bitwise");
    check(in_storm, "N8 D18: every failure in a year whose flood variate reaches the storm threshold");
    auto cc = run(base, nullptr, &h2);
    bool same = h1.size() == h2.size();
    for (std::size_t k = 0; same && k < h1.size(); ++k)
    {
        same = same && h1[k].bulk == h2[k].bulk && h1[k].weight == h2[k].weight && h1[k].stored == h2[k].stored;
        for (int n = 0; n < kNuclides; ++n) same = same && h1[k].atoms[n] == h2[k].atoms[n];
    }
    ChainOpts other = base;
    other.seed = base.seed + 1;
    auto cd = run(other, nullptr, &h3);
    bool differs = false;
    for (std::size_t k = 0; k < h1.size() && k < h3.size(); ++k) differs = differs || h1[k].bulk != h3[k].bulk;
    std::cout << "N8: " << ca->log.size() << " failures in both runs; " << ca->ef->totals().n_flush_link_years
              << " flush link-years (r_i 36: " << ca->ef->totals().n_flush_link_years << ", r_i 9: "
              << cs->ef->totals().n_flush_link_years << "); same seed identical " << same << ", seed + 1 differs "
              << differs << "\n";
    check(ca->ef->totals().n_flush_link_years > 0, "N8 flushes happen");
    check(same, "N8 same seed: outlet history bitwise identical");
    check(differs, "N8 seed + 1: outlet history differs");
}

// N9: debt, and refusals.
void test_n9(const NNet& g, const Prod& P)
{
    ChainOpts o;
    o.hollows = false;
    const std::int32_t tl = trunk_link(g);
    o.events = {{100, tl, 500.0, EventFillEvent::Type::landslide}, {400, tl, 300.0, EventFillEvent::Type::landslide}};
    auto c = make_chain(g, P, o);
    c->al->initialise_at_instantaneous(c->n);
    const double al0 = c->al->total_stock().bulk;
    const int years = 3000;
    double out = 0.0;
    for (int y = 0; y < years; ++y)
    {
        c->n.run_year(y, c->comp.get());
        out += outlet_sum(c->n, g).bulk;
    }
    double lat = 0.0;
    for (std::int32_t l : g.net->links()) lat += g.net->link_lateral(l).bulk;
    const EventFillTotals& t = c->ef->totals();
    const double M = 800.0 * o.ep.fill_density_kg_m3 * 1.0e3;
    const double eb = rel_err(t.borrowed_g, M);
    close_rel(t.borrowed_g, M, 1e-12, "N9 borrowed");
    const double supply = lat * years, dstore = c->al->total_stock().bulk - al0 + c->ef->total_stored_g();
    const double eo = rel_err(out, supply - dstore);
    close_rel(out, supply - dstore, 1e-9, "N9 outlet after repayment");
    std::cout << "N9: trunk link " << tl << " (gradient " << g.grad[tl] << "): borrowed " << t.borrowed_g / 1e6
              << " t (rel error " << eb << "), withheld " << t.withheld_g / 1e6 << " t, debt left "
              << c->ef->total_debt_g() << " g, floor stored " << c->ef->total_stored_g() / 1e6
              << " t; outlet vs supply - storage rel error " << eo << "\n";
    check(eb <= 1e-12 && t.n_landslides == 2 && t.prescribed_g == t.borrowed_g, "N9 borrowed = the two landslides' mass");
    check(c->ef->total_debt_g() == 0.0 && t.withheld_g == t.borrowed_g, "N9 the debt is repaid");
    check(eo <= 1e-9, "N9 cumulative outlet = supply - storage once the debt is repaid (1e-9)");

    // Refusals.
    const std::vector<Prod> lp(static_cast<std::size_t>(g.max_link + 1), P);
    StorageNetwork n = *g.net;
    auto refused = [&](const EventFillParams& p, const std::vector<EventFillEvent>& ev) {
        return throws([&] { EventFillModel m(n, g.src, g.area, g.len, g.grad, lp, ev, p); });
    };
    EventFillParams p;
    p.reach.incision_rate = -1.0;
    check(refused(p, {}), "N9 negative incision rate refused");
    p = EventFillParams(); p.reach.riser_retreat_rate_m_yr = -0.1;
    check(refused(p, {}), "N9 negative riser rate refused");
    p = EventFillParams(); p.reach.slot_width_fraction = 0.0;
    check(refused(p, {}), "N9 slot fraction 0 refused");
    p = EventFillParams(); p.reach.slot_width_fraction = 1.2;
    check(refused(p, {}), "N9 slot fraction > 1 refused");
    p = EventFillParams(); p.reach.stranded_fraction = 0.7;
    check(refused(p, {}), "N9 stranded fraction = 1 - s0 refused");
    p = EventFillParams(); p.withhold_fraction = 0.0;
    check(refused(p, {}), "N9 withhold fraction 0 refused");
    p = EventFillParams();
    check(refused(p, {{10, g.max_link + 5, 100.0, EventFillEvent::Type::landslide}}), "N9 event off the network refused");
    check(refused(p, {{10, tl, -5.0, EventFillEvent::Type::landslide}}), "N9 negative event volume refused");
    check(throws([] { (void)event_fill_event_type("rockfall"); }), "N9 unknown event type refused");
    check(event_fill_event_type("landslide") == EventFillEvent::Type::landslide
              && event_fill_event_type("debris_flow") == EventFillEvent::Type::debris_flow,
          "N9 event types parsed");
    check(!refused(EventFillParams(), {}), "N9 default parameters accepted");
}

// N10: the debris-flow path fraction p_l = min(1 - sigma, w_path / W_l) in the
// network model. Elsewhere the scour is read from the code (N4) or the
// fraction is passed in by hand (part R), so this is the only check of p_l.
void test_n10(const NNet& g, const Prod& P)
{
    const std::int32_t tl = trunk_link(g);
    // W_l found here from the width law (EventFillParams defaults), not read
    // from the model.
    const EventFillParams d;
    double F = 0.0, L = 0.0;
    for (std::int64_t k : g.net->link_pixels(tl))
    {
        F += d.valley_to_channel_width_ratio * d.width_coefficient * std::pow(g.area[k], d.width_exponent) * g.len[k];
        L += g.len[k];
    }
    const double W = F / L, sigma = 0.1;
    const double M = 500.0 * d.fill_density_kg_m3 * 1.0e3, Mdf = 100.0 * d.fill_density_kg_m3 * 1.0e3;
    for (double ratio : {0.5, 10.0})
    {
        ChainOpts o;
        o.hollows = false;
        o.ep.deposition_gradient = 0.0;               // every flow scours its way out
        o.ep.reach.incision_rate = 0.0;
        o.ep.reach.riser_retreat_rate_m_yr = 0.0;
        o.ep.reach.flood_scour_depth = 0.0;
        o.ep.reach.stranded_fraction = sigma;
        o.ep.debris_flow_path_width_m = ratio * W;
        o.events = {{10, tl, 500.0, EventFillEvent::Type::landslide}, {20, tl, 100.0, EventFillEvent::Type::debris_flow}};
        auto c = make_chain(g, P, o);
        for (int y = 0; y < 30; ++y) c->n.run_year(y, c->comp.get());
        const double p = std::min(1.0 - sigma, ratio);
        const double sc = c->ef->link_totals(tl).scoured_g, left = c->ef->reach(tl).floor().stored_g();
        const double ex = c->ef->totals().debris_flow_exported_g;
        std::cout << "N10: trunk link " << tl << ", W = " << W << " m (model " << c->ef->reach(tl).mean_valley_width_m()
                  << "), path " << ratio << " W: scoured " << sc / M << " of the fill (expected " << p << "), left "
                  << left / M << ", exported " << ex / 1e6 << " t\n";
        const std::string tag = "N10 path " + num(ratio) + " W: ";
        check(close_rel(c->ef->reach(tl).mean_valley_width_m(), W, 1e-12, "N10 mean width"), tag + "W = F / L of the width law");
        check(close_rel(sc, p * M, 1e-12, "N10 scour"), tag + "scoured = min(1 - sigma, w_path / W) x fill");
        check(close_rel(left, (1.0 - p) * M, 1e-12, "N10 left"), tag + "the margin beyond the path stays");
        check(close_rel(ex, Mdf + p * M, 1e-12, "N10 export"), tag + "exported = flow + its scour");
    }
}

// N11: each link's floor stacks use that link's production (link_production
// by link id). Three runs with one landslide on the trunk link: production P
// everywhere but 2P at the trunk link, 2P everywhere, P everywhere. Only the
// trunk floor holds fill, so the first equals the second bitwise and differs
// from the third.
void test_n11(const NNet& g, const Prod& P)
{
    const std::int32_t tl = trunk_link(g);
    Prod P2 = P;
    for (auto& p : P2)
        for (double& v : p.P) v *= 2.0;
    const std::size_t nl = static_cast<std::size_t>(g.max_link + 1);
    std::vector<Prod> one(nl, P), two(nl, P2), mixed(nl, P);
    mixed[static_cast<std::size_t>(tl)] = P2;
    const std::vector<EventFillEvent> ev = {{10, tl, 500.0, EventFillEvent::Type::landslide}};
    auto run = [&](const std::vector<Prod>& lp) {
        StorageNetwork n = *g.net;
        ActiveLayerModel al(n, g.len, one, ActiveLayerParams{});
        EventFillParams ep;
        ep.reach.flood_scour_depth = 0.0;
        EventFillModel ef(n, g.src, g.area, g.len, g.grad, lp, ev, ep);
        CompositeStorageModel comp({&al, &ef});
        std::vector<Flux> h;
        for (int y = 0; y < 400; ++y)
        {
            n.run_year(y, &comp);
            h.push_back(outlet_sum(n, g));
        }
        return h;
    };
    const std::vector<Flux> hm = run(mixed), h2 = run(two), h1 = run(one);
    bool same = hm.size() == h2.size();
    double max_diff = 0.0;
    for (std::size_t k = 0; same && k < hm.size(); ++k)
        for (int n = 0; n < kNuclides; ++n) same = same && hm[k].atoms[n] == h2[k].atoms[n] && hm[k].bulk == h2[k].bulk;
    for (std::size_t k = 0; k < hm.size(); ++k) max_diff = std::max(max_diff, rel_err(hm[k].atoms[0], h1[k].atoms[0]));
    std::cout << "N11: trunk link " << tl << ": 2P there only = 2P everywhere " << same
              << "; max yearly outlet Be-10 rel difference from P everywhere " << max_diff << "\n";
    check(tl != 0, "N11 the trunk link is not link 0 (so a lookup of entry 0 would be wrong)");
    check(same, "N11 a floor uses its own link's production: 2P at the trunk only = 2P everywhere, bitwise");
    check(max_diff > 0.0, "N11 ... and differs from P everywhere");
}

// N12: residence pieces of the network model. Transit pieces are recorded from
// record_from_yr only and sum, every year, to that year's release (scour,
// flush, incision, riser); inventory snapshots are taken in the last year of
// each interval after record_from_yr and sum to the floor store then.
void test_n12(const NNet& g, const Prod& P)
{
    ChainOpts o;
    o.ep.deposition_gradient = median_gradient(g);
    o.ep.record_from_yr = 500.0;
    o.ep.inventory_interval_yr = 100.0;
    // Landslide fills in the steep hollow links after record_from_yr, so the
    // passing flows scour (scour is released, and recorded, in steep links).
    const std::vector<std::int32_t> steep = steep_hollow_links(g, o.ep.deposition_gradient);
    for (std::size_t i = 0; i < steep.size(); ++i)
        o.events.push_back({static_cast<std::int64_t>(510 + 7 * i), steep[i], 300.0, EventFillEvent::Type::landslide});
    auto c = make_chain(g, P, o);
    auto released = [&] {
        const EventFillTotals& t = c->ef->totals();
        return t.scoured_g + t.flushed_g + t.incised_g + t.riser_g;
    };
    bool before_none = true, transit_ok = true, snap_ok = true, off_ok = true, times_ok = true;
    double released_before = 0.0, worst = 0.0, scoured_after = 0.0;
    int n_snap = 0;
    for (int y = 0; y < 1000; ++y)
    {
        const std::size_t nt = c->ef->transit_pieces().size(), ni = c->ef->inventory_pieces().size();
        const double r0 = released(), sc0 = c->ef->totals().scoured_g;
        c->n.run_year(y, c->comp.get());
        const double dr = released() - r0;
        if (y >= 500) scoured_after += c->ef->totals().scoured_g - sc0;
        double st = 0.0, si = 0.0;
        for (std::size_t k = nt; k < c->ef->transit_pieces().size(); ++k)
        {
            st += c->ef->transit_pieces()[k].mass_g;
            times_ok = times_ok && c->ef->transit_pieces()[k].time_yr >= 0.0 && c->ef->transit_pieces()[k].time_yr <= y;
        }
        for (std::size_t k = ni; k < c->ef->inventory_pieces().size(); ++k)
        {
            si += c->ef->inventory_pieces()[k].mass_g;
            times_ok = times_ok && c->ef->inventory_pieces()[k].time_yr >= 0.0 && c->ef->inventory_pieces()[k].time_yr <= y;
        }
        const bool grew_t = c->ef->transit_pieces().size() > nt, grew_i = c->ef->inventory_pieces().size() > ni;
        if (y < 500)
        {
            released_before += dr;
            before_none = before_none && !grew_t && !grew_i;
            continue;
        }
        if (dr > 0.0 || st > 0.0)
        {
            worst = std::max(worst, rel_err(st, dr));
            transit_ok = transit_ok && close_rel(st, dr, 1e-12, "N12 transit = release");
        }
        if ((y - 500 + 1) % 100 == 0)
        {
            ++n_snap;
            snap_ok = snap_ok && grew_i && close_rel(si, c->ef->total_stored_g(), 1e-12, "N12 snapshot = store");
        }
        else
            off_ok = off_ok && !grew_i;
    }
    std::cout << "N12: released before record_from " << released_before / 1e6 << " t; " << c->ef->transit_pieces().size()
              << " transit and " << c->ef->inventory_pieces().size() << " inventory pieces after; " << n_snap
              << " snapshots; scoured after record_from " << scoured_after / 1e6 << " t; worst transit vs release "
              << worst << "\n";
    check(released_before > 0.0 && before_none, "N12 nothing recorded before record_from_yr (with releases then)");
    check(transit_ok && !c->ef->transit_pieces().empty() && scoured_after > 0.0,
          "N12 transit pieces sum to each year's release, scour included (1e-12)");
    check(snap_ok && off_ok && n_snap == 5, "N12 inventory snapshots in the last year of each interval = the floor store");
    check(times_ok, "N12 transit times and inventory ages in [0, t]");
}

void test_network(const Prod& P)
{
    auto timed = [](const char* name, auto fn) {
        const auto t0 = std::chrono::steady_clock::now();
        fn();
        const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << name << ": " << std::setprecision(3) << s << " s\n" << std::setprecision(6);
    };
    timed("N1", [&] { test_n1(); });
    const NNet g = make_nnet(diamond_square_n(), 40);
    timed("N2", [&] { test_n2(g, P); });
    timed("N3", [&] { test_n3(g, P); });
    timed("N4", [&] { test_n4(g, P); });
    timed("N4b", [&] { test_n4b(P); });
    timed("N5", [&] { test_n5(g, P); });
    timed("N6", [&] { test_n6(g, P); });
    timed("N7", [&] { test_n7(g, P); });
    timed("N8", [&] { test_n8(g, P); });
    timed("N9", [&] { test_n9(g, P); });
    timed("N10", [&] { test_n10(g, P); });
    timed("N11", [&] { test_n11(g, P); });
    timed("N12", [&] { test_n12(g, P); });
}

// ==== Part V: validation reports ==============================================

// T-D6: one link, W = 200 m, L = 5 km, a uniform fill of 1e7 m^3 (H = 10 m),
// default rates (incision 0.2 m/yr, riser 0.06 m/yr per bank, s0 = 0.3,
// sigma = 0, nearest first). Flood flushes are driven by the network model's
// flood stream, not by evolve_year, so none act here (as in R1). Asserted: the
// exported share every year = the R1 closed form (1e-12). Printed: t50, the
// share at the vertical-to-lateral transition, and the (r_i, r_b) that would
// export half the fill within 5 yr, against Mount Adams (about 50 % of ~1e7 m^3
// in < 5 yr, as reported by Croissant et al. 2017). The geometry is
// illustrative, not Mount Adams's measured valley.
int t50_years(double H_m, double W_m, double r_i_m_yr, double r_b_m_yr, double s0, int max_years, double* share_out)
{
    EventFillReachParams p;
    p.incision_rate = r_i_m_yr * 1800.0 / 10.0;
    p.riser_retreat_rate_m_yr = r_b_m_yr;
    p.slot_width_fraction = s0;
    EventFillReach reach(W_m * 5000.0, 5000.0, inert_production(), p, 0.0);
    const double H = H_m * 1800.0 / 10.0, M = H * W_m * 5000.0 * 1.0e4;
    reach.deposit(0.0, H, kQ, kInherited);
    double out = 0.0;
    for (int n = 1; n <= max_years; ++n)
    {
        out += reach.evolve_year(double(n)).bulk_g();
        if (out / M >= 0.5)
        {
            if (share_out) *share_out = out / M;
            return n;
        }
    }
    return -1;
}

void test_td6()
{
    const double W = 200.0, Lm = 5000.0, V = 1.0e7, rho = 1800.0;
    const double H_m = V / (W * Lm);                 // 10 m
    EventFillReachParams p;                           // defaults
    const double H = H_m * rho / 10.0;                // g cm^-2
    const double F_cm2 = W * Lm * 1.0e4;
    EventFillReach reach(W * Lm, Lm, inert_production(), p, 0.0);
    reach.deposit(0.0, H, kQ, kInherited);
    const double s0 = p.slot_width_fraction, delta = p.incision_rate;
    const double ds = 2.0 * p.riser_retreat_rate_m_yr / W;
    const int K1 = int(std::ceil(H / delta));
    double out = 0.0, inc = 0.0, worst = 0.0, share_transition = -1.0, share_k1m1 = -1.0;
    int t50 = -1, n_full = -1;
    bool ok = true;
    for (int n = 1; n <= K1 + 1300; ++n)
    {
        double inc_n = 0.0;
        out += reach.evolve_year(double(n), &inc_n).bulk_g();
        inc += inc_n;
        const double share = out / (H * F_cm2);
        const double expect = n < K1 ? s0 * std::min(n * delta, H) / H : std::min(1.0, s0 + (n - K1 + 1) * ds);
        worst = std::max(worst, std::fabs(share - expect));
        ok = ok && std::fabs(share - expect) <= 1e-12;
        if (n == K1 - 1) share_k1m1 = share;
        if (n == K1) share_transition = inc / (H * F_cm2);   // phase 1 only, before that year's widening
        if (t50 < 0 && share >= 0.5) t50 = n;
        if (n_full < 0 && expect == 1.0) n_full = n;
    }
    double& w = g_worst["T-D6 share (abs)"];
    w = std::max(w, worst);
    check(ok, "T-D6 exported share every year = the R1 closed form (1e-12; worst " + std::to_string(worst) + ")");
    check(n_full > 0 && reach.floor().stored_g() <= 1e-12 * H * F_cm2, "T-D6 floor emptied");

    // Closed form t50 (annual steps): K1 + ceil((0.5 - s0) / ds) - 1.
    const int t50_closed = K1 + int(std::ceil((0.5 - s0) / ds - 1e-9)) - 1;
    const double t50_cont = H_m / 0.2 + (0.5 - s0) * W / (2.0 * p.riser_retreat_rate_m_yr);
    std::cout << std::setprecision(6) << "T-D6: W = " << W << " m, L = " << Lm << " m, V = " << V << " m^3, H = " << H_m
              << " m (" << H << " g cm^-2); r_i 0.2 m/yr (" << delta << " g cm^-2/yr), r_b " << p.riser_retreat_rate_m_yr
              << " m/yr per bank, s0 " << s0 << ", sigma " << p.stranded_fraction << ", no flush\n"
              << "T-D6: phase 1 lasts K1 = " << K1 << " yr; share after year K1 - 1 = " << share_k1m1
              << "; share exported by incision when the slot reaches bedrock (vertical-to-lateral transition) = "
              << share_transition << " (Croissant et al. 2017: 50-70 %)\n"
              << "T-D6: phase 2 widens " << ds << " of W a year; floor empty after " << n_full << " yr\n"
              << "T-D6: t50 simulated " << t50 << " yr, closed form (annual steps) " << t50_closed
              << " yr, continuous H/r_i + 0.2 W/(2 r_b) = " << t50_cont << " yr; Mount Adams: ~50 % in < 5 yr\n"
              << "T-D6: r_i for t50 < 5 yr at r_b = 0.06 m/yr: none (phase 2 alone needs "
              << (0.5 - s0) * W / (2.0 * p.riser_retreat_rate_m_yr) << " yr)\n"
              << "T-D6: (r_i, r_b) on H/r_i + 0.2 W/(2 r_b) = 5 yr, i.e. r_b = 20 / (5 - 10/r_i) m/yr (r_i > 2 m/yr); "
                 "simulated t50 (annual steps; phase 2 starts in the year the slot reaches bedrock) at that pair:\n";
    for (double ri : {2.5, 3.0, 4.0, 5.0, 10.0, 20.0, 50.0, 100.0, 1.0e6})
    {
        const double rb = 0.2 * W / (2.0 * (5.0 - H_m / ri));
        double sh = 0.0;
        const int a = t50_years(H_m, W, ri, rb, s0, 100000, &sh);
        std::cout << "T-D6:   r_i " << std::setw(8) << ri << " m/yr  r_b " << std::setw(9) << rb
                  << " m/yr per bank  t50 " << a << " yr (share then " << sh << ")\n";
    }
    std::cout << std::setprecision(6);
}

}  // namespace

int main(int argc, char* argv[])
{
    if (argc < 2)
    {
        std::cerr << "Usage: lsdtt-test-cosmo-storage-event-fill <crn_parameters.nc>\n";
        return 2;
    }
    try
    {
        const CrnNcData nc = lsdtt_crn_parameters::load_nc_data(argv[1]);
        const Prod P = site_production(nc);
        auto timed = [](const char* name, auto fn) {
            const auto t0 = std::chrono::steady_clock::now();
            fn();
            const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::cout << name << ": " << std::setprecision(3) << s << " s\n";
        };
        timed("F1", [&] { test_split_merge(P); });
        timed("F2", [&] { test_conservation(); });
        timed("T-V5 primitive", [&] { test_tv5_primitive(P); });
        timed("T-V6a", [&] { test_tv6a(P); });
        timed("T-V6b", [&] { test_tv6b(P); });
        timed("T-V8", [&] { test_tv8(); });
        timed("N", [&] { test_negative_floor(P); });
        timed("T-V5 reach", [&] { test_tv5_reach(P); });
        timed("R1", [&] { test_r1(P); });
        timed("R2", [&] { test_r2(P); });
        timed("R3", [&] { test_r3(P); });
        timed("R4", [&] { test_r4(P); });
        timed("R5", [&] { test_r5(); });
        timed("T-V11 + A2", [&] { test_tv11(); });
        timed("N reach", [&] { test_negative_reach(P); });
        test_network(P);
        timed("T-D6", [&] { test_td6(); });
    }
    catch (const std::exception& e)
    {
        std::cerr << "FAIL: unexpected exception: " << e.what() << "\n";
        return 1;
    }
    for (const auto& w : g_worst)
        std::cout << "worst rel error  " << std::left << std::setw(24) << w.first << std::scientific
                  << std::setprecision(2) << w.second << std::defaultfloat << "\n";
    std::cout << g_checks << " checks, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}
