// test_cosmo_storage_stratigraphy.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Phase 1 of the cosmogenic sand-storage tracer: the atom-carrying
// stratigraphic stack.
//
//   P   profile: a single deposit buried in place has, at every depth z, the
//       Stage 0 / particle burial concentration buried_conc(c0, z, t); after a
//       partial removal r it has buried_conc(c0, z + r, t)      (exact_solution)
//   S   slab: a deposit of thickness h under overburden z, released after t,
//       carries the depth average of buried_conc over [z, z + h] (64-point
//       Gauss-Legendre); as h -> 0 it is the Stage 0 point value at z, the
//       single-link reproduction of the Stage 0 storage cases    (exact_solution)
//   C   random deposit/removal sequences (two classes, three nuclides):
//       mass and atoms before a removal = removed + remaining     (property)
//   L   lazy update = annual stepping, for the remaining profile and the
//       released atoms                                            (metamorphic)
//   R   removing r1 then r2 releases the same atoms as r1 + r2 at once
//                                                                 (metamorphic)
//   S1  column(t) on a stack of four deposits with partial removals equals
//       remove_top(t, total) on a copy, bitwise (mass, atoms, pieces,
//       thickness); the stack is left bitwise unchanged (at now(): as it was;
//       later: as a copy advanced to t)                         (metamorphic)
//   N   negative thickness, time running backwards and class fractions not
//       summing to one are refused; over-removal empties the stack (negative)
//
// Usage: lsdtt-test-cosmo-storage-stratigraphy <crn_parameters.nc>
// -----------------------------------------------------------------------------

#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_cosmo_storage_detectability_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_stratigraphy_cpu.hpp"
#include "../../src/cpu/lsdtt_crn_parameters.hpp"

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

// 64-point Gauss-Legendre nodes and weights on [-1, 1] (Newton on P_n).
void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w)
{
    x.assign(n, 0.0); w.assign(n, 0.0);
    const double pi = std::acos(-1.0);
    for (int i = 0; i < (n + 1) / 2; ++i)
    {
        double z = std::cos(pi * (i + 0.75) / (n + 0.5)), pp = 0.0;
        for (int it = 0; it < 100; ++it)
        {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j)
            {
                const double p3 = p2; p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            const double dz = p1 / pp;
            z -= dz;
            if (std::fabs(dz) < 1e-16) break;
        }
        x[i] = -z; x[n - 1 - i] = z;
        w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
}

double slab_average_buried(const PathwayProduction& p, double c0, double z0, double z1, double t)
{
    static std::vector<double> x, w;
    if (x.empty()) gauss_legendre(64, x, w);
    double s = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i)
        s += w[i] * buried_conc(p, c0, 0.5 * (z0 + z1) + 0.5 * (z1 - z0) * x[i], t);
    return 0.5 * s;
}

std::array<PathwayProduction, kNuclides> site_production(const CrnNcData& nc,
                                                         const std::string& muon)
{
    ProductionChoice choice;
    choice.muon_scheme = muon;
    SiteSpec site;
    site.latitude_deg = -17.0; site.longitude_deg = -67.5; site.elevation_m = 4000.0;
    const SiteProduction sp = build_site_production(site, choice, nc);
    return {sp.of(Nuclide::Be10), sp.of(Nuclide::Al26), sp.of(Nuclide::C14)};
}

std::vector<std::array<double, kNuclides>> one_class_conc(const std::array<PathwayProduction, kNuclides>& P,
                                                          double eps)
{
    std::array<double, kNuclides> c{};
    for (int n = 0; n < kNuclides; ++n) c[n] = steady_state_conc(P[n], eps);
    return {c};
}

// ---- P: exact depth profile of a deposit buried in place ---------------------
void test_profile(const std::array<PathwayProduction, kNuclides>& P, const std::string& tag)
{
    const double eps = 0.1 * 0.265;   // 1 mm/yr at 2.65 g cm^-3, g cm^-2 yr^-1
    const auto c0 = one_class_conc(P, eps);
    for (double t : {10.0, 300.0, 5000.0})
    {
        StratigraphicStack s(P, 1);
        s.deposit(0.0, 360.0, {1.0}, c0);   // 2 m at 1.8 g cm^-3
        s.advance_to(t);
        for (double z : {0.0, 5.0, 45.0, 160.0, 359.0})
            for (int n = 0; n < kNuclides; ++n)
                check(close_rel(s.concentration_at_depth(z, 0, n),
                                buried_conc(P[n], c0[0][n], z, t), 1e-12),
                      "P " + tag + " " + kNames[n] + " z=" + num(z) + " t=" + num(t));
        // Partial removal of r: what remains at z was at z + r.
        const double r = 90.0;
        s.remove_top(t, r);
        for (double z : {0.0, 70.0, 260.0})
            for (int n = 0; n < kNuclides; ++n)
                check(close_rel(s.concentration_at_depth(z, 0, n),
                                buried_conc(P[n], c0[0][n], z + r, t), 1e-12),
                      "P(after removal) " + tag + " " + kNames[n] + " z=" + num(z));
    }
}

// ---- S: slab under overburden; thin-slab limit = Stage 0 point value ---------
void test_slab(const std::array<PathwayProduction, kNuclides>& P, const std::string& tag)
{
    const double eps = 0.01 * 0.265;
    const auto c0 = one_class_conc(P, eps);
    const std::vector<std::array<double, kNuclides>> c_over = {{1.0e5, 6.0e5, 2.0e5}};
    for (double z : {0.0, 45.0, 180.0, 900.0, 3600.0})        // 0 .. 20 m of fill
        for (double t : {100.0, 1000.0, 10000.0})
            for (double h : {90.0, 1.0e-6})
            {
                StratigraphicStack s(P, 1);
                s.deposit(0.0, h, {1.0}, c0);
                s.deposit(0.0, z, {1.0}, c_over);
                s.remove_top(t, z);
                const Released rel = s.remove_top(t, h);
                for (int n = 0; n < kNuclides; ++n)
                {
                    const double got = rel.concentration(0, n);
                    if (h > 1.0)
                        check(close_rel(got, slab_average_buried(P[n], c0[0][n], z, z + h, t), 1e-12),
                              "S slab " + tag + " " + kNames[n] + " z=" + num(z) + " t=" + num(t));
                    else   // slab of thickness h vs point: error <= h / (2 Gamma_min)
                        check(close_rel(got, buried_conc(P[n], c0[0][n], z, t),
                                        h / (2.0 * 160.0) + 1e-12),
                              "S point (Stage 0) " + tag + " " + kNames[n] + " z=" + num(z)
                              + " t=" + num(t));
                }
                check(rel.residence.size() == 1 && rel.residence[0].second == t,
                      "S residence time recorded");
            }
}

// ---- C, L, R: random sequences ------------------------------------------------
struct Event { double t; bool deposit; double thickness; };

std::vector<Event> random_events(unsigned seed)
{
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::vector<Event> ev;
    int t = 0;
    for (int k = 0; k < 60; ++k)
    {
        t += 1 + int(200 * u(rng));
        const bool dep = u(rng) < 0.55;
        ev.push_back({double(t), dep, (dep ? 360.0 : 500.0) * u(rng)});
    }
    return ev;
}

void test_sequences(const std::array<PathwayProduction, kNuclides>& P, const std::string& tag)
{
    const std::vector<double> frac = {0.3, 0.7};
    for (unsigned seed : {1u, 2u, 3u})
    {
        const auto ev = random_events(seed);
        StratigraphicStack lazy(P, 2), stepped(P, 2);
        double released_lazy[2][3] = {}, released_step[2][3] = {};
        for (std::size_t k = 0; k < ev.size(); ++k)
        {
            const Event& e = ev[k];
            const std::vector<std::array<double, kNuclides>> conc = {
                {2.0e4 * (k + 1), 1.4e5 * (k + 1), 9.0e4},
                {5.0e3 * (k + 1), 3.0e4, 1.0e5 / (k + 1)}};
            while (stepped.now() + 1.0 < e.t) stepped.advance_to(stepped.now() + 1.0);
            if (e.deposit)
            {
                lazy.deposit(e.t, e.thickness, frac, conc);
                stepped.deposit(e.t, e.thickness, frac, conc);
                continue;
            }
            lazy.advance_to(e.t);
            double before_m = lazy.total_thickness(), before_a[2][3];
            for (int c = 0; c < 2; ++c)
                for (int n = 0; n < 3; ++n) before_a[c][n] = lazy.atoms(c, n);
            const Released r = lazy.remove_top(e.t, e.thickness);
            const Released rs = stepped.remove_top(e.t, e.thickness);
            check(close_rel(before_m, r.thickness + lazy.total_thickness(), 1e-12),
                  "C mass " + tag + " seed " + num(seed));
            for (int c = 0; c < 2; ++c)
                for (int n = 0; n < 3; ++n)
                {
                    check(close_rel(before_a[c][n], r.atoms[c][n] + lazy.atoms(c, n), 1e-12),
                          "C atoms " + tag + " class " + num(c) + " " + kNames[n]);
                    released_lazy[c][n] += r.atoms[c][n];
                    released_step[c][n] += rs.atoms[c][n];
                }
            double m = 0.0;
            for (double x : r.mass) m += x;
            check(close_rel(m, r.thickness, 1e-12), "C class masses sum to removed thickness");
        }
        const double tend = ev.back().t + 777.0;
        lazy.advance_to(tend);
        while (stepped.now() + 1.0 <= tend) stepped.advance_to(stepped.now() + 1.0);
        stepped.advance_to(tend);
        for (int c = 0; c < 2; ++c)
            for (int n = 0; n < 3; ++n)
            {
                check(close_rel(released_lazy[c][n], released_step[c][n], 1e-10),
                      "L released " + tag + " " + kNames[n]);
                check(close_rel(lazy.atoms(c, n), stepped.atoms(c, n), 1e-10),
                      "L remaining " + tag + " " + kNames[n]);
                for (double z : {0.0, 100.0, 400.0})
                    if (z < lazy.total_thickness())
                        check(close_rel(lazy.concentration_at_depth(z, c, n),
                                        stepped.concentration_at_depth(z, c, n), 1e-10),
                              "L profile " + tag + " z=" + num(z));
            }
    }
}

void test_split_removal(const std::array<PathwayProduction, kNuclides>& P)
{
    const auto c0 = one_class_conc(P, 0.0265);
    StratigraphicStack a(P, 1), b(P, 1);
    for (double t : {0.0, 400.0, 900.0})
    {
        a.deposit(t, 120.0, {1.0}, c0);
        b.deposit(t, 120.0, {1.0}, c0);
    }
    const Released r1 = a.remove_top(2000.0, 70.0);
    const Released r2 = a.remove_top(2000.0, 150.0);
    const Released rb = b.remove_top(2000.0, 220.0);
    for (int n = 0; n < 3; ++n)
        check(close_rel(r1.atoms[0][n] + r2.atoms[0][n], rb.atoms[0][n], 1e-12),
              std::string("R split removal ") + kNames[n]);
    check(rb.residence.size() == 2, "R a removal through two deposits records two pieces");
}

// ---- S1: column() = remove_top(total) without removing -----------------------
bool same_released(const Released& a, const Released& b)
{
    if (a.thickness != b.thickness || a.mass != b.mass || a.atoms != b.atoms
        || a.residence != b.residence)
        return false;
    return true;
}

void test_column(const std::array<PathwayProduction, kNuclides>& P)
{
    const std::vector<double> frac = {0.4, 0.6};
    StratigraphicStack s(P, 2);
    s.deposit(0.0, 300.0, frac, {{2.0e4, 1.4e5, 1.1e5}, {1.0e4, 7.0e4, 5.0e4}});
    s.deposit(150.0, 210.0, frac, {{3.0e4, 2.0e5, 9.0e4}, {0.0, 0.0, 0.0}});
    s.remove_top(400.0, 95.0);
    s.deposit(700.0, 133.3, frac, {{1.5e4, 1.0e5, 1.2e5}, {2.0e3, 1.0e4, 3.0e4}});
    s.remove_top(900.0, 40.7);
    s.deposit(1100.0, 77.7, frac, {{5.0e4, 3.0e5, 1.0e5}, {1.0, 2.0, 3.0}});
    s.remove_top(1300.0, 12.5);
    check(s.deposits().size() == 4, "S1 four deposits with partial removals");

    // At now(): nothing advances, so the stack is bitwise as it was.
    {
        StratigraphicStack before = s, copy = s;
        const Released c = s.column(s.now());
        const Released r = copy.remove_top(copy.now(), copy.total_thickness());
        check(same_released(c, r), "S1 column(now) == remove_top(now, total), bitwise");
        check(same_column(s, before), "S1 column(now) leaves the stack bitwise unchanged");
        check(copy.deposits().empty(), "S1 remove_top(total) empties the copy");
    }
    // Later: column advances, like remove_top, and changes nothing else.
    {
        const double t = 2468.0;
        StratigraphicStack advanced = s, copy = s;
        advanced.advance_to(t);
        const Released c = s.column(t);
        const Released r = copy.remove_top(t, copy.total_thickness());
        check(same_released(c, r), "S1 column(t) == remove_top(t, total), bitwise");
        check(c.residence.size() == 4, "S1 one piece per deposit");
        check(same_column(s, advanced), "S1 column(t) leaves the stack = a copy advanced to t, bitwise");
        check(!same_column(s, copy), "S1 same_column tells a full stack from an empty one");
    }
}

void test_negative(const std::array<PathwayProduction, kNuclides>& P)
{
    const auto c0 = one_class_conc(P, 0.0265);
    StratigraphicStack s(P, 1);
    auto throws = [](auto f) { try { f(); } catch (const std::invalid_argument&) { return true; } return false; };
    check(throws([&] { s.deposit(0.0, -1.0, {1.0}, c0); }), "N negative deposit refused");
    check(throws([&] { s.deposit(0.0, 1.0, {0.6}, c0); }), "N fractions not summing to 1 refused");
    s.deposit(10.0, 50.0, {1.0}, c0);
    check(throws([&] { s.advance_to(5.0); }), "N time running backwards refused");
    check(throws([&] { s.remove_top(20.0, -3.0); }), "N negative removal refused");
    const Released r = s.remove_top(20.0, 1.0e6);
    check(r.thickness == 50.0 && s.total_thickness() == 0.0 && s.deposits().empty(),
          "N over-removal empties the stack and reports what was there");
    check(std::isnan(s.concentration_at_depth(1.0, 0, 0)), "N concentration below the stack is NaN");
}

}  // namespace

int main(int argc, char* argv[])
{
    if (argc < 2)
    {
        std::cerr << "Usage: lsdtt-test-cosmo-storage-stratigraphy <crn_parameters.nc>\n";
        return 2;
    }
    try
    {
        const CrnNcData nc = lsdtt_crn_parameters::load_nc_data(argv[1]);
        for (const std::string muon : {"BraucherBorchers", "Granger"})
        {
            const auto P = site_production(nc, muon);
            test_profile(P, muon);
            test_slab(P, muon);
            test_sequences(P, muon);
        }
        const auto P = site_production(nc, "BraucherBorchers");
        test_split_removal(P);
        test_column(P);
        test_negative(P);
    }
    catch (const std::exception& e)
    {
        std::cerr << "FAIL: unexpected exception: " << e.what() << "\n";
        return 1;
    }
    std::cout << g_checks << " checks, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}
