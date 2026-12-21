// test_cosmo_storage_attribution.cpp
//
// Attribution of an observed Be-10 / C-14 signal to process ensembles.
//   A1  detection limits: Be-10 limit, quadrature ratio limit, buffer
//   A2  closed-form fractions: members on a lattice, counts inside the ellipse
//       and the strips known by hand
//   A3  boundary: a member exactly on the ellipse / strip counts as inside
//   A4  posteriors: disjoint clouds (1 / 0), equal f with equal priors
//       (0.5 / 0.5), priors 3:1 (0.75 / 0.25)
//   A5  the ratio separates processes that Be-10 alone cannot (pair 1,
//       Be-10-only 0.5); with b carrying no information the pair and
//       Be-10-only readings are identical
//   A6  the ratio-only reading ignores a
//   A7  non-finite members excluded and counted; no-process flag
//   A8  detectable fraction
//   A9  observation grid
//   A10 Monte Carlo: Gaussian clouds against the bivariate / univariate normal
//       probabilities, within 4 binomial standard errors
//   A11 refusals
//
// SPDX-License-Identifier: AGPL-3.0-or-later

#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../../src/cpu/lsdtt_cosmo_storage_attribution_cpu.hpp"
#include "../../src/utils/lsdtt_random.hpp"

using namespace lsdtt::cosmo_storage;

namespace
{
int g_fail = 0, g_checks = 0;
const double kNaN = std::numeric_limits<double>::quiet_NaN();
const double kPi = 3.14159265358979323846;

void check(const std::string& name, bool ok, const std::string& detail = "")
{
    ++g_checks;
    std::cout << (ok ? "PASS  " : "FAIL  ") << name;
    if (!detail.empty()) std::cout << "  [" << detail << "]";
    std::cout << "\n";
    if (!ok) ++g_fail;
}

std::string num(double x)
{
    std::ostringstream o;
    o << std::setprecision(10) << x;
    return o.str();
}

template <class F>
bool throws(F f)
{
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}

ProcessEnsemble make(const std::string& name, double prior, std::vector<double> a, std::vector<double> b)
{
    ProcessEnsemble e;
    e.name = name;
    e.prior = prior;
    e.a = std::move(a);
    e.b = std::move(b);
    return e;
}

// Limits with L_a = 0.75 and L_b = sqrt(0.75^2 + 1^2) = 1.25, all exact in
// binary.
AttributionLimits exact_limits()
{
    AttributionLimits L;
    L.sigma_be10 = 0.75;
    L.sigma_c14 = 1.0;
    L.buffer = 0.0;
    return L;
}

// Lattice a = o_a + 0.25 i, b = o_b + 0.25 j, i = -4..4, j = -6..6 (117
// members). With L_a = 0.75 = 3 steps and L_b = 1.25 = 5 steps the ellipse
// holds the (i, j) with 25 i^2 + 9 j^2 <= 225:
//   i = 0: |j| <= 5 -> 11;  i = +-1: |j| <= 4 -> 2 x 9;
//   i = +-2: |j| <= 3 -> 2 x 7;  i = +-3: j = 0 -> 2 x 1;  total 45.
// Be-10 strip |i| <= 3: 7 x 13 = 91. Ratio strip |j| <= 5: 9 x 11 = 99.
ProcessEnsemble lattice(double o_a, double o_b)
{
    ProcessEnsemble e;
    e.name = "lattice";
    for (int i = -4; i <= 4; ++i)
        for (int j = -6; j <= 6; ++j)
        {
            e.a.push_back(o_a + 0.25 * i);
            e.b.push_back(o_b + 0.25 * j);
        }
    return e;
}

double normal_cdf(double z) { return 0.5 * std::erfc(-z / std::sqrt(2.0)); }

// Box-Muller pairs from the platform-independent splitmix64 stream.
struct Gauss
{
    lsdtt::random::splitmix64_stream rng;
    bool have = false;
    double spare = 0.0;
    explicit Gauss(std::uint64_t seed) : rng(seed) {}
    double operator()()
    {
        if (have) { have = false; return spare; }
        const double u1 = 1.0 - rng.uniform01();   // (0, 1]
        const double u2 = rng.uniform01();
        const double r = std::sqrt(-2.0 * std::log(u1));
        spare = r * std::sin(2.0 * kPi * u2);
        have = true;
        return r * std::cos(2.0 * kPi * u2);
    }
};

// ---- A1 ------------------------------------------------------------------------
void a1()
{
    AttributionLimits d;
    const double e_r = std::fabs(d.ratio_limit() - std::sqrt(0.0018));
    check("A1a default ratio limit = sqrt(0.03^2 + 0.03^2) = sqrt(0.0018)", e_r <= 1e-15,
          "ratio_limit " + num(d.ratio_limit()) + ", |diff| " + num(e_r) + ", tol 1e-15");
    check("A1b default Be-10 limit = 0.03", d.be10_limit() == 0.03, "be10_limit " + num(d.be10_limit()));
    AttributionLimits b;
    b.buffer = 0.01;
    const double e_b = std::fabs(b.ratio_limit() - (std::sqrt(0.0018) + 0.01));
    check("A1c buffer added to both limits", std::fabs(b.be10_limit() - 0.04) <= 1e-15 && e_b <= 1e-15,
          "be10 " + num(b.be10_limit()) + ", ratio " + num(b.ratio_limit()) + ", tol 1e-15");
    AttributionLimits x = exact_limits();
    check("A1d exact limits L_a = 0.75, L_b = 1.25", x.be10_limit() == 0.75 && x.ratio_limit() == 1.25,
          num(x.be10_limit()) + ", " + num(x.ratio_limit()));
}

// ---- A2 ------------------------------------------------------------------------
void a2()
{
    const AttributionLimits L = exact_limits();
    // Independent integer count of the same ellipse.
    int n_int = 0;
    for (int i = -4; i <= 4; ++i)
        for (int j = -6; j <= 6; ++j)
            if (25 * i * i + 9 * j * j <= 225) ++n_int;
    check("A2a hand count 45 equals integer count", n_int == 45, "integer count " + std::to_string(n_int));

    for (const auto& o : {std::pair<double, double>{0.0, 0.0}, std::pair<double, double>{1.0, -2.0}})
    {
        const std::vector<ProcessEnsemble> ens{lattice(o.first, o.second)};
        const std::string at = " at o = (" + num(o.first) + ", " + num(o.second) + ")";
        const auto rp = cosmo_storage_attribute(o.first, o.second, ens, L, AttributionReading::pair);
        const auto rb = cosmo_storage_attribute(o.first, o.second, ens, L, AttributionReading::be10_only);
        const auto rr = cosmo_storage_attribute(o.first, o.second, ens, L, AttributionReading::ratio_only);
        const auto& pp = rp.processes[0];
        const auto& pb = rb.processes[0];
        const auto& pr = rr.processes[0];
        check("A2b pair: 45 of 117, f = 45/117" + at,
              pp.n_members == 117 && pp.n_within == 45 && pp.f == 45.0 / 117.0,
              "n_within " + std::to_string(pp.n_within) + ", f " + num(pp.f));
        check("A2c Be-10-only: 91 of 117" + at, pb.n_within == 91 && pb.f == 91.0 / 117.0,
              "n_within " + std::to_string(pb.n_within) + ", f " + num(pb.f));
        check("A2d ratio-only: 99 of 117" + at, pr.n_within == 99 && pr.f == 99.0 / 117.0,
              "n_within " + std::to_string(pr.n_within) + ", f " + num(pr.f));
        check("A2e one process: posterior 1, prior reported" + at,
              pp.posterior == 1.0 && pp.prior == 1.0 && pp.prior_normalised == 1.0 && !rp.no_process_produces,
              "posterior " + num(pp.posterior));
    }
}

// ---- A3 ------------------------------------------------------------------------
void a3()
{
    const AttributionLimits L = exact_limits();
    const auto P = AttributionReading::pair;
    const auto B = AttributionReading::be10_only;
    const auto R = AttributionReading::ratio_only;
    check("A3a (L_a, 0) on the ellipse: inside", cosmo_storage_member_within(0.75, 0.0, 0.0, 0.0, 0.75, 1.25, P));
    check("A3b (0, -L_b) on the ellipse: inside", cosmo_storage_member_within(0.0, -1.25, 0.0, 0.0, 0.75, 1.25, P));
    check("A3c (L_a (1 + 1e-9), 0): outside",
          !cosmo_storage_member_within(0.75 * (1.0 + 1e-9), 0.0, 0.0, 0.0, 0.75, 1.25, P));
    check("A3d (0, L_b (1 + 1e-9)): outside",
          !cosmo_storage_member_within(0.0, 1.25 * (1.0 + 1e-9), 0.0, 0.0, 0.75, 1.25, P));
    check("A3e Be-10-only |a - o_a| = L_a inside, L_a (1 + 1e-9) outside",
          cosmo_storage_member_within(-0.75, 9.0, 0.0, 0.0, 0.75, 1.25, B) &&
              !cosmo_storage_member_within(-0.75 * (1.0 + 1e-9), 9.0, 0.0, 0.0, 0.75, 1.25, B));
    check("A3f ratio-only |b - o_b| = L_b inside, L_b (1 + 1e-9) outside",
          cosmo_storage_member_within(9.0, 1.25, 0.0, 0.0, 0.75, 1.25, R) &&
              !cosmo_storage_member_within(9.0, 1.25 * (1.0 + 1e-9), 0.0, 0.0, 0.75, 1.25, R));
    // Through the attribution call, with an ensemble of boundary members.
    const std::vector<ProcessEnsemble> ens{
        make("edge", 1.0, {0.75, -0.75, 0.0, 0.0, 0.75 * (1.0 + 1e-9)}, {0.0, 0.0, 1.25, -1.25, 0.0})};
    const auto r = cosmo_storage_attribute(0.0, 0.0, ens, L, P);
    check("A3g four boundary members in, one at 1 + 1e-9 out", r.processes[0].n_within == 4,
          "n_within " + std::to_string(r.processes[0].n_within));
}

// ---- A4 ------------------------------------------------------------------------
void a4()
{
    AttributionLimits L;   // defaults: 0.03, 0.0424
    // Disjoint clouds: A within 0.01 of (0, 0), B within 0.01 of (0.5, 0.5).
    std::vector<double> ca, cb, da, db;
    for (int k = -2; k <= 2; ++k)
    {
        ca.push_back(0.005 * k);
        cb.push_back(-0.005 * k);
        da.push_back(0.5 + 0.005 * k);
        db.push_back(0.5 - 0.005 * k);
    }
    const std::vector<ProcessEnsemble> ens{make("A", 1.0, ca, cb), make("B", 1.0, da, db)};
    const auto r0 = cosmo_storage_attribute(0.0, 0.0, ens, L, AttributionReading::pair);
    check("A4a disjoint, o at A: posterior A = 1, B = 0",
          r0.processes[0].posterior == 1.0 && r0.processes[1].posterior == 0.0 && r0.processes[0].f == 1.0 &&
              r0.processes[1].f == 0.0,
          "P(A) " + num(r0.processes[0].posterior) + ", P(B) " + num(r0.processes[1].posterior));
    const auto r1 = cosmo_storage_attribute(0.5, 0.5, ens, L, AttributionReading::pair);
    check("A4b disjoint, o at B: posterior A = 0, B = 1",
          r1.processes[0].posterior == 0.0 && r1.processes[1].posterior == 1.0,
          "P(A) " + num(r1.processes[0].posterior) + ", P(B) " + num(r1.processes[1].posterior));

    // Equal f = 0.5: two members in, two out, in both processes.
    const std::vector<double> ea{0.0, 0.01, 1.0, -1.0}, eb{0.0, 0.0, 0.0, 0.0};
    std::vector<ProcessEnsemble> eq{make("P", 1.0, ea, eb), make("Q", 1.0, ea, eb)};
    const auto re = cosmo_storage_attribute(0.0, 0.0, eq, L, AttributionReading::pair);
    check("A4c equal f = 0.5, equal priors: posteriors 0.5 / 0.5",
          re.processes[0].f == 0.5 && re.processes[0].posterior == 0.5 && re.processes[1].posterior == 0.5,
          "f " + num(re.processes[0].f) + ", P " + num(re.processes[0].posterior) + " / " +
              num(re.processes[1].posterior));
    eq[0].prior = 3.0;
    const auto rq = cosmo_storage_attribute(0.0, 0.0, eq, L, AttributionReading::pair);
    check("A4d priors 3:1, equal f: posteriors 0.75 / 0.25 exactly, priors reported",
          rq.processes[0].posterior == 0.75 && rq.processes[1].posterior == 0.25 && rq.processes[0].prior == 3.0 &&
              rq.processes[1].prior == 1.0 && rq.processes[0].prior_normalised == 0.75 &&
              rq.processes[1].prior_normalised == 0.25,
          "P " + num(rq.processes[0].posterior) + " / " + num(rq.processes[1].posterior));
}

// ---- A5 ------------------------------------------------------------------------
void a5()
{
    AttributionLimits L;
    // Same Be-10 bias in both processes; the ratio differs by 0.3 (storage)
    // vs 0 (step change).
    std::vector<double> a, b_store, b_step;
    for (int k = -10; k <= 10; ++k)
    {
        a.push_back(0.002 * k);
        b_store.push_back(0.3);
        b_step.push_back(0.0);
    }
    const std::vector<ProcessEnsemble> ens{make("storage", 1.0, a, b_store), make("step_change", 1.0, a, b_step)};
    const auto rp = cosmo_storage_attribute(0.0, 0.3, ens, L, AttributionReading::pair);
    const auto rb = cosmo_storage_attribute(0.0, 0.3, ens, L, AttributionReading::be10_only);
    check("A5a ratio separates: pair posterior(storage) = 1",
          rp.processes[0].posterior == 1.0 && rp.processes[1].posterior == 0.0,
          "P(storage) " + num(rp.processes[0].posterior));
    check("A5b Be-10 alone cannot: Be-10-only posterior(storage) = 0.5",
          rb.processes[0].posterior == 0.5 && rb.processes[1].posterior == 0.5,
          "P(storage) " + num(rb.processes[0].posterior));

    // b carries no information: every member and the observation share b.
    Gauss g(20261209);
    std::vector<double> a1, a2, bc1, bc2;
    for (int k = 0; k < 400; ++k)
    {
        a1.push_back(0.04 * g());
        a2.push_back(0.03 + 0.05 * g());
        bc1.push_back(0.2);
        bc2.push_back(0.2);
    }
    const std::vector<ProcessEnsemble> same{make("p1", 2.0, a1, bc1), make("p2", 1.0, a2, bc2)};
    int n_obs = 0, n_same = 0;
    for (int i = 0; i <= 40; ++i)
    {
        const double oa = -0.1 + 0.005 * i;
        const auto qp = cosmo_storage_attribute(oa, 0.2, same, L, AttributionReading::pair);
        const auto qb = cosmo_storage_attribute(oa, 0.2, same, L, AttributionReading::be10_only);
        ++n_obs;
        bool eq = qp.no_process_produces == qb.no_process_produces;
        for (std::size_t p = 0; p < 2; ++p)
        {
            eq = eq && qp.processes[p].n_within == qb.processes[p].n_within;
            const double x = qp.processes[p].posterior, y = qb.processes[p].posterior;
            eq = eq && ((std::isnan(x) && std::isnan(y)) || x == y);
        }
        if (eq) ++n_same;
    }
    check("A5c b uninformative: pair == Be-10-only posterior bitwise at every observation", n_same == n_obs,
          std::to_string(n_same) + " of " + std::to_string(n_obs) + " observations identical");
}

// ---- A6 ------------------------------------------------------------------------
void a6()
{
    AttributionLimits L;
    Gauss g(7);
    std::vector<double> a, b, a_shift;
    for (int k = 0; k < 500; ++k)
    {
        a.push_back(0.05 * g());
        b.push_back(0.05 * g());
        a_shift.push_back(5.0 + 3.0 * g());
    }
    const std::vector<ProcessEnsemble> e1{make("x", 1.0, a, b)}, e2{make("x", 1.0, a_shift, b)};
    int n_same = 0, n_obs = 0;
    for (int j = 0; j <= 20; ++j)
    {
        const double ob = -0.1 + 0.01 * j;
        const auto r1 = cosmo_storage_attribute(0.0, ob, e1, L, AttributionReading::ratio_only);
        const auto r2 = cosmo_storage_attribute(kNaN, ob, e2, L, AttributionReading::ratio_only);
        ++n_obs;
        if (r1.processes[0].n_within == r2.processes[0].n_within) ++n_same;
    }
    check("A6 ratio-only ignores a (members' a shifted and rescaled, o_a = NaN)", n_same == n_obs,
          std::to_string(n_same) + " of " + std::to_string(n_obs) + " observations identical");
}

// ---- A7 ------------------------------------------------------------------------
void a7()
{
    AttributionLimits L;
    const double inf = std::numeric_limits<double>::infinity();
    const std::vector<ProcessEnsemble> ens{
        make("with_nan", 1.0, {0.0, 0.0, 0.0, kNaN, 0.0, 1.0, inf}, {0.0, 0.0, kNaN, 0.0, 0.0, 1.0, 0.0})};
    for (auto rd : {AttributionReading::pair, AttributionReading::be10_only, AttributionReading::ratio_only})
    {
        const auto r = cosmo_storage_attribute(0.0, 0.0, ens, L, rd);
        const auto& p = r.processes[0];
        check(std::string("A7a non-finite members excluded and counted (") + attribution_reading_name(rd) + ")",
              p.n_excluded == 3 && p.n_members == 4 && p.n_within == 3 && p.f == 0.75,
              "excluded " + std::to_string(p.n_excluded) + ", members " + std::to_string(p.n_members) +
                  ", within " + std::to_string(p.n_within) + ", f " + num(p.f));
    }
    const std::vector<ProcessEnsemble> two{make("A", 1.0, {0.0}, {0.0}), make("B", 1.0, {0.1}, {0.1})};
    const auto r = cosmo_storage_attribute(1.0, 1.0, two, L, AttributionReading::pair);
    check("A7b no process produces o: flag set, posteriors NaN",
          r.no_process_produces && std::isnan(r.processes[0].posterior) && std::isnan(r.processes[1].posterior) &&
              r.processes[0].f == 0.0 && r.processes[1].f == 0.0);
    // Only a zero-prior process reaches o: sum pi f = 0.
    const std::vector<ProcessEnsemble> z{make("A", 0.0, {1.0}, {1.0}), make("B", 1.0, {0.0}, {0.0})};
    const auto rz = cosmo_storage_attribute(1.0, 1.0, z, L, AttributionReading::pair);
    check("A7c only a zero-prior process reaches o: flag set, its f = 1 reported",
          rz.no_process_produces && rz.processes[0].f == 1.0 && std::isnan(rz.processes[0].posterior));
}

// ---- A8 ------------------------------------------------------------------------
void a8()
{
    const AttributionLimits L = exact_limits();
    const ProcessEnsemble e = lattice(0.0, 0.0);
    const auto dp = cosmo_storage_detectable_fraction(e, L, AttributionReading::pair);
    const auto db = cosmo_storage_detectable_fraction(e, L, AttributionReading::be10_only);
    const auto dr = cosmo_storage_detectable_fraction(e, L, AttributionReading::ratio_only);
    check("A8a lattice detectable: pair 72, Be-10-only 26, ratio-only 18 of 117",
          dp.n_detectable == 72 && db.n_detectable == 26 && dr.n_detectable == 18 && dp.n_members == 117 &&
              dp.fraction == 72.0 / 117.0,
          std::to_string(dp.n_detectable) + ", " + std::to_string(db.n_detectable) + ", " +
              std::to_string(dr.n_detectable));
    ProcessEnsemble n = lattice(0.0, 0.0);
    n.a.push_back(kNaN);
    n.b.push_back(0.0);
    const auto dn = cosmo_storage_detectable_fraction(n, L, AttributionReading::pair);
    check("A8b detectable: NaN member excluded and counted",
          dn.n_excluded == 1 && dn.n_members == 117 && dn.n_detectable == 72);
}

// ---- A9 ------------------------------------------------------------------------
void a9()
{
    const AttributionLimits L = exact_limits();
    const std::vector<ProcessEnsemble> ens{lattice(0.0, 0.0), make("other", 2.0, {0.5, 1.0}, {0.0, 0.5})};
    AttributionGrid g;
    g.a_min = -1.0;
    g.a_max = 1.0;
    g.n_a = 3;
    g.b_min = 0.0;
    g.b_max = 0.5;
    g.n_b = 2;
    const auto rows = cosmo_storage_attribute_grid(g, ens, L, AttributionReading::pair);
    bool order = rows.size() == 6;
    bool same = order;
    for (std::size_t k = 0; order && k < rows.size(); ++k)
    {
        const int ia = static_cast<int>(k % 3), ib = static_cast<int>(k / 3);
        const double oa = -1.0 + ia * 1.0, ob = 0.5 * ib;
        order = order && rows[k].i_a == ia && rows[k].i_b == ib && rows[k].result.o_a == oa && rows[k].result.o_b == ob;
        const auto d = cosmo_storage_attribute(oa, ob, ens, L, AttributionReading::pair);
        for (std::size_t p = 0; p < 2; ++p)
            same = same && d.processes[p].n_within == rows[k].result.processes[p].n_within &&
                   d.processes[p].posterior == rows[k].result.processes[p].posterior;
    }
    check("A9a grid: 6 rows, i_a fastest, node coordinates", order);
    check("A9b grid rows equal direct attribution at each node", same);
    AttributionGrid one = g;
    one.n_a = 1;
    one.n_b = 1;
    const auto r1 = cosmo_storage_attribute_grid(one, ens, L, AttributionReading::pair);
    check("A9c n = 1: single node at (a_min, b_min)",
          r1.size() == 1 && r1[0].result.o_a == -1.0 && r1[0].result.o_b == 0.0);
}

// ---- A10 -----------------------------------------------------------------------
void a10()
{
    AttributionLimits L;   // defaults
    const double La = L.be10_limit(), Lb = L.ratio_limit();
    const std::size_t n = 100000;
    const double o_a = 0.1, o_b = -0.05;
    // Cloud 1: centred on o, s.d. c L_a and c L_b. In standardised units the
    // ellipse is the disc of radius 1/c, so
    //   P(pair) = 1 - exp(-1 / (2 c^2)),  P(Be-10-only) = erf(1 / (c sqrt 2)).
    // Cloud 2: s.d. s on both axes, means o + (m_a, m_b); for a strip
    //   P(|X - o| <= L) = Phi((L - m) / s) - Phi((-L - m) / s).
    const double c = 0.8;
    const double s = 0.04, m_a = 0.03, m_b = -0.02;
    Gauss g(424242);
    std::vector<double> a1(n), b1(n), a2(n), b2(n);
    for (std::size_t k = 0; k < n; ++k)
    {
        a1[k] = o_a + c * La * g();
        b1[k] = o_b + c * Lb * g();
    }
    for (std::size_t k = 0; k < n; ++k)
    {
        a2[k] = o_a + m_a + s * g();
        b2[k] = o_b + m_b + s * g();
    }
    const std::vector<ProcessEnsemble> ens{make("cloud1", 1.0, a1, b1), make("cloud2", 1.0, a2, b2)};

    auto test = [&](const std::string& name, AttributionReading rd, std::size_t p, double expected) {
        const auto r = cosmo_storage_attribute(o_a, o_b, ens, L, rd);
        const double f = r.processes[p].f;
        const double se = std::sqrt(expected * (1.0 - expected) / static_cast<double>(n));
        check(name, std::fabs(f - expected) <= 4.0 * se,
              "f " + num(f) + ", expected " + num(expected) + ", |diff| " + num(std::fabs(f - expected)) +
                  ", tol 4 SE = " + num(4.0 * se));
        return f;
    };
    const double e1p = 1.0 - std::exp(-1.0 / (2.0 * c * c));
    const double e1b = std::erf(1.0 / (c * std::sqrt(2.0)));
    const double e2b = normal_cdf((La - m_a) / s) - normal_cdf((-La - m_a) / s);
    const double e2r = normal_cdf((Lb - m_b) / s) - normal_cdf((-Lb - m_b) / s);
    test("A10a cloud 1, pair: f = 1 - exp(-1/(2c^2))", AttributionReading::pair, 0, e1p);
    test("A10b cloud 1, Be-10-only: f = erf(1/(c sqrt 2))", AttributionReading::be10_only, 0, e1b);
    const double f2b = test("A10c cloud 2, Be-10-only: f = Phi((L-m)/s) - Phi((-L-m)/s)",
                            AttributionReading::be10_only, 1, e2b);
    test("A10d cloud 2, ratio-only: f = Phi((L-m)/s) - Phi((-L-m)/s)", AttributionReading::ratio_only, 1, e2r);

    // Posterior in the Be-10-only reading against the one from the exact f,
    // with a delta-method SE from the two independent binomial SEs.
    const auto r = cosmo_storage_attribute(o_a, o_b, ens, L, AttributionReading::be10_only);
    const double f1 = r.processes[0].f;
    const double P_exp = e1b / (e1b + e2b);
    const double se1 = std::sqrt(e1b * (1.0 - e1b) / n), se2 = std::sqrt(e2b * (1.0 - e2b) / n);
    const double den = (e1b + e2b) * (e1b + e2b);
    const double seP = std::sqrt(std::pow(e2b / den * se1, 2) + std::pow(e1b / den * se2, 2));
    check("A10e posterior(cloud 1), Be-10-only, against exact f", std::fabs(r.processes[0].posterior - P_exp) <= 4.0 * seP,
          "P " + num(r.processes[0].posterior) + " (f1 " + num(f1) + ", f2 " + num(f2b) + "), expected " +
              num(P_exp) + ", tol 4 SE = " + num(4.0 * seP));
}

// ---- A11 -----------------------------------------------------------------------
void a11()
{
    AttributionLimits L;
    const auto P = AttributionReading::pair;
    const std::vector<ProcessEnsemble> ok{make("A", 1.0, {0.0}, {0.0})};
    check("A11a no ensembles refused", throws([&] { (void)cosmo_storage_attribute(0, 0, {}, L, P); }));
    check("A11b empty ensemble refused",
          throws([&] { (void)cosmo_storage_attribute(0, 0, {make("A", 1.0, {}, {})}, L, P); }));
    check("A11c negative prior refused",
          throws([&] { (void)cosmo_storage_attribute(0, 0, {make("A", -1.0, {0.0}, {0.0})}, L, P); }));
    check("A11d NaN prior refused",
          throws([&] { (void)cosmo_storage_attribute(0, 0, {make("A", kNaN, {0.0}, {0.0})}, L, P); }));
    check("A11e all priors zero refused", throws([&] {
              (void)cosmo_storage_attribute(0, 0, {make("A", 0.0, {0.0}, {0.0}), make("B", 0.0, {0.0}, {0.0})}, L, P);
          }));
    check("A11f a/b size mismatch refused",
          throws([&] { (void)cosmo_storage_attribute(0, 0, {make("A", 1.0, {0.0, 1.0}, {0.0})}, L, P); }));
    check("A11g ensemble with no finite member refused",
          throws([&] { (void)cosmo_storage_attribute(0, 0, {make("A", 1.0, {kNaN}, {0.0})}, L, P); }));
    AttributionGrid g0;
    g0.n_a = 0;
    AttributionGrid g1;
    g1.n_b = 0;
    check("A11h grid n_a < 1 / n_b < 1 refused",
          throws([&] { (void)cosmo_storage_attribute_grid(g0, ok, L, P); }) &&
              throws([&] { (void)cosmo_storage_attribute_grid(g1, ok, L, P); }));
    AttributionGrid g2;
    g2.a_max = g2.a_min - 1.0;
    check("A11i grid max below min refused", throws([&] { (void)cosmo_storage_attribute_grid(g2, ok, L, P); }));
    AttributionLimits n1;
    n1.sigma_be10 = -0.01;
    AttributionLimits n2;
    n2.sigma_c14 = -0.01;
    AttributionLimits n3;
    n3.buffer = -0.01;
    check("A11j negative sigma_be10 / sigma_c14 / buffer refused",
          throws([&] { (void)cosmo_storage_attribute(0, 0, ok, n1, P); }) &&
              throws([&] { (void)cosmo_storage_attribute(0, 0, ok, n2, P); }) &&
              throws([&] { (void)cosmo_storage_attribute(0, 0, ok, n3, P); }));
    AttributionLimits zero;
    zero.sigma_be10 = 0.0;
    zero.sigma_c14 = 0.0;
    check("A11k zero limits refused", throws([&] { (void)cosmo_storage_attribute(0, 0, ok, zero, P); }));
    check("A11l NaN observation in a used coordinate refused",
          throws([&] { (void)cosmo_storage_attribute(kNaN, 0, ok, L, P); }) &&
              throws([&] { (void)cosmo_storage_attribute(0, kNaN, ok, L, AttributionReading::ratio_only); }));
    check("A11m detectable fraction: empty ensemble refused",
          throws([&] { (void)cosmo_storage_detectable_fraction(make("A", 1.0, {}, {}), L, P); }));
}
} // namespace

int main()
{
    const auto t0 = std::chrono::steady_clock::now();
    a1(); a2(); a3(); a4(); a5(); a6(); a7(); a8(); a9(); a10(); a11();
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << g_checks << " checks, " << g_fail << " failures, " << num(secs) << " s\n";
    return g_fail == 0 ? 0 : 1;
}
