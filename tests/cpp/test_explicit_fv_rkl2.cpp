// test_explicit_fv_rkl2.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// The explicit finite-volume hillslope solver: its fast kernel against the shared
// stencil, and its RKL2 integrator against exact solutions, forward
// Euler and Newton.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "lsdtt_hillslope_explicit_fv_cpu.hpp"
#include "lsdtt_hillslope_newton_cpu.hpp"
#include "lsdtt_hillslope_operator_cpu.hpp"
#include "lsdtt_lem_cpu.hpp"
#include "lsdtt_raster_cpu.hpp"

using namespace lsdtt;

namespace
{
int g_checks = 0, g_failures = 0;
void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok) ++g_failures;
    std::cout << (ok ? "  ok    " : "  FAIL  ") << what << "\n";
}
std::string num(double v) { std::ostringstream s; s << v; return s.str(); }

using field = std::vector<double>;
using bytes = std::vector<std::uint8_t>;
using options = lsdtt_hillslope_explicit_fv_options;

lsdtt_raster_cpu raster(int nr, int nc, double h, const field& z, bytes mask = {})
{
    lsdtt_raster_meta m;
    m.n_rows = nr; m.n_cols = nc; m.cell_size = h; m.no_data_value = -9999.0;
    if (mask.empty()) mask.assign(z.size(), 1u);
    return lsdtt_raster_cpu(std::vector<float>(z.begin(), z.end()), std::move(mask), m);
}
double linf(const field& a, const field& b)
{
    // A NaN must never look like agreement.
    double m = a.size() == b.size() ? 0.0 : std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < a.size() && i < b.size(); ++i)
    {
        const double d = std::fabs(a[i] - b[i]);
        if (!(d <= m)) m = std::isnan(d) ? std::numeric_limits<double>::infinity() : d;
    }
    return m;
}
bool same_bits(const field& a, const field& b)
{ return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * 8) == 0; }
field run(const lsdtt_raster_cpu& z, const bytes& ch, double T, const options& o,
          lsdtt_hillslope_explicit_fv_result* out = nullptr)
{
    lsdtt_hillslope_explicit_fv_workspace ws;
    auto r = compute_hillslope_explicit_fv_transport(z, ch, T, o, &ws);
    if (out) *out = std::move(r);
    return ws.elevation;
}
options base(const std::string& bc, double r_match = 0.995)
{
    options o;
    o.D = 0.01; o.Sc = 0.8; o.r_match = r_match;
    o.boundary_conditions = bc;
    o.n_threads = 1;
    return o;
}
// tol 0: no error control, so that the stage limit and cfl_safety set the superstep.
options rkl2(options o, int stages = 25, double tol = 0.0)
{
    o.integrator = explicit_fv_integrator::rkl2;
    o.rkl2_max_stages = stages;
    o.rkl2_error_tol = tol;
    return o;
}
template <class F> bool refuses(F f)
{
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}

// Forward Euler written out cell by cell on the shared stencil. The kernel must
// reproduce it to rounding, whichever path a face takes.
double ref_mobility(double r, double m)
{
    if (r <= m) return 1.0 / (1.0 - r * r);
    const double d = 1.0 - m * m;
    return 1.0 / d + 2.0 * m / (d * d) * (r - m);
}
double ref_tangent(double r, double m)
{
    if (r <= m) { const double d = 1.0 - r * r; return (1.0 + r * r) / (d * d); }
    const double d = 1.0 - m * m;
    return ref_mobility(r, m) + r * (2.0 * m / (d * d));
}
field reference(const lsdtt_raster_cpu& dem, const bytes& ch, double T, const options& o, long max_steps)
{
    const int nr = dem.get_meta().n_rows, nc = dem.get_meta().n_cols;
    const double h = dem.get_meta().cell_size;
    const bytes& mask = dem.get_mask();
    const auto dom = lsdtt_hillslope_domain::make(nr, nc, o.boundary_conditions, mask);
    field z(dem.get_data().begin(), dem.get_data().end());
    auto fixed = [&](int r, int c)
    {
        const std::size_t i = dom.index(r, c);
        return !mask[i] || (!ch.empty() && ch[i]) || dom.is_dirichlet_edge(r, c);
    };
    double remaining = T;
    for (long k = 0; k < max_steps && remaining > 0.0; ++k)
    {
        const lsdtt_hillslope_stencil<double> st(dom, z.data(), h);
        field qe(z.size(), 0.0), qs(z.size(), 0.0);
        double tangent = 1.0;
        for (int r = 0; r < nr; ++r)
            for (int c = 0; c < nc; ++c)
                for (int d = 0; d < 2; ++d)
                {
                    const bool inside = d ? (r + 1 < nr || (dom.bc_n == 'p' && dom.bc_s == 'p'))
                                          : (c + 1 < nc || (dom.bc_e == 'p' && dom.bc_w == 'p'));
                    if (!inside || !mask[dom.index(r, c)]) continue;
                    int r2 = 0, c2 = 0;
                    dom.neighbour(r, c, d, 1 - d, r2, c2);
                    if ((r2 == r && c2 == c) || (fixed(r, c) && fixed(r2, c2))) continue;
                    const double sn = (st.at(r2, c2) - st.at(r, c)) / h;
                    const double stg = d ? 0.5 * (st.slope_x(r, c) + st.slope_x(r2, c2))
                                         : 0.5 * (st.slope_y(r, c) + st.slope_y(r2, c2));
                    const double ratio = std::sqrt(sn * sn + stg * stg) / o.Sc;
                    (d ? qs : qe)[dom.index(r, c)] = -o.D * ref_mobility(ratio, o.r_match) * sn;
                    tangent = std::max(tangent, ref_tangent(ratio, o.r_match));
                }
        const double dt = std::min(remaining, o.cfl_safety * h * h / (4.0 * o.D * tangent));
        field n = z;
        for (int r = 0; r < nr; ++r)
            for (int c = 0; c < nc; ++c)
            {
                const std::size_t i = dom.index(r, c);
                const double rate = o.source_rate.empty() || !mask[i] ? 0.0 : o.source_rate[i];
                if (fixed(r, c)) { n[i] = z[i] + dt * rate; continue; }
                const double qw = c > 0 ? qe[i - 1]
                    : (dom.bc_e == 'p' && dom.bc_w == 'p' ? qe[dom.index(r, nc - 1)] : 0.0);
                const double qn = r > 0 ? qs[dom.index(r - 1, c)]
                    : (dom.bc_n == 'p' && dom.bc_s == 'p' ? qs[dom.index(nr - 1, c)] : 0.0);
                n[i] = z[i] + dt * (o.U + rate + (qw - qe[i] + qn - qs[i]) / h);
            }
        z.swap(n);
        remaining = dt >= remaining ? 0.0 : remaining - dt;
    }
    return z;
}

// A hill between two lowering channels, periodic north-south (as in the source
// coupling test): discrete steady shape with the flux law exact at every face.
constexpr int NR = 5, NC = 41;
constexpr double DX = 2.0;
std::size_t at(int r, int c) { return static_cast<std::size_t>(r) * NC + c; }
bytes channels()
{
    bytes m(NR * NC, 0u);
    for (int r = 0; r < NR; ++r) m[at(r, 0)] = m[at(r, NC - 1)] = 1u;
    return m;
}
field hill(double E, double scale = 1.0)
{
    field z(NR * NC, 0.0);
    for (int c = 1; c <= NC / 2; ++c)
    {
        const double Q = E * ((NC - 1) / 2 * DX - (c - 0.5) * DX) / (0.01 * 0.8);
        const double rise = DX * 0.8 * (std::sqrt(1.0 + 4.0 * Q * Q) - 1.0) / (2.0 * Q);
        for (int r = 0; r < NR; ++r) z[at(r, c)] = z[at(r, NC - 1 - c)] = z[at(r, c - 1)] + rise * scale;
    }
    return z;
}
} // namespace

int main()
{
    std::cout << "-- K1: the kernel is the shared stencil, to rounding --\n";
    {
        std::mt19937 g(7);
        const char* bcs[] = {"oooo", "nnnn", "popo", "opop", "pppp", "nono", "bbbb", "onno"};
        double worst = 0.0;
        int differ = 0, with_mask = 0, with_rate = 0, above = 0;
        for (int t = 0; t < 400; ++t)
        {
            const int nr = 1 + static_cast<int>(g() % 17), nc = 1 + static_cast<int>(g() % 19);
            const double h = (1 + g() % 40) * 0.37, amp = h * (0.1 + (g() % 100) / 40.0);
            field z(static_cast<std::size_t>(nr) * nc);
            for (double& v : z) v = (g() % 10000) * 1e-4 * amp;
            bytes mask(z.size(), 1u), ch;
            if (t % 3 == 1) for (auto& b : mask) if (g() % 7 == 0) b = 0;
            if (t % 2) { ch.resize(z.size()); for (auto& b : ch) b = g() % 6 == 0; }
            options o = base(bcs[g() % 8], t % 4 == 0 ? 0.99 : 0.85);
            o.U = t % 5 ? 3e-4 : 0.0;
            o.n_threads = 1 + t % 4;
            o.max_substeps = 30;
            if (t % 7 == 3)
            {
                o.source_rate.resize(z.size());
                for (std::size_t i = 0; i < z.size(); ++i)
                    o.source_rate[i] = mask[i] ? (static_cast<int>(g() % 200) - 100) * 1e-5
                                               : std::numeric_limits<double>::quiet_NaN();
            }
            for (std::size_t i = 0; i < z.size(); ++i) if (!mask[i]) z[i] = -9999.0;
            const lsdtt_raster_cpu dem = raster(nr, nc, h, z, mask);
            const double T = h * h / 0.04 * (0.3 + g() % 20);
            lsdtt_hillslope_explicit_fv_result r;
            const field a = run(dem, ch, T, o, &r);
            field b = reference(dem, ch, T, o, 30), c = a;
            for (std::size_t i = 0; i < b.size(); ++i) if (!mask[i]) b[i] = c[i] = 0.0;
            worst = std::max(worst, linf(c, b));
            if (!(linf(c, b) < 1e-11)) ++differ;
            with_mask += t % 3 == 1; with_rate += t % 7 == 3; above += r.initial_max_slope_ratio > o.r_match;
        }
        check(differ == 0, "400 random grids (" + num(with_mask) + " masked, " + num(with_rate)
              + " with a source rate, " + num(above) + " above r_match): " + num(differ) + " differ, largest difference " + num(worst) + " m");
        check(above > 40 && above < 360, "both branches of the flux law were exercised");
    }

    std::cout << "-- R1: decay of a gentle wave, against its exact rate --\n";
    {
        const int n = 40;
        const double h = 10.0, k = 2.0 * std::acos(-1.0) / (n * h);
        field z(static_cast<std::size_t>(n) * n);
        for (int r = 0; r < n; ++r) for (int c = 0; c < n; ++c)
            z[static_cast<std::size_t>(r) * n + c] = 0.02 * std::cos(k * c * h);
        const double lambda = 4.0 * 0.01 / (h * h) * std::pow(std::sin(0.5 * k * h), 2);
        const double T = 0.5 / lambda;
        for (int s : {3, 9, 25})
        {
            // The whole half-decay may be one superstep: second order in its length.
            const double tolerance = s == 3 ? 5e-5 : (s == 9 ? 1e-3 : 2e-2);
            lsdtt_hillslope_explicit_fv_result r;
            const field y = run(raster(n, n, h, z), {}, T, rkl2(base("pppp"), s), &r);
            double a = 0.0;
            for (double v : y) a = std::max(a, v);
            check(std::fabs(a / (0.02 * std::exp(-0.5)) - 1.0) < tolerance && r.max_stages <= s,
                  "at most " + num(s) + " stages: amplitude error " + num(a / (0.02 * std::exp(-0.5)) - 1.0));
        }
    }

    std::cout << "-- R2: the shortest waves are damped at the largest step --\n";
    {
        const int n = 24;
        field z(static_cast<std::size_t>(n) * n);
        for (int r = 0; r < n; ++r) for (int c = 0; c < n; ++c)
            z[static_cast<std::size_t>(r) * n + c] = 0.01 * ((r + c) % 2 ? 1.0 : -1.0);
        for (int s : {3, 5, 9, 15, 25, 41})
        {
            // a whole number of the longest supersteps
            const double tau = 0.9 * 4.0 / 0.04 * (s * s + s - 2) / 4.0;
            lsdtt_hillslope_explicit_fv_result r;
            const field y = run(raster(n, n, 2.0, z), {}, 6.0 * tau, rkl2(base("pppp"), s), &r);
            double a = 0.0;
            for (double v : y) a = std::max(a, std::fabs(v));
            check(a < 0.01 && r.max_substep > 0.9 * tau, num(s) + " stages: amplitude 0.01 -> " + num(a));
        }
    }

    std::cout << "-- R3: second order in the superstep --\n";
    {
        field z = hill(1e-3, 0.6);
        options o = base("pnpn");
        o.U = 1e-3;
        const lsdtt_raster_cpu dem = raster(NR, NC, DX, z);
        const double T = 1500.0;
        options fine = rkl2(o, 9);
        fine.cfl_safety = 0.01;
        const field ref = run(dem, channels(), T, fine);
        double prev = 0.0;
        std::string errors;
        bool order = true;
        for (double c : {0.4, 0.2, 0.1})
        {
            options x = rkl2(o, 9);
            x.cfl_safety = c;
            const double e = linf(run(dem, channels(), T, x), ref);
            errors += " " + num(e);
            if (prev > 0.0) order = order && prev / e > 3.2 && prev / e < 5.0;
            prev = e;
        }
        check(order, "halving the superstep divides the error by about four:" + errors);
        options ft = o;
        ft.cfl_safety = 0.01;
        const field e1 = run(dem, channels(), T, ft);
        ft.cfl_safety = 0.02;
        const field e2 = run(dem, channels(), T, ft);
        field rich(e1.size());
        for (std::size_t i = 0; i < rich.size(); ++i) rich[i] = 2.0 * e1[i] - e2[i];
        check(linf(rich, ref) < 1e-5, "and forward Euler extrapolates to the same answer ("
              + num(linf(rich, ref)) + " m)");
    }

    std::cout << "-- R4: exact hills between lowering channels, to r = 0.99 --\n";
    for (double E : {2e-4, 2e-3, 1e-2})
    {
        const field h = hill(E);
        field rate(NR * NC, 0.0), start = hill(E, 0.9);
        for (int r = 0; r < NR; ++r) rate[at(r, 0)] = rate[at(r, NC - 1)] = -E;
        options o = rkl2(base("pnpn", 0.999));
        o.source_rate = rate;
        const double T = E < 1e-3 ? 1.2e6 : (E < 5e-3 ? 1e5 : 2e4);
        lsdtt_hillslope_explicit_fv_result r;
        const field y = run(raster(NR, NC, DX, start), channels(), T, o, &r);
        field expected = h;
        for (double& x : expected) x -= E * T;
        const double worst = linf(y, expected);
        check(r.completed && worst < 2e-4, "E " + num(E) + ", steepest r " + num(r.final_max_slope_ratio)
              + ": worst error " + num(worst) + " m, " + num(r.n_rejected_supersteps) + " rejected");
    }

    std::cout << "-- R5: transients near Sc against Newton --\n";
    {
        options o = rkl2(base("pnpn", 0.999));
        o.source_rate.assign(NR * NC, 0.0);
        for (int r = 0; r < NR; ++r) o.source_rate[at(r, 0)] = o.source_rate[at(r, NC - 1)] = -4e-3;
        const lsdtt_raster_cpu dem = raster(NR, NC, DX, hill(2e-3));
        lsdtt_hillslope_explicit_fv_result r;
        const field y = run(dem, channels(), 1000.0, o, &r);
        field n1, n2;
        for (double dt : {1.0, 0.5})
        {
            lsdtt_hillslope_newton_transient_options t;
            t.newton.D = 0.01f; t.newton.Sc = 0.8f; t.newton.U = 0.0f;
            t.newton.boundary_conditions = "pnpn"; t.newton.n_threads = 1;
            t.dt_init = t.dt_max = static_cast<float>(dt);
            t.source_rate = o.source_rate;
            const auto q = compute_hillslope_newton_transient(dem, channels(), 1000.0f, t);
            (dt == 1.0 ? n1 : n2).assign(q.elevation.get_data().begin(), q.elevation.get_data().end());
        }
        field rich(n1.size());
        for (std::size_t i = 0; i < rich.size(); ++i) rich[i] = 2.0 * n2[i] - n1[i];
        check(linf(y, rich) < 2e-3 && linf(y, rich) < 0.5 * linf(y, n1),
              "steepest r " + num(r.final_max_slope_ratio) + ": " + num(linf(y, rich))
              + " m from Newton's extrapolated answer (Newton itself at 1 yr: " + num(linf(n1, rich)) + " m)");
    }

    std::cout << "-- R6: mass balance, moving cells, rejection, threads --\n";
    {
        options o = rkl2(base("pnpn"));
        double in = 0.0;
        const bytes ch = channels();
        o.source_rate.resize(NR * NC);
        for (std::size_t i = 0; i < o.source_rate.size(); ++i)
        {
            o.source_rate[i] = 1e-4 * (static_cast<double>(i % 7) - 2.0);
            if (!ch[i]) in += o.source_rate[i];
        }
        const lsdtt_raster_cpu dem = raster(NR, NC, DX, field(NR * NC, 10.0));
        lsdtt_hillslope_explicit_fv_result r;
        const field y = run(dem, ch, 4000.0, o, &r);
        double change = 0.0, moved = 0.0;
        for (std::size_t i = 0; i < y.size(); ++i)
            if (!ch[i]) change += y[i] - 10.0;
            else moved = std::max(moved, std::fabs(y[i] - (10.0 + 4000.0 * o.source_rate[i])));
        const double gap = (in * 4000.0 - change) * DX * DX - r.net_dirichlet_export_volume;
        check(std::fabs(gap) < 1e-9 && std::fabs(r.net_dirichlet_export_volume) > 0.01,
              "source in = change + export (gap " + num(gap) + " m3)");
        check(moved < 1e-9, "fixed cells move at their rate (worst " + num(moved) + " m)");

        options closed = rkl2(base("nnnn"));
        closed.U = 3e-4;
        const field w = hill(1e-3);
        const field v = run(raster(NR, NC, DX, w), {}, 5000.0, closed);
        double before = 0.0, after = 0.0;
        const lsdtt_raster_cpu wr = raster(NR, NC, DX, w);
        for (float x : wr.get_data()) before += x;
        for (double x : v) after += x;
        check(std::fabs((after - before) / v.size() - 1.5) < 1e-9, "a closed domain rises by exactly U T");

        // From flat towards r = 0.97: the limit shrinks as slopes steepen.
        options grow = rkl2(base("pnpn"), 41);
        grow.U = 4e-3;
        const field g = run(raster(NR, NC, DX, field(NR * NC, 0.0)), ch, 20000.0, grow, &r);
        check(r.n_rejected_supersteps > 0 && r.completed && r.used_rkl2,
              "steepening slopes: " + num(r.n_rejected_supersteps) + " supersteps rejected, run completes");
        {
            // A doomed superstep is abandoned at the stage that outgrows the limit, not
            // carried through. Cold start: the first superstep is the longest allowed.
            options cold = rkl2(base("pnpn", 0.999), 81);
            cold.U = 0.05;
            lsdtt_hillslope_explicit_fv_result q;
            (void)run(raster(NR, NC, DX, field(NR * NC, 0.0)), ch, 400.0, cold, &q);
            const double per_reject = static_cast<double>(q.n_rate_evaluations)
                / static_cast<double>(q.n_substeps + q.n_rejected_supersteps);
            check(q.n_rejected_supersteps > 3 && per_reject < 0.5 * q.max_stages,
                  "doomed supersteps are abandoned early (" + num(per_reject) + " evaluations each, longest "
                  + num(q.max_stages) + " stages, " + num(q.n_rejected_supersteps) + " rejected)");
        }
        check(linf(g, hill(4e-3)) < 1e-4, "and it reaches the exact hill (" + num(linf(g, hill(4e-3))) + " m)");

        std::mt19937 rng(3);
        field noisy(73 * 61);
        for (double& x : noisy) x = (rng() % 1000) * 1e-3;
        const lsdtt_raster_cpu big = raster(73, 61, 2.0, noisy);
        options a = rkl2(base("onno")), b = a;
        b.n_threads = 4;
        check(same_bits(run(big, {}, 3000.0, a), run(big, {}, 3000.0, b)), "1 and 4 threads give the same bits");
        options even = a, odd = a;
        even.rkl2_max_stages = 16; odd.rkl2_max_stages = 15;
        check(same_bits(run(big, {}, 3000.0, even), run(big, {}, 3000.0, odd)), "an even stage limit is lowered by one");
        lsdtt_hillslope_explicit_fv_result ra, rb;
        options rr = a;
        rr.max_substeps = 2;
        (void)run(big, {}, 1e6, rr, &ra);
        check(!ra.completed && ra.n_substeps + ra.n_rejected_supersteps == 2, "max_substeps stops it, and says so");
        (void)rb;
    }

    std::cout << "-- R7: choice of integrator, refusals --\n";
    {
        const lsdtt_raster_cpu dem = raster(NR, NC, DX, hill(1e-4));
        options o = base("pnpn");
        check(o.integrator == explicit_fv_integrator::ftcs, "ftcs is the default");
        lsdtt_hillslope_explicit_fv_result probe, r;
        (void)run(dem, channels(), 1.0, o, &probe);
        const double stable = o.cfl_safety * DX * DX / 0.04
            / ref_tangent(probe.initial_max_slope_ratio, o.r_match);
        options a = o;
        a.integrator = explicit_fv_integrator::automatic;
        const field f3 = run(dem, channels(), 2.99 * stable, a, &r);
        check(!r.used_rkl2 && same_bits(f3, run(dem, channels(), 2.99 * stable, o)), "auto: three substeps stay ftcs");
        (void)run(dem, channels(), 3.01 * stable, a, &r);
        check(r.used_rkl2, "auto: more use rkl2");
        options nl = a;
        nl.nonlocal_fraction = 0.3;
        (void)run(dem, channels(), 100.0 * stable, nl, &r);
        check(!r.used_rkl2, "auto with nonlocal transport is ftcs");
        nl.integrator = explicit_fv_integrator::rkl2;
        check(refuses([&] { run(dem, channels(), 10.0, nl); }), "rkl2 with nonlocal transport is refused");
        options few = rkl2(o, 2);
        check(refuses([&] { run(dem, channels(), 10.0, few); }), "fewer than 3 stages is refused");
        check(refuses([&] { (void)parse_explicit_fv_integrator("euler"); })
              && parse_explicit_fv_integrator("rkl2") == explicit_fv_integrator::rkl2
              && std::string(name_of(explicit_fv_integrator::automatic)) == "auto", "parsing the name");
    }

    std::cout << "-- R9: error control --\n";
    {
        // Rough terrain and an interval far longer than its response time: one
        // superstep is stable, and wrong.
        field z(31 * 31);
        for (int r = 0; r < 31; ++r) for (int c = 0; c < 31; ++c)
            z[static_cast<std::size_t>(r) * 31 + c] = 0.5 * std::min({r, c, 30 - r, 30 - c}) + 0.1 * std::sin(1.3 * r + c);
        const lsdtt_raster_cpu dem = raster(31, 31, 1.0, z);
        options o = base("oooo", 0.99);
        o.D = 0.02; o.Sc = 1.0;
        options exact = o;
        exact.cfl_safety = 0.01;
        const field e1 = run(dem, {}, 500.0, exact);
        exact.cfl_safety = 0.02;
        const field e2 = run(dem, {}, 500.0, exact);
        field ref(e1.size());
        for (std::size_t i = 0; i < ref.size(); ++i) ref[i] = 2.0 * e1[i] - e2[i];
        lsdtt_hillslope_explicit_fv_result r;
        const double off = linf(run(dem, {}, 500.0, rkl2(o, 41), &r), ref);
        check(off > 0.1 && r.n_rejected_for_error == 0, "without it the error is " + num(off) + " m");
        double prev = 1e9;
        bool follows = true;
        std::string errors;
        for (double tol : {1e-2, 1e-3, 1e-4, 1e-5})
        {
            const double e = linf(run(dem, {}, 500.0, rkl2(o, 41, tol), &r), ref);
            errors += " " + num(e);
            follows = follows && e < 0.5 * prev && e < 20.0 * tol && r.max_error_estimate <= tol;
            prev = e;
        }
        check(follows, "tolerances 1e-2 ... 1e-5 m give" + errors);
        check(options().rkl2_error_tol == 1e-3 && lsdtt_lem_options().explicit_fv_rkl2_error_tolerance_metres == 1e-3,
              "1 mm is the default");
        // The estimate is third order in the superstep: it must fall eightfold.
        {
            const int n = 40;
            const double k = 2.0 * std::acos(-1.0) / (n * 10.0);
            const double lambda = 4.0 * 0.01 / 100.0 * std::pow(std::sin(5.0 * k), 2);
            field wave(static_cast<std::size_t>(n) * n);
            for (int i = 0; i < n * n; ++i) wave[static_cast<std::size_t>(i)] = 0.2 * std::cos(k * 10.0 * (i % n));
            const lsdtt_raster_cpu w = raster(n, n, 10.0, wave);
            lsdtt_hillslope_explicit_fv_result full, half;
            (void)run(w, {}, 0.2 / lambda, rkl2(base("pppp"), 41, 10.0), &full);
            (void)run(w, {}, 0.1 / lambda, rkl2(base("pppp"), 41, 10.0), &half);
            const double ratio = full.max_error_estimate / half.max_error_estimate;
            check(full.n_substeps == 1 && half.n_substeps == 1 && ratio > 7.0 && ratio < 9.0,
                  "the estimate is third order (ratio " + num(ratio) + " for half the superstep)");
        }
        options neg = rkl2(o, 9, -1.0);
        check(refuses([&] { run(dem, {}, 10.0, neg); }), "a negative tolerance is refused");
    }

    std::cout << "-- R8: run_lem_step passes the choice on --\n";
    {
        field z(31 * 31);
        for (int r = 0; r < 31; ++r) for (int c = 0; c < 31; ++c)
            z[static_cast<std::size_t>(r) * 31 + c] = 0.5 * std::min({r, c, 30 - r, 30 - c}) + 0.1 * std::sin(1.3 * r + c);
        const lsdtt_raster_cpu dem = raster(31, 31, 1.0, z);
        lsdtt_lem_options o;
        o.enable_hillslope_transport = true;
        o.hillslope_transport_model = "roering_explicit_fv";
        o.hillslope_diffusivity = 0.02f;
        o.critical_hillslope_slope = 1.0f;
        o.timestep = 500.0f;
        o.n_threads = 1;
        const auto flats = build_boundary_flats(dem, "oooo");
        auto step = [&](explicit_fv_integrator i, int s)
        {
            o.explicit_fv_time_integrator = i;
            o.explicit_fv_rkl2_max_stages = s;
            const auto d = run_lem_step(dem, o, flats).first.get_data();
            return field(d.begin(), d.end());
        };
        const field f = step(explicit_fv_integrator::ftcs, 25), k = step(explicit_fv_integrator::rkl2, 25),
                    k9 = step(explicit_fv_integrator::rkl2, 9), a = step(explicit_fv_integrator::automatic, 25);
        check(!same_bits(f, k) && linf(f, k) < 0.01, "rkl2 is not ftcs, and close to it (" + num(linf(f, k)) + " m)");
        check(!same_bits(k, k9), "the stage limit reaches the solver");
        check(same_bits(a, k), "auto is rkl2 on this stiff step");
        o.explicit_fv_rkl2_error_tolerance_metres = 1e-5;
        check(!same_bits(step(explicit_fv_integrator::rkl2, 25), k), "the tolerance reaches the solver");
    }

    std::cout << "\n" << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}
