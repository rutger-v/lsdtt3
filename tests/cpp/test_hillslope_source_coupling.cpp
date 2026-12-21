// test_hillslope_source_coupling.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Uplift and incision given to the hillslope solvers as a rate per cell: the
// explicit finite-volume and Newton solvers, and run_lem_step's source scheme.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "lsdtt_hillslope_explicit_fv_cpu.hpp"
#include "lsdtt_hillslope_implicit_cpu.hpp"
#include "lsdtt_hillslope_newton_cpu.hpp"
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

lsdtt_raster_cpu raster(int nr, int nc, double dx, std::vector<float> z)
{
    lsdtt_raster_meta m;
    m.n_rows = nr; m.n_cols = nc; m.cell_size = dx; m.no_data_value = -9999.0;
    std::vector<std::uint8_t> mask(z.size(), 1u);
    return lsdtt_raster_cpu(std::move(z), std::move(mask), m);
}
double linf(const lsdtt_raster_cpu& a, const lsdtt_raster_cpu& b)
{
    double m = 0.0;
    for (std::size_t i = 0; i < a.get_data().size(); ++i)
        m = std::max(m, std::fabs(static_cast<double>(a.get_data()[i]) - b.get_data()[i]));
    return m;
}
bool same_bits(const lsdtt_raster_cpu& a, const lsdtt_raster_cpu& b)
{
    return std::memcmp(a.get_data().data(), b.get_data().data(),
                       a.get_data().size() * sizeof(float)) == 0;
}
template <class E> bool throws(const std::function<void()>& f)
{
    try { f(); } catch (const E&) { return true; } catch (...) { return false; }
    return false;
}

// A hillslope between two channel columns, 41 cells wide, periodic north-south.
constexpr int NR = 5, NC = 41;
constexpr double DX = 2.0, D = 0.01, SC = 0.8;
constexpr double L = (NC - 1) / 2 * DX;
std::size_t at(int r, int c) { return static_cast<std::size_t>(r) * NC + c; }
std::vector<std::uint8_t> channels()
{
    std::vector<std::uint8_t> m(NR * NC, 0u);
    for (int r = 0; r < NR; ++r) m[at(r, 0)] = m[at(r, NC - 1)] = 1u;
    return m;
}
lsdtt_raster_cpu flat(float z) { return raster(NR, NC, DX, std::vector<float>(NR * NC, z)); }

// Discrete steady hill with lowering rate E: the flux at the face i + 1/2 is
// E * (distance from the divide), and the flux law is solved exactly there.
std::vector<double> steady_hill(double E)
{
    std::vector<double> z(NC, 0.0);
    for (int c = 1; c <= NC / 2; ++c)
    {
        const double Q = E * (L - (c - 0.5) * DX) / (D * SC);
        const double r = (std::sqrt(1.0 + 4.0 * Q * Q) - 1.0) / (2.0 * Q);
        z[c] = z[c - 1] + DX * SC * r;
        z[NC - 1 - c] = z[c];
    }
    return z;
}

struct solver
{
    std::string name;
    std::function<lsdtt_raster_cpu(const lsdtt_raster_cpu&, const std::vector<std::uint8_t>&,
                                   double, const std::vector<double>&)> run;
};
lsdtt_hillslope_newton_transient_options newton_options(double dt, const std::string& bc)
{
    lsdtt_hillslope_newton_transient_options o;
    o.newton.D = static_cast<float>(D);
    o.newton.Sc = static_cast<float>(SC);
    o.newton.U = 0.0f;
    o.newton.boundary_conditions = bc;
    o.newton.n_threads = 1;
    o.dt_init = o.dt_max = static_cast<float>(dt);
    return o;
}
lsdtt_hillslope_explicit_fv_options explicit_options(const std::string& bc)
{
    lsdtt_hillslope_explicit_fv_options o;
    o.D = static_cast<float>(D);
    o.Sc = static_cast<float>(SC);
    o.r_match = 0.995;
    o.boundary_conditions = bc;
    o.n_threads = 1;
    return o;
}
std::vector<solver> solvers(double newton_dt, const std::string& bc)
{
    return {
        {"explicit", [bc](const lsdtt_raster_cpu& z, const std::vector<std::uint8_t>& ch, double T,
                          const std::vector<double>& rate) {
             auto o = explicit_options(bc);
             o.source_rate = rate;
             return compute_hillslope_explicit_fv_transport(z, ch, T, o).elevation;
         }},
        {"Newton", [bc, newton_dt](const lsdtt_raster_cpu& z, const std::vector<std::uint8_t>& ch,
                                   double T, const std::vector<double>& rate) {
             auto o = newton_options(newton_dt, bc);
             o.source_rate = rate;
             const auto r = compute_hillslope_newton_transient(z, ch, static_cast<float>(T), o);
             if (!r.converged) throw std::runtime_error("Newton: " + r.message);
             return r.elevation;
         }}};
}
} // namespace

int main()
{
    const auto ch = channels();

    std::cout << "-- C1: a zero rate changes no bits --\n";
    {
        std::vector<float> v(NR * NC);
        for (int r = 0; r < NR; ++r)
            for (int c = 0; c < NC; ++c)
                v[at(r, c)] = static_cast<float>(0.2 * std::min(c, NC - 1 - c) + 0.1 * std::sin(c + 2.0 * r));
        const lsdtt_raster_cpu z = raster(NR, NC, DX, v);
        for (const auto& s : solvers(200.0, "pnpn"))
            check(same_bits(s.run(z, ch, 500.0, {}), s.run(z, ch, 500.0, std::vector<double>(v.size(), 0.0)))
                  && !same_bits(s.run(z, ch, 500.0, {}), z), s.name);
    }

    std::cout << "-- C2: a hill between lowering channels: exact shape, every cell at the channel's rate --\n";
    for (double E : {2e-4, 2e-3})
    {
        const std::vector<double> hill = steady_hill(E);
        std::vector<double> rate(NR * NC, 0.0);
        for (int r = 0; r < NR; ++r) rate[at(r, 0)] = rate[at(r, NC - 1)] = -E;
        std::vector<float> start(NR * NC);
        for (int r = 0; r < NR; ++r)
            for (int c = 0; c < NC; ++c) start[at(r, c)] = static_cast<float>(0.7 * hill[c]);
        // The decay time of a gentle hill is (2L)^2 / (pi^2 D), about 65 kyr.
        const double T = E < 1e-3 ? 1.2e6 : 1e5;
        for (const auto& s : solvers(1000.0, "pnpn"))
        {
            const lsdtt_raster_cpu z = s.run(raster(NR, NC, DX, start), ch, T, rate);
            double worst = 0.0;
            for (int r = 0; r < NR; ++r)
                for (int c = 0; c < NC; ++c)
                    worst = std::max(worst, std::fabs(z.get_data()[at(r, c)] - (hill[c] - E * T)));
            check(worst < 2e-4, s.name + ", E " + num(E) + ", relief " + num(hill[NC / 2])
                  + " m: worst error " + num(worst) + " m");
        }
    }

    std::cout << "-- C3: a uniform rate is U, on a closed domain --\n";
    {
        std::vector<float> v(NR * NC);
        for (int r = 0; r < NR; ++r)
            for (int c = 0; c < NC; ++c) v[at(r, c)] = static_cast<float>(0.3 * std::sin(0.4 * c + r));
        const lsdtt_raster_cpu z = raster(NR, NC, DX, v);
        auto e = explicit_options("nnnn");
        e.U = 3e-4;
        const auto a = compute_hillslope_explicit_fv_transport(z, {}, 5000.0, e);
        e.U = 0.0;
        e.source_rate.assign(v.size(), 3e-4);
        const auto b = compute_hillslope_explicit_fv_transport(z, {}, 5000.0, e);
        check(same_bits(a.elevation, b.elevation), "explicit, bit for bit");
        check(std::fabs(b.net_dirichlet_export_volume) < 1e-9, "explicit: nothing is exported");
        const auto n = solvers(500.0, "nnnn")[1].run(z, {}, 5000.0, std::vector<double>(v.size(), 3e-4));
        double sum = 0.0;
        for (std::size_t i = 0; i < v.size(); ++i) sum += static_cast<double>(n.get_data()[i]) - v[i];
        check(std::fabs(sum / v.size() - 1.5) < 1e-5, "Newton: the mean rises by exactly U T ("
              + num(sum / v.size()) + " m)");
    }

    std::cout << "-- C4: mass balance with an uneven rate --\n";
    {
        std::vector<double> rate(NR * NC);
        double in = 0.0;
        for (std::size_t i = 0; i < rate.size(); ++i)
        {
            rate[i] = 1e-4 * (static_cast<double>(i % 7) - 2.0);
            if (!ch[i]) in += rate[i];
        }
        auto o = explicit_options("pnpn");
        o.source_rate = rate;
        const auto r = compute_hillslope_explicit_fv_transport(flat(10.0f), ch, 4000.0, o);
        double change = 0.0;
        for (std::size_t i = 0; i < rate.size(); ++i)
            if (!ch[i]) change += static_cast<double>(r.elevation.get_data()[i]) - 10.0;
        const double A = DX * DX, gap = in * 4000.0 * A - change * A - r.net_dirichlet_export_volume;
        check(std::fabs(gap) < 1e-3 && std::fabs(r.net_dirichlet_export_volume) > 0.01,
              "explicit: source in = change + export (gap " + num(gap) + " of "
              + num(in * 4000.0 * A) + " m3)");
        bool moved = true;
        for (std::size_t i = 0; i < rate.size(); ++i)
            if (ch[i]) moved = moved && std::fabs(r.elevation.get_data()[i] - (10.0 + 4000.0 * rate[i])) < 1e-5;
        check(moved, "channels move at their own rate and ignore the hillslope flux");
    }

    std::cout << "-- C5: one long call equals many short ones --\n";
    {
        std::vector<double> rate(NR * NC, 2e-4);
        for (int r = 0; r < NR; ++r) rate[at(r, 0)] = rate[at(r, NC - 1)] = -1e-3;
        const auto s = solvers(10.0, "pnpn");
        for (const auto& x : s)
        {
            const lsdtt_raster_cpu once = x.run(flat(100.0f), ch, 2000.0, rate);
            lsdtt_raster_cpu many = flat(100.0f);
            for (int i = 0; i < 20; ++i) many = x.run(many, ch, 100.0, rate);
            check(linf(once, many) < 1e-3, x.name + ": difference " + num(linf(once, many)) + " m");
        }
        // Both are first order in time here, so refine both together: the distance
        // between them must fall in proportion, to a common answer.
        std::vector<double> gap;
        for (double f : {1.0, 4.0, 16.0})
        {
            auto o = explicit_options("pnpn");
            o.cfl_safety = 0.9 / f;
            o.source_rate = rate;
            gap.push_back(linf(
                compute_hillslope_explicit_fv_transport(flat(100.0f), ch, 2000.0, o).elevation,
                solvers(20.0 / f, "pnpn")[1].run(flat(100.0f), ch, 2000.0, rate)));
        }
        check(gap[1] < 0.4 * gap[0] && gap[2] < 0.4 * gap[1] && gap[2] < 2e-3,
              "explicit and Newton converge to one transient: " + num(gap[0]) + ", " + num(gap[1])
              + ", " + num(gap[2]) + " m apart as both steps fall fourfold");
    }

    std::cout << "-- C6: a channel drop beyond Sc in one step --\n";
    {
        // 2 m in one 500 yr step next to 2 m cells: split leaves banks at S = 1 > Sc.
        std::vector<double> rate(NR * NC, 0.0);
        for (int r = 0; r < NR; ++r) rate[at(r, 0)] = rate[at(r, NC - 1)] = -4e-3;
        const std::vector<double> hill = steady_hill(2e-3);
        std::vector<float> v(NR * NC);
        for (int r = 0; r < NR; ++r) for (int c = 0; c < NC; ++c) v[at(r, c)] = static_cast<float>(hill[c]);
        const lsdtt_raster_cpu z = raster(NR, NC, DX, v);
        const lsdtt_raster_cpu ref = solvers(1.0, "pnpn")[1].run(z, ch, 500.0, rate);
        double prev = 1e9;
        bool ordered = true;
        std::string errs;
        for (double dt : {500.0, 100.0, 20.0})
        {
            const double e = linf(solvers(dt, "pnpn")[1].run(z, ch, 500.0, rate), ref);
            ordered = ordered && e < prev;
            prev = e;
            errs += " " + num(e);
        }
        check(ordered, "Newton converges as its sub-step shrinks:" + errs + " m");
        const double x = linf(solvers(1.0, "pnpn")[0].run(z, ch, 500.0, rate), ref);
        check(x < 0.02, "explicit agrees with it (" + num(x) + " m)");
    }

    std::cout << "-- C7: run_lem_step source scheme, rebuilt from its parts --\n";
    {
        const int n = 25;
        std::vector<float> v(n * n);
        for (int r = 0; r < n; ++r)
            for (int c = 0; c < n; ++c)
                v[static_cast<std::size_t>(r) * n + c] = static_cast<float>(
                    0.5 * std::min({r, c, n - 1 - r, n - 1 - c}) + 0.15 * std::sin(1.3 * r + 2.1 * c));
        const lsdtt_raster_cpu dem = raster(n, n, 5.0, v);
        // 'b' edges are fixed pixels but not Dirichlet cells of the hillslope domain.
        for (const std::string bc : {"oooo", "nbno"})
        for (const std::string model : {"roering_explicit_fv", "roering_implicit"})
            for (float threshold : {0.0f, 60.0f})
            {
                const auto flats = build_boundary_flats(dem, bc);
                lsdtt_lem_options o;
                o.boundary_conditions = bc;
                o.timestep = 100.0f;
                o.erodibility = 3e-4f;
                o.m_exponent = 0.5f;
                o.incision_threshold_area = threshold;
                o.enable_hillslope_transport = true;
                o.enable_nonlinear_hillslopes = true;
                o.critical_hillslope_slope = 0.8f;
                o.hillslope_diffusivity = 0.01f;
                o.hillslope_transport_model = model;
                o.baselevel_fall_rate = 2e-4f;
                o.n_threads = 1;
                lsdtt_lem_options split = o;
                split.coupling_scheme = hillslope_coupling_scheme::split;
                o.coupling_scheme = hillslope_coupling_scheme::source;
                const lsdtt_raster_cpu got = run_lem_step(dem, o, flats).first;

                lsdtt_lem_options fl = split;
                fl.enable_hillslope_transport = false;
                const lsdtt_raster_cpu cut = run_lem_step(dem, fl, flats).first;
                std::vector<std::uint8_t> fixed = compute_lem_channel_mask(cut, o);
                for (std::int64_t f : flats) fixed[static_cast<std::size_t>(f)] = 1u;
                std::vector<double> rate(v.size());
                for (std::size_t i = 0; i < v.size(); ++i)
                    rate[i] = (static_cast<double>(cut.get_data()[i]) - v[i]) / 100.0;
                lsdtt_raster_cpu hs;
                if (model == "roering_explicit_fv")
                {
                    lsdtt_hillslope_explicit_fv_options c;
                    c.D = o.hillslope_diffusivity;
                    c.Sc = o.critical_hillslope_slope;
                    c.r_match = o.explicit_fv_r_match;
                    c.cfl_safety = o.explicit_fv_cfl_safety;
                    c.n_threads = 1;
                    c.boundary_conditions = bc;
                    c.source_rate = rate;
                    hs = compute_hillslope_explicit_fv_transport(dem, fixed, 100.0, c).elevation;
                }
                else
                {
                    lsdtt_hillslope_newton_transient_options t;
                    t.newton.D = o.hillslope_diffusivity;
                    t.newton.Sc = o.critical_hillslope_slope;
                    t.newton.U = 0.0f;
                    t.newton.boundary_conditions = bc;
                    t.dt_init = 100.0f;
                    t.source_rate = rate;
                    hs = compute_hillslope_newton_transient(dem, fixed, 100.0f, t).elevation;
                }
                for (std::int64_t f : flats)
                    hs.get_data()[static_cast<std::size_t>(f)] =
                        v[static_cast<std::size_t>(f)] - 2e-4f * 100.0f;
                check(same_bits(got, hs) && linf(got, run_lem_step(dem, split, flats).first) > 1e-5,
                      bc + ", " + model + (threshold > 0 ? ", channels as boundaries" : ", coupled")
                      + ": bit for bit, and not the split result");
            }
    }

    std::cout << "-- C9: the iterative switch for nonlinear transient solves --\n";
    {
        const std::vector<double> hill = steady_hill(2e-3);
        std::vector<float> v(NR * NC);
        for (int r = 0; r < NR; ++r) for (int c = 0; c < NC; ++c)
            v[at(r, c)] = static_cast<float>(0.8 * hill[c] + 0.05 * std::sin(1.7 * c + r) * !ch[at(r, c)]);
        const lsdtt_raster_cpu z = raster(NR, NC, DX, v);
        auto solve = [&](long int limit, bool nonlinear, double inv_dt)
        {
            lsdtt_hillslope_newton_options o;
            o.D = static_cast<float>(D); o.Sc = static_cast<float>(SC); o.U = 5e-4f;
            o.boundary_conditions = "pnpn"; o.nonlinear = nonlinear; o.inv_dt = inv_dt;
            o.direct_solve_max_unknowns_transient = limit;
            lsdtt_hillslope_newton_workspace ws;
            const auto r = compute_hillslope_newton(z, ch, o, {}, &ws);
            return std::make_pair(r, ws.n_factorisations());
        };
        const auto direct = solve(40000, true, 1.0 / 200.0), iterative = solve(10, true, 1.0 / 200.0);
        check(direct.first.converged && direct.second > 0, "below the limit: direct");
        check(iterative.first.converged && iterative.second == 0, "above the limit: iterative");
        check(linf(direct.first.elevation, iterative.first.elevation) < 1e-5, "the same answer");
        check(solve(10, true, 0.0).second > 0 && solve(10, false, 1.0 / 200.0).second > 0,
              "steady and linear solves keep the larger limit");
    }

    std::cout << "-- C8: refusals --\n";
    {
        const lsdtt_raster_cpu z = flat(1.0f);
        std::vector<double> bad(NR * NC, 0.0);
        bad[7] = std::numeric_limits<double>::quiet_NaN();
        for (const auto& s : solvers(100.0, "pnpn"))
        {
            check(throws<std::invalid_argument>([&] { s.run(z, ch, 10.0, {1.0}); }), s.name + ": wrong size");
            check(throws<std::invalid_argument>([&] { s.run(z, ch, 10.0, bad); }), s.name + ": NaN");
        }
        auto e = explicit_options("pnpn");
        e.source_rate.assign(NR * NC, 0.0);
        check(throws<std::invalid_argument>([&] { compute_hillslope_explicit_fv_transport_multirate(z, ch, 10.0, e); }),
              "multirate form");
        e.nonlocal_fraction = 0.5;
        check(throws<std::invalid_argument>([&] { compute_hillslope_explicit_fv_transport(z, ch, 10.0, e); }),
              "nonlocal transport");
        for (const std::string m : {"cidre", "adi", "linear", "roering"})
        {
            lsdtt_lem_options o;
            o.enable_hillslope_transport = true;
            o.hillslope_transport_model = m;
            o.coupling_scheme = hillslope_coupling_scheme::source;
            check(throws<std::invalid_argument>([&] { run_lem_step(z, o, {}); }), "run_lem_step: " + m);
        }
        lsdtt_lem_options o;
        o.enable_hillslope_transport = true;
        o.hillslope_transport_model = "roering_implicit";
        o.hillslope_force_picard = true;
        o.coupling_scheme = hillslope_coupling_scheme::source;
        check(throws<std::invalid_argument>([&] { run_lem_step(z, o, {}); }), "run_lem_step: Picard");
        check(throws<std::runtime_error>([&] { (void)parse_hillslope_coupling_scheme("sauce"); })
              && parse_hillslope_coupling_scheme("source") == hillslope_coupling_scheme::source,
              "parsing the scheme name");
    }

    std::cout << "-- C10: the automatic default --\n";
    {
        lsdtt_lem_options o;
        check(o.coupling_scheme == hillslope_coupling_scheme::automatic, "automatic is the default");
        auto resolved = [&](const std::string& m, double nonlocal, bool picard, bool tracker)
        {
            o.hillslope_transport_model = m;
            o.explicit_fv_nonlocal_fraction = nonlocal;
            o.hillslope_force_picard = picard;
            return resolve_hillslope_coupling_scheme(o, tracker) == hillslope_coupling_scheme::source;
        };
        check(resolved("roering_explicit_fv", 0, false, false) && resolved("roering_implicit", 0, false, false),
              "source where a rate can be taken");
        check(!resolved("cidre", 0, false, false) && !resolved("adi", 0, false, false) &&
              !resolved("linear", 0, false, false) && !resolved("roering", 0, false, false) &&
              !resolved("roering_explicit_fv", 0.5, false, false) &&
              !resolved("roering_explicit_fv", 0, false, true) && !resolved("roering_implicit", 0, true, false),
              "split where it cannot");

        std::vector<float> v(21 * 21);
        for (int r = 0; r < 21; ++r)
            for (int c = 0; c < 21; ++c)
                v[static_cast<std::size_t>(r) * 21 + c] = static_cast<float>(
                    0.6 * std::min({r, c, 20 - r, 20 - c}) + 0.1 * std::sin(1.9 * r + c));
        const lsdtt_raster_cpu dem = raster(21, 21, 5.0, v);
        const auto flats = build_boundary_flats(dem, "oooo");
        for (const std::string m : {"roering_explicit_fv", "roering_implicit"})
        {
            lsdtt_lem_options a;
            a.enable_hillslope_transport = true;
            a.enable_nonlinear_hillslopes = true;
            a.critical_hillslope_slope = 0.8f;
            a.hillslope_diffusivity = 0.01f;
            a.hillslope_transport_model = m;
            a.n_threads = 1;
            lsdtt_lem_options b = a, c = a;
            b.coupling_scheme = hillslope_coupling_scheme::source;
            c.coupling_scheme = hillslope_coupling_scheme::split;
            const auto za = run_lem_step(dem, a, flats).first;
            check(same_bits(za, run_lem_step(dem, b, flats).first) &&
                  !same_bits(za, run_lem_step(dem, c, flats).first), m + ": the default run is the source run");
        }

        // A start far beyond Sc at the rim, which Newton cannot solve: the explicit
        // request stops, the default takes the step split (the same as asking for it).
        std::vector<float> w(21 * 21, 80.0f);
        for (int r = 0; r < 21; ++r) for (int c = 0; c < 21; ++c)
        {
            w[static_cast<std::size_t>(r) * 21 + c] += static_cast<float>(std::sin(1.1 * r + 0.7 * c));
            if (!r || !c || r == 20 || c == 20) w[static_cast<std::size_t>(r) * 21 + c] = 0.0f;
        }
        const lsdtt_raster_cpu cliff = raster(21, 21, 10.0, w);
        lsdtt_lem_options a;
        a.enable_hillslope_transport = true;
        a.enable_nonlinear_hillslopes = true;
        a.critical_hillslope_slope = 0.8f;
        a.hillslope_transport_model = "roering_implicit";
        a.n_threads = 1;
        lsdtt_lem_options b = a, c = a;
        b.coupling_scheme = hillslope_coupling_scheme::source;
        c.coupling_scheme = hillslope_coupling_scheme::split;
        check(throws<std::runtime_error>([&] { run_lem_step(cliff, b, flats); }),
              "Newton failure: an explicit request stops");
        check(same_bits(run_lem_step(cliff, a, flats).first, run_lem_step(cliff, c, flats).first),
              "Newton failure: the default takes the step split");
        lsdtt_lem_options fl = a;
        fl.enable_hillslope_transport = false;
        lsdtt_roering_implicit_options ri = a.roering_implicit_opts;
        ri.D = a.hillslope_diffusivity;
        ri.U = 0.0f;
        ri.Sc = a.critical_hillslope_slope;
        ri.nonlinear = true;
        ri.boundary_conditions = a.boundary_conditions;
        ri.n_threads = 1;
        lsdtt_raster_cpu direct = compute_roering_hillslope_transport_implicit(
            run_lem_step(cliff, fl, flats).first, {}, a.timestep, ri).elevation;
        for (std::int64_t f : flats) direct.get_data()[static_cast<std::size_t>(f)] = 0.0f;
        check(same_bits(run_lem_step(cliff, a, flats).first, direct),
              "Newton failure: that step is Picard from the uplifted, incised surface");

    }

    std::cout << "-- C11: model defaults, and the law each model name runs --\n";
    {
        const lsdtt_lem_options o;
        check(o.hillslope_transport_model == "linear_implicit", "linear_implicit is the default model");
        check(o.explicit_fv_time_integrator == explicit_fv_integrator::automatic
              && o.explicit_fv_cfl_safety == 0.9, "explicit finite volume: auto (rkl2) and safety 0.9 by default");
        check(resolve_hillslope_transport_model("auto", false) == "linear_implicit"
              && resolve_hillslope_transport_model("auto", true) == "roering_explicit_fv"
              && resolve_hillslope_transport_model("cidre", true) == "cidre",
              "auto: linear_implicit, or roering_explicit_fv for the nonlinear law");
        lsdtt_lem_options a;
        a.hillslope_transport_model = "linear_implicit";
        check(resolve_hillslope_coupling_scheme(a, false) == hillslope_coupling_scheme::source,
              "linear_implicit takes the source scheme");
        a.hillslope_transport_model = "auto";
        a.enable_hillslope_transport = true;
        check(throws<std::invalid_argument>([&] { run_lem_step(flat(1.0f), a, {}); }),
              "run_lem_step refuses an unresolved auto");

        // A hill near Sc, so the two laws differ clearly.
        std::vector<float> v(21 * 21);
        for (int r = 0; r < 21; ++r)
            for (int c = 0; c < 21; ++c)
                v[static_cast<std::size_t>(r) * 21 + c] = static_cast<float>(
                    3.5 * std::min({r, c, 20 - r, 20 - c}) + 0.1 * std::sin(1.9 * r + c));
        const lsdtt_raster_cpu dem = raster(21, 21, 5.0, v);
        const auto flats = build_boundary_flats(dem, "oooo");
        auto step = [&](const std::string& m, bool nonlinear_flag)
        {
            lsdtt_lem_options b;
            b.enable_hillslope_transport = true;
            b.enable_nonlinear_hillslopes = nonlinear_flag;
            b.critical_hillslope_slope = 0.8f;
            b.hillslope_diffusivity = 0.01f;
            b.hillslope_transport_model = m;
            b.timestep = 200.0f;
            b.n_threads = 1;
            return run_lem_step(dem, b, flats).first;
        };
        const auto ri_off = step("roering_implicit", false), ri_on = step("roering_implicit", true);
        const auto li_off = step("linear_implicit", false), li_on = step("linear_implicit", true);
        check(same_bits(ri_off, ri_on), "roering_implicit is nonlinear whatever enable_nonlinear_hillslopes says");
        check(same_bits(li_off, li_on), "linear_implicit is linear whatever enable_nonlinear_hillslopes says");
        check(linf(ri_on, li_on) > 1e-3, "the two laws differ (" + num(linf(ri_on, li_on)) + " m)");
    }

    std::cout << "-- C12: base-level edges are fixed in every hillslope step --\n";
    {
        // A 'b' (base-level) edge and an 'o' edge hold the same pixels at the same
        // level. With no incision and no channel set, a split hillslope step must
        // treat them alike: before, the solvers held only 'o' edges, so a 'b' edge
        // was a no-flux wall during the step and was snapped back afterwards.
        constexpr int R = 24, C = 16;
        std::vector<float> v(R * C);
        for (int r = 0; r < R; ++r)
            for (int c = 0; c < C; ++c)
                v[static_cast<std::size_t>(r) * C + c] = static_cast<float>(
                    2.0 * std::min(r, R - 1 - r) + 0.2 * std::sin(0.9 * r + 1.3 * c));
        const lsdtt_raster_cpu dem = raster(R, C, 5.0, v);
        for (const std::string m : {"linear_implicit", "roering_implicit", "roering_explicit_fv", "adi"})
        {
            auto step = [&](const std::string& bc)
            {
                lsdtt_lem_options b;
                b.enable_hillslope_transport = true;
                b.critical_hillslope_slope = 0.8f;
                b.hillslope_diffusivity = 0.01f;
                b.hillslope_transport_model = m;
                b.coupling_scheme = hillslope_coupling_scheme::split;
                b.coupling_regime = hillslope_coupling_regime::coupled;
                b.enable_d8_fluvial_erosion = false;
                b.boundary_conditions = bc;
                b.timestep = 500.0f;
                b.n_threads = 1;
                return run_lem_step(dem, b, build_boundary_flats(dem, bc)).first;
            };
            const auto zb = step("bpbp"), zo = step("opop");
            check(linf(zb, zo) < 1e-5, m + ": 'b' and 'o' edges give the same split step ("
                  + num(linf(zb, zo)) + " m)");
            check(linf(zb, dem) > 1e-4, m + ": and the step moved the surface");
        }
    }

    std::cout << "\n" << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}
