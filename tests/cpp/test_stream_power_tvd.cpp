// test_stream_power_tvd.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Explicit D8 river incision and the fluvial Courant number
// (src/cpu/lsdtt_stream_power_tvd_cpu.hpp).
//
//   W0  the Courant report on a tilted plane, where every column drains straight
//       south and the drainage area of row r is known exactly: C = c dt / dx with
//       c = n K a^m S^(n-1); and run_lem_step reports the same number without
//       changing the implicit step.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "lsdtt_lem_cpu.hpp"
#include "lsdtt_raster_cpu.hpp"
#include "lsdtt_stream_power_cpu.hpp"
#include "lsdtt_stream_power_tvd_cpu.hpp"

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
std::string num(double v) { std::ostringstream s; s.precision(10); s << v; return s.str(); }

lsdtt_raster_cpu raster(int nr, int nc, double dx, std::vector<float> z)
{
    lsdtt_raster_meta m;
    m.n_rows = nr; m.n_cols = nc; m.cell_size = dx; m.no_data_value = -9999.0;
    std::vector<std::uint8_t> mask(z.size(), 1u);
    return lsdtt_raster_cpu(std::move(z), std::move(mask), m);
}

// A plane falling to the south at slope S; the south row is the open edge.
constexpr int NR = 40, NC = 7;
constexpr double DX = 10.0, S = 0.05;
const std::string BC = "nnon";
lsdtt_raster_cpu plane()
{
    std::vector<float> z(NR * NC);
    for (int r = 0; r < NR; ++r)
        for (int c = 0; c < NC; ++c)
            z[static_cast<std::size_t>(r) * NC + c] = static_cast<float>(S * DX * (NR - 1 - r));
    return raster(NR, NC, DX, z);
}
lsdtt_flowinfo d8(const lsdtt_raster_cpu& dem)
{
    lsdtt_flowinfo_options o;
    o.boundary_conditions = BC;
    o.interior_nodata_is_outlet = true;
    o.allow_pits_as_outlets = true;
    return lsdtt_flowinfo(dem.get_data_array(), dem.get_mask_array(), dem.get_meta(), o);
}
} // namespace

// =============================================================================
// Network suite (--suite network): junctions, time-varying uplift, n != 1, threads.
// =============================================================================
namespace
{
// A D8 network with its chi coordinate, built exactly as the kernel builds it:
// dchi = L (K a^m)^(-1/n), a = A / dx, m = 0.5. Nodata cells are outside.
struct network
{
    lsdtt_raster_cpu dem;
    lsdtt_flowinfo   flow;
    std::vector<float> K;
    std::vector<double> chi, dchi;          // per cell; 0 at outlets
    std::vector<std::int64_t> outlets;
    std::string bc;
};
network make_network(lsdtt_raster_cpu dem, const std::string& bc, std::vector<float> K, double n_in)
{
    const double n = static_cast<double>(static_cast<float>(n_in));
    lsdtt_flowinfo_options o;
    o.boundary_conditions = bc;
    o.interior_nodata_is_outlet = false;
    o.allow_pits_as_outlets = true;
    lsdtt_flowinfo flow(dem.get_data_array(), dem.get_mask_array(), dem.get_meta(), o);
    const std::size_t N = dem.get_data().size();
    const double dx = dem.get_meta().cell_size;
    const std::vector<double> A = compute_d8_stream_power_drainage_area(dem, flow, 1, bc);
    std::vector<double> chi(N, 0.0), dchi(N, 0.0);
    std::vector<std::int64_t> outlets;
    const auto& topo = flow.topological_order();
    for (std::size_t q = topo.size(); q-- > 0;)
    {
        const std::int64_t i = topo[q];
        const std::size_t u = static_cast<std::size_t>(i);
        if (flow.is_outlet_unchecked(i)) { outlets.push_back(i); continue; }
        const std::int64_t d = flow.receiver_of_unchecked(i);
        const double L = (flow.receiver_dir_of_unchecked(i) & 1u) ? dx * std::sqrt(2.0) : dx;
        const double kam = static_cast<double>(K[u]) * std::pow(A[u] / dx, static_cast<double>(0.5f));
        dchi[u] = L * std::pow(kam, -1.0 / n);
        chi[u] = chi[static_cast<std::size_t>(d)] + dchi[u];
    }
    return network{std::move(dem), std::move(flow), std::move(K), std::move(chi), std::move(dchi),
                   std::move(outlets), bc};
}
lsdtt_stream_power_tvd_result tvd_step(const network& net, std::vector<double>& z, double dt, double U,
                                       double n, flux_limiter lim, int threads = 1, double safety = 0.9)
{
    const std::size_t N = z.size();
    const std::vector<std::uint8_t>& valid = net.dem.get_mask();
    std::vector<double> rate(N, 0.0);
    for (std::size_t i = 0; i < N; ++i) if (valid[i]) rate[i] = U;
    for (std::int64_t f : net.outlets) rate[static_cast<std::size_t>(f)] = 0.0;
    lsdtt_stream_power_tvd_options o;
    o.cfl_safety = safety; o.limiter = lim; o.n_threads = threads;
    return compute_d8_stream_power_incision_tvd(
        z, net.dem, net.flow, 1.0f, 0.5f, static_cast<float>(n), dt, 0.0f, true, 1e-9f, 1, net.bc,
        net.K, false, 1.0f, rate, net.outlets, o);
}
// The same step with the implicit kernel, as run_lem_step takes it: uplift first.
void implicit_step(const network& net, std::vector<double>& z, double dt, double U, double n)
{
    std::vector<float> zf(z.begin(), z.end());
    const std::vector<std::uint8_t>& valid = net.dem.get_mask();
    std::vector<bool> outlet(z.size(), false);
    for (std::int64_t f : net.outlets) outlet[static_cast<std::size_t>(f)] = true;
    for (std::size_t i = 0; i < z.size(); ++i)
        if (valid[i] && !outlet[i]) zf[i] = static_cast<float>(static_cast<double>(zf[i]) + U * dt);
    lsdtt_raster_cpu r(std::move(zf), std::vector<std::uint8_t>(valid), net.dem.get_meta());
    r = compute_d8_stream_power_incision(r, net.flow, 1.0f, 0.5f, static_cast<float>(n),
                                         static_cast<float>(dt), 0.0f, true, 1e-9f, 1, net.bc, net.K);
    for (std::size_t i = 0; i < z.size(); ++i) if (valid[i]) z[i] = r.get_data()[i];
}

// The red-noise-like 2-D network of W3, larger, with K varying by cell.
network red_noise(double n, double K0)
{
    constexpr int R = 48, C = 36;
    std::vector<float> zf(R * C);
    for (int r = 0; r < R; ++r)
        for (int c = 0; c < C; ++c)
            zf[static_cast<std::size_t>(r) * C + c] = static_cast<float>(
                0.04 * 10.0 * (R - 1 - r) + 1.5 * std::sin(0.37 * c) * std::sin(0.23 * r)
                + 0.3 * std::sin(1.7 * c + 0.9 * r));
    std::vector<float> K(R * C);
    for (std::size_t i = 0; i < K.size(); ++i)
        K[i] = static_cast<float>(K0 * (1.0 + 0.5 * std::sin(0.3 * double(i))));
    return make_network(raster(R, C, 10.0, zf), "nnon", std::move(K), n);
}
// The same network with K = c / sqrt(a), so K a^m = c on every cell: links are
// dx c^(-1/n) long in chi (sqrt 2 longer on diagonals), and waves are resolved
// by many links everywhere, headwaters included.
network red_noise_uniform(double n, double c)
{
    const network first = red_noise(n, 1e-4);
    const std::vector<double> A = compute_d8_stream_power_drainage_area(first.dem, first.flow, 1, "nnon");
    std::vector<float> K(A.size());
    for (std::size_t i = 0; i < A.size(); ++i) K[i] = static_cast<float>(c / std::sqrt(A[i] / 10.0));
    return make_network(first.dem, "nnon", std::move(K), n);
}

// A Y: a trunk draining south from the junction (J, c0) to the open south edge, a
// west branch of length LW and an east branch of length LE along row J. Every other
// cell is nodata. The branches fall 1 per cell toward the junction and the trunk 0.1,
// so each branch cell drains along the row (not diagonally into the trunk).
network make_y(int LW, int LE, double K0, std::vector<double>* z_out, double sW = 1.0, double sE = 1.0)
{
    const int J = 4, R = 26, c0 = LW + 1, C = LW + LE + 3;
    std::vector<float> zf(static_cast<std::size_t>(R) * C, -9999.0f);
    std::vector<std::uint8_t> mask(zf.size(), 0u);
    auto at = [&](int r, int c) { return static_cast<std::size_t>(r) * C + c; };
    const double zJ = 0.1 * (R - 1 - J);
    for (int r = J; r < R; ++r) { zf[at(r, c0)] = static_cast<float>(0.1 * (R - 1 - r)); mask[at(r, c0)] = 1; }
    for (int k = 1; k <= LW; ++k) { zf[at(J, c0 - k)] = static_cast<float>(zJ + sW * k); mask[at(J, c0 - k)] = 1; }
    for (int k = 1; k <= LE; ++k) { zf[at(J, c0 + k)] = static_cast<float>(zJ + sE * k); mask[at(J, c0 + k)] = 1; }
    if (z_out) z_out->assign(zf.begin(), zf.end());
    lsdtt_raster_meta m;
    m.n_rows = R; m.n_cols = C; m.cell_size = 10.0; m.no_data_value = -9999.0;
    std::vector<float> K(zf.size(), static_cast<float>(K0));
    return make_network(lsdtt_raster_cpu(std::move(zf), std::move(mask), m), "nnon", std::move(K), 1.0);
}

int network_suite()
{
    std::cout << "=== Explicit D8 river incision: networks ===\n";

    std::cout << "-- N1: junctions --\n";
    {
        // Equal branches with equal slopes: the two branches stay mirror images,
        // bit for bit, through 40 steps of uplift.
        std::vector<double> z;
        const network y = make_y(12, 12, 2e-3, &z);
        const int J = 4, c0 = 13, C = 12 + 12 + 3;
        for (int k = 0; k < 40; ++k) (void)tvd_step(y, z, 300.0, 5e-4, 1.0, flux_limiter::van_leer);
        bool mirror = true;
        for (int k = 1; k <= 12; ++k)
            mirror = mirror && z[static_cast<std::size_t>(J) * C + c0 - k] == z[static_cast<std::size_t>(J) * C + c0 + k];
        check(mirror, "symmetric Y: the branches are mirror images, bitwise, after 40 steps");

        // Equal areas, unequal slopes: the junction's upstream slope comes from the
        // donor with the larger area, ties to the smaller flat index (the west one).
        // One substep checked against the stencil by hand, with either donor.
        std::vector<double> z2;
        const network t = make_y(12, 12, 2e-3, &z2, 1.0, 3.0);
        const std::size_t jc = static_cast<std::size_t>(J) * C + c0;
        const std::size_t d = jc + C, dd = jc + 2 * C, west = jc - 1, east = jc + 1;
        double dmin = 1e300;
        for (std::size_t i = 0; i < z2.size(); ++i) if (t.dchi[i] > 0.0) dmin = std::min(dmin, t.dchi[i]);
        const double h = 0.5 * dmin, U = 5e-4;
        auto by_hand = [&](std::size_t donor)
        {
            const double sd = (z2[jc] - z2[d]) / t.dchi[jc], sdd = (z2[d] - z2[dd]) / t.dchi[d];
            const double su = (z2[donor] - z2[jc]) / t.dchi[donor];
            const double nu = h / t.dchi[jc];
            const double se = lw_limited_slope(sd, sdd, su, nu, flux_limiter_weight(t.dchi[jc], t.dchi[donor], nu),
                                               flux_limiter::van_leer);
            return z2[jc] + (U - se) * h;
        };
        const double w_val = by_hand(west), e_val = by_hand(east);
        std::vector<double> z3 = z2;
        const auto r = tvd_step(t, z3, h, U, 1.0, flux_limiter::van_leer);
        check(r.n_substeps == 1 && std::fabs(z3[jc] - w_val) <= 1e-13 * std::fabs(w_val)
              && std::fabs(e_val - w_val) > 1e-6,
              "tied donors: the junction uses the smaller flat index (" + num(z3[jc]) + " = " + num(w_val)
              + ", the other donor would give " + num(e_val) + ")");
        std::vector<double> z4 = z2;
        for (int k = 0; k < 30; ++k) (void)tvd_step(t, z4, 300.0, 5e-4, 1.0, flux_limiter::van_leer, 3);
        std::vector<double> z5 = z2;
        for (int k = 0; k < 30; ++k) (void)tvd_step(t, z5, 300.0, 5e-4, 1.0, flux_limiter::van_leer, 1);
        check(z4 == z5, "and the choice does not depend on the thread count");
    }

    std::cout << "-- N2: a knickpoint splits at an asymmetric junction --\n";
    {
        // Real areas (K uniform), so dchi varies along every link. Exact profile in
        // chi: U2 chi below chi = t, U1 chi + (U2 - U1) t above, through the junction.
        const double U1 = 2e-4, U2 = 8e-4;
        const network y = make_y(9, 38, 1e-3, nullptr);
        const int J = 4, c0 = 10, C = 9 + 38 + 3;
        const std::size_t jc = static_cast<std::size_t>(J) * C + c0;
        std::vector<double> z(y.chi.size(), 0.0);
        const std::vector<std::uint8_t>& valid = y.dem.get_mask();
        for (std::size_t i = 0; i < z.size(); ++i) if (valid[i]) z[i] = U1 * y.chi[i];
        const double chi_west_tip = y.chi[jc - 9];
        const double T = y.chi[jc] + 0.5 * (chi_west_tip - y.chi[jc]);   // halfway up the short branch
        const int calls = static_cast<int>(std::ceil(T / 500.0));
        const double dt = T / calls;
        for (int k = 0; k < calls; ++k) (void)tvd_step(y, z, dt, U2, 1.0, flux_limiter::van_leer);
        auto exact = [&](double chi) { return chi < T ? U2 * chi : U1 * chi + (U2 - U1) * T; };
        double dmax = 0.0;
        for (std::size_t i = 0; i < z.size(); ++i) dmax = std::max(dmax, y.dchi[i]);
        double err = 0.0;
        for (std::size_t i = 0; i < z.size(); ++i)
            if (valid[i] && std::fabs(y.chi[i] - T) > 12.0 * dmax) err = std::max(err, std::fabs(z[i] - exact(y.chi[i])));
        check(err < 1e-10, "exact more than 12 links (in chi) from the knickpoint, in trunk and both branches ("
              + num(err) + " m)");
        // Centroid, in chi, of the slope jumps along each branch path.
        for (const int side : {-1, 1})
        {
            const int len = side < 0 ? 9 : 38;
            std::vector<std::size_t> path;
            for (int k = len; k >= 1; --k) path.push_back(jc + static_cast<std::size_t>(side * k));
            path.push_back(jc);
            for (int r = J + 1; r < 26; ++r) path.push_back(static_cast<std::size_t>(r) * C + c0);
            double w = 0.0, mu = 0.0, local = 0.0;
            for (std::size_t q = 1; q + 1 < path.size(); ++q)
            {
                const std::size_t up = path[q - 1], mid = path[q], dn = path[q + 1];
                const double s_up = (z[up] - z[mid]) / y.dchi[up], s_dn = (z[mid] - z[dn]) / y.dchi[mid];
                const double jump = std::fabs(s_up - s_dn);
                w += jump; mu += jump * y.chi[mid];
                if (std::fabs(y.chi[mid] - T) < 3.0 * dmax) local = std::max(local, y.dchi[up]);
            }
            const double centre = mu / w;
            check(std::fabs(centre - T) < 3.0 * local, std::string(side < 0 ? "west" : "east")
                  + " branch: knickpoint at chi " + num(centre) + " yr, exact " + num(T)
                  + " (within 3 local links, " + num(3.0 * local) + ")");
        }
    }

    std::cout << "-- N3: slope patches under pulsed uplift (Royden & Perron 2013), n = 1 --\n";
    {
        // U(s) = U0 + A sin^2(pi s / P) for 0 < s < 4P, constant within each call.
        // Exact: z(chi, t) = integral of U over [t - chi, t], U = U0 before 0.
        // Links 200 yr long in chi (283 on diagonals); a call is 1000 yr, so the
        // implicit step runs at C = 5, and a pulse spans 20 links.
        const network net = red_noise_uniform(1.0, 0.05);
        const double U0 = 2e-4, Amp = 8e-4, P = 4000.0, dt = 1000.0;
        const int calls = static_cast<int>(4.0 * P / dt);
        std::vector<double> U_of(calls);
        for (int k = 0; k < calls; ++k) { const double s = (k + 0.5) * dt; U_of[k] = U0 + Amp * std::pow(std::sin(3.14159265358979 * s / P), 2.0); }
        auto integral = [&](double a, double b)   // integral of U over [a, b], b <= calls * dt
        {
            double sum = 0.0;
            if (a < 0.0) { sum += U0 * (std::min(b, 0.0) - a); a = 0.0; }
            for (int k = 0; k < calls && a < b; ++k)
            {
                const double lo = std::max(a, k * dt), hi = std::min(b, (k + 1) * dt);
                if (hi > lo) sum += U_of[k] * (hi - lo);
            }
            return sum;
        };
        const std::vector<std::uint8_t>& valid = net.dem.get_mask();
        std::vector<double> z0(net.chi.size(), 0.0);
        for (std::size_t i = 0; i < z0.size(); ++i) if (valid[i]) z0[i] = U0 * net.chi[i];
        double cmax = 0.0;
        for (std::size_t i = 0; i < z0.size(); ++i) if (net.dchi[i] > 0.0) cmax = std::max(cmax, dt / net.dchi[i]);
        auto rmse_of = [&](const std::function<void(std::vector<double>&, double)>& step)
        {
            std::vector<double> z = z0;
            for (int k = 0; k < calls; ++k) step(z, U_of[k]);
            const double T = calls * dt;
            double ss = 0.0; int cnt = 0;
            for (std::size_t i = 0; i < z.size(); ++i)
                if (valid[i]) { const double e = z[i] - integral(T - net.chi[i], T); ss += e * e; ++cnt; }
            return std::sqrt(ss / cnt);
        };
        const double r_tvd = rmse_of([&](std::vector<double>& z, double U) { (void)tvd_step(net, z, dt, U, 1.0, flux_limiter::van_leer); });
        const double r_up  = rmse_of([&](std::vector<double>& z, double U) { (void)tvd_step(net, z, dt, U, 1.0, flux_limiter::upwind); });
        const double r_imp = rmse_of([&](std::vector<double>& z, double U) { implicit_step(net, z, dt, U, 1.0); });
        check(r_tvd < r_up && r_up < r_imp,
              "RMSE: tvd " + num(r_tvd) + " < upwind " + num(r_up) + " < implicit " + num(r_imp)
              + " m (max C per call " + num(cmax) + ")");
        check(r_tvd < 0.5 * r_imp, "tvd error is " + num(r_tvd / r_imp) + " of implicit's");
    }

    std::cout << "-- N4: a step in uplift at n = 1.5 (shock) and n = 0.7 (fan), on the network --\n";
    for (const double n_in : {1.5, 0.7})
    {
        const double n = static_cast<double>(static_cast<float>(n_in));
        const network net = red_noise_uniform(n, 0.05);
        const double U1 = 2e-4, U2 = 8e-4;
        const double s1 = std::pow(U1, 1.0 / n), s2 = std::pow(U2, 1.0 / n);
        const std::vector<std::uint8_t>& valid = net.dem.get_mask();
        std::vector<double> z(net.chi.size(), 0.0);
        double chimax = 0.0;
        for (std::size_t i = 0; i < z.size(); ++i) if (valid[i]) { z[i] = s1 * net.chi[i]; chimax = std::max(chimax, net.chi[i]); }
        // Characteristic speeds lambda = n s^(n-1) in chi per yr. Run until the
        // front has crossed half the network.
        const double l1 = n * std::pow(s1, n - 1.0), l2 = n * std::pow(s2, n - 1.0);
        const double shock = (U2 - U1) / (s2 - s1);
        const double front = n > 1.0 ? shock : l2;                       // the slower end
        const double T = 0.5 * chimax / std::max(front, n > 1.0 ? shock : l1);
        const int calls = 20;
        for (int k = 0; k < calls; ++k) (void)tvd_step(net, z, T / calls, U2, n, flux_limiter::van_leer);
        // Exact in chi (Hamilton-Jacobi z_t + s^n = U2): a shock at chi = shock T for
        // n > 1; for n < 1 a fan between l2 T and l1 T where n s^(n-1) = chi / T.
        auto exact = [&](double chi)
        {
            if (n > 1.0) return chi < shock * T ? s2 * chi : s1 * chi + (U2 - U1) * T;
            const double a = l2 * T, b = l1 * T;
            if (chi <= a) return s2 * chi;
            const double hi = std::min(chi, b);
            // integral of s(x) = (x / (n T))^(1/(n-1)) from a to hi, analytic
            const double p = n / (n - 1.0);
            auto F = [&](double x) { return (n * T) * std::pow(x / (n * T), p) / p; };
            const double z_hi = s2 * a + F(hi) - F(a);
            return chi <= b ? z_hi : z_hi + s1 * (chi - b);
        };
        double ss = 0.0, err_far = 0.0, scale = 0.0, dmax = 0.0; int cnt = 0;
        for (std::size_t i = 0; i < z.size(); ++i) if (net.dchi[i] > 0.0) dmax = std::max(dmax, net.dchi[i]);
        const double lo = n > 1.0 ? shock * T : l2 * T, hi = n > 1.0 ? shock * T : l1 * T;
        for (std::size_t i = 0; i < z.size(); ++i)
        {
            if (!valid[i]) continue;
            const double e = z[i] - exact(net.chi[i]);
            ss += e * e; ++cnt; scale = std::max(scale, std::fabs(exact(net.chi[i])));
            if (net.chi[i] < lo - 12.0 * dmax || net.chi[i] > hi + 12.0 * dmax) err_far = std::max(err_far, std::fabs(e));
        }
        const double rmse = std::sqrt(ss / cnt);
        // Away from the shock or fan, to 1e-5 of relief: the fan's edges are weak
        // discontinuities (a jump in curvature), where the limiter is first order and
        // its smearing reaches beyond 12 links (2e-6 of relief measured at n = 0.7).
        check(err_far < 1e-5 * scale, "n = " + num(n_in) + ": exact away from the " + (n > 1.0 ? "shock" : "fan")
              + " (" + num(err_far) + " m, " + num(err_far / scale) + " of relief)");
        check(rmse < 0.01 * scale, "n = " + num(n_in) + ": RMSE " + num(rmse) + " m against relief " + num(scale) + " m");
    }

    std::cout << "-- N5: the thread count does not change a bit, on the network --\n";
    for (const double n : {1.0, 1.5})
    {
        const network net = red_noise(n, 2e-4);
        const std::vector<std::uint8_t>& valid = net.dem.get_mask();
        std::vector<double> base(net.chi.size(), 0.0);
        for (std::size_t i = 0; i < base.size(); ++i)
            if (valid[i]) base[i] = 2e-2 * net.chi[i] / (1.0 + 1e-4 * net.chi[i]) + 0.01 * std::sin(0.7 * double(i));
        std::vector<std::vector<double>> out;
        for (const int threads : {1, 2, 3, 4, 7, 0})
        {
            std::vector<double> z = base;
            for (int k = 0; k < 5; ++k) (void)tvd_step(net, z, 2000.0, 5e-4, n, flux_limiter::van_leer, threads);
            out.push_back(z);
        }
        bool same = true;
        for (const auto& v : out) same = same && v == out[0];
        check(same, "n = " + num(n) + ": 1, 2, 3, 4, 7 and all threads give identical bytes");
    }

    std::cout << "\n" << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}
} // namespace

int main(int argc, char** argv)
{
    if (argc > 2 && std::string(argv[1]) == "--suite" && std::string(argv[2]) == "network")
        return network_suite();
    std::cout << "=== Explicit D8 river incision ===\n";

    std::cout << "-- W0: the fluvial Courant number --\n";
    {
        const lsdtt_raster_cpu dem = plane();
        const lsdtt_flowinfo flow = d8(dem);
        // The cell just above the outlet row drains NR - 1 cells: specific area
        // a = (NR - 1) dx. Every interior cell erodes.
        const double K = 1.5e-2, m = 0.5, dt = 100.0;   // C_max about 3 at n = 1
        const double a_max = (NR - 1) * DX;
        for (const double n : {1.0, 2.0, 0.7})
        {
            const lsdtt_fluvial_courant_report rep = compute_d8_fluvial_courant(
                dem, flow, static_cast<float>(K), static_cast<float>(m), static_cast<float>(n),
                static_cast<float>(dt), 0.0f, true, 1e-4f, 1, BC);
            const double exact = n * K * std::pow(a_max, m) * std::pow(S, n - 1.0) * dt / DX;
            check(std::fabs(rep.max_courant_number - exact) < 1e-6 * exact,
                  "n = " + num(n) + ": max C = " + num(rep.max_courant_number) + ", exact " + num(exact));
            check(rep.n_incising_cells == (NR - 1) * NC,
                  "n = " + num(n) + ": every non-outlet cell incises (" + num(rep.n_incising_cells) + ")");
            // C exceeds 1 where n K a^m S^(n-1) dt / dx > 1: a > (dx / (n K S^(n-1) dt))^(1/m).
            const double a_one = std::pow(DX / (n * K * std::pow(S, n - 1.0) * dt), 1.0 / m);
            std::int64_t expect = 0;
            for (int r = 0; r < NR - 1; ++r)
                if ((r + 1) * DX > a_one) expect += NC;
            check(rep.n_courant_above_one == expect,
                  "n = " + num(n) + ": cells with C > 1: " + num(rep.n_courant_above_one) + ", expected " + num(expect));
        }
        // The threshold removes cells exactly as the kernel's does.
        const lsdtt_fluvial_courant_report thr = compute_d8_fluvial_courant(
            dem, flow, 2e-4f, 0.5f, 1.0f, 100.0f, static_cast<float>(20.5 * DX), true, 1e-4f, 1, BC);
        check(thr.n_incising_cells == (NR - 1 - 20) * NC, "the incision threshold removes the upper 20 rows");

        // run_lem_step reports it, and the implicit step itself is unchanged.
        lsdtt_lem_options o;
        o.erodibility = 2e-4f; o.m_exponent = 0.5f; o.n_exponent = 1.0f; o.timestep = 100.0f;
        o.enable_uplift = false; o.enable_hillslope_transport = false;
        o.boundary_conditions = BC; o.n_threads = 1;
        const auto flats = build_boundary_flats(dem, BC);
        const auto [z1, stats] = run_lem_step(dem, o, flats);
        check(std::fabs(stats.fluvial_max_courant_number - 2e-4 * std::sqrt(a_max) * 100.0 / DX) < 1e-6,
              "run_lem_step reports max C = " + num(stats.fluvial_max_courant_number));
        lsdtt_raster_cpu direct = compute_d8_stream_power_incision(
            dem, flow, 2e-4f, 0.5f, 1.0f, 100.0f, 0.0f, true, o.slope_clamp, 1, BC);
        for (std::int64_t f : flats) direct.get_data()[static_cast<std::size_t>(f)] = dem.get_data()[static_cast<std::size_t>(f)];
        check(std::memcmp(z1.get_data().data(), direct.get_data().data(), z1.get_data().size() * sizeof(float)) == 0,
              "the implicit step is bitwise the direct kernel call");
        lsdtt_lem_options off = o;
        off.enable_d8_fluvial_erosion = false;
        check(run_lem_step(dem, off, flats).second.fluvial_max_courant_number == 0.0,
              "no fluvial step, no Courant number");
    }

    // -------------------------------------------------------------------------
    // A one-row channel draining west to an open edge, with K chosen per cell so
    // that K a^m = c everywhere: dchi = dx c^(-1/n) is uniform.
    // -------------------------------------------------------------------------
    struct line
    {
        int N;
        double dx, c, n;
        lsdtt_raster_cpu dem;      // routing surface: rises steadily away from the outlet
        std::vector<float> K;
        std::vector<double> chi;   // chi of each cell, exactly as the kernel builds it
        std::vector<double> z;     // start state
    };
    // K a^m = c on every cell (to float precision); chi is accumulated from the
    // kernel's own dchi = dx (K a^m)^(-1/n), so profiles in chi are exact for it.
    // n is used as the kernel sees it: (double)(float)n.
    auto make_line = [](int N, double dx, double c, double n_in, const std::function<double(double, int)>& profile)
    {
        const double n = static_cast<double>(static_cast<float>(n_in));
        std::vector<float> zr(N);
        for (int j = 0; j < N; ++j) zr[j] = static_cast<float>(j);
        line L{N, dx, c, n, raster(1, N, dx, zr), {}, std::vector<double>(N, 0.0), std::vector<double>(N, 0.0)};
        lsdtt_flowinfo_options o;
        o.boundary_conditions = "nnno";
        o.allow_pits_as_outlets = true;
        lsdtt_flowinfo f(L.dem.get_data_array(), L.dem.get_mask_array(), L.dem.get_meta(), o);
        const std::vector<double> A = compute_d8_stream_power_drainage_area(L.dem, f, 1, "nnno");
        L.K.resize(N);
        for (int j = 0; j < N; ++j)
            L.K[j] = static_cast<float>(c / std::sqrt(A[j] / dx));   // m = 0.5, specific area
        for (int j = 1; j < N; ++j)
        {
            const double kam = static_cast<double>(L.K[j]) * std::pow(A[j] / dx, 0.5);
            L.chi[j] = L.chi[j - 1] + dx * std::pow(kam, -1.0 / n);
        }
        for (int j = 0; j < N; ++j) L.z[j] = profile(L.chi[j], j);
        return L;
    };
    auto line_flow = [](const line& L)
    {
        lsdtt_flowinfo_options o;
        o.boundary_conditions = "nnno";
        o.allow_pits_as_outlets = true;
        return lsdtt_flowinfo(L.dem.get_data_array(), L.dem.get_mask_array(), L.dem.get_meta(), o);
    };
    // One TVD call of length dt on the line, from state z, with uniform forcing U.
    auto tvd_call = [](const line& L, const lsdtt_flowinfo& f, std::vector<double>& z, double dt, double U,
                       flux_limiter lim, double safety = 0.9, int threads = 1)
    {
        std::vector<double> rate(L.N, U);
        rate[0] = 0.0;                                       // the outlet is fixed
        lsdtt_stream_power_tvd_options o;
        o.cfl_safety = safety; o.limiter = lim; o.n_threads = threads;
        return compute_d8_stream_power_incision_tvd(
            z, L.dem, f, 1.0f, 0.5f, static_cast<float>(L.n), dt, 0.0f, true, 1e-9f, 1, "nnno",
            L.K, false, 1.0f, rate, {}, o);
    };
    // Width and position of a slope break: the spread of |S_{j+1} - S_j| in cells.
    auto break_moments = [](const std::vector<double>& z, double dx, double& centre, double& sd)
    {
        double w = 0.0, mu = 0.0, m2 = 0.0;
        for (std::size_t j = 1; j + 1 < z.size(); ++j)
        {
            const double jump = std::fabs((z[j + 1] - z[j]) - (z[j] - z[j - 1])) / dx;
            w += jump; mu += jump * j; m2 += jump * double(j) * j;
        }
        centre = mu / w;
        sd = std::sqrt(std::max(0.0, m2 / w - centre * centre));
    };

    std::cout << "-- W1: a slope break travels at c, n = 1 (C = 10 per call) --\n";
    {
        // The break starts sharp at chi = T0 (40 cells up), so the boundary does not
        // cut its early spread: exact profile at time t is U2 chi below chi = t and
        // U1 chi + (U2 - U1) t above.
        constexpr int N = 440;
        const double dx = 10.0, c = 0.1, U1 = 1e-4, U2 = 5e-4, dchi = dx / c, T0 = 40.0 * dchi;
        auto exact = [&](double chi, double t) { return chi < t ? U2 * chi : U1 * chi + (U2 - U1) * t; };
        const line L = make_line(N, dx, c, 1.0, [&](double chi, int) { return exact(chi, T0); });
        const lsdtt_flowinfo f = line_flow(L);
        const double dt = 10.0 * dchi;            // C = 10
        const flux_limiter lims[] = {flux_limiter::van_leer, flux_limiter::minmod, flux_limiter::mc,
                                     flux_limiter::superbee, flux_limiter::upwind};
        for (const flux_limiter lim : lims)
        {
            std::vector<double> z = L.z;
            double centre[2] = {0.0, 0.0}, sd[2] = {1.0, 1.0};
            lsdtt_stream_power_tvd_result r{};
            for (int k = 1; k <= 20; ++k)
            {
                r = tvd_call(L, f, z, dt, U2, lim);
                if (k == 10) break_moments(z, dx, centre[0], sd[0]);
            }
            break_moments(z, dx, centre[1], sd[1]);
            const double growth = std::log(sd[1] / sd[0]) / std::log(2.0);
            const std::string name = name_of(lim);
            check(std::fabs(centre[0] - 140.0) < 4.0 && std::fabs(centre[1] - 240.0) < 4.0,
                  name + ": break at " + num(centre[0]) + " and " + num(centre[1]) + " cells (exact 140, 240)");
            if (lim == flux_limiter::upwind)
            {
                // First-order upwind: variance (1 - nu) X cells^2, exactly, for constant c.
                const double nu = (dt / r.n_substeps) / dchi;
                const double ratio = sd[1] * sd[1] / ((1.0 - nu) * 200.0);
                check(std::fabs(ratio - 1.0) < 0.03, "upwind: variance / (1 - nu) X = " + num(ratio)
                      + " (nu " + num(nu) + ", width " + num(sd[1]) + " cells at X = 200)");
            }
            else
                check(growth < 0.4 && sd[1] < 5.0, name + ": width " + num(sd[0]) + " -> " + num(sd[1])
                      + " cells, growth exponent " + num(growth) + " (first order: 0.5)");
            // the reach below the break is the new steady state, the reach above unchanged
            // Away from the break (more than 12 widths) the profile is exact.
            const double T = T0 + 20.0 * dt;
            double err = 0.0;
            for (int j = 1; j < N - 1; ++j)
                if (std::fabs(j - 240.0) > 12.0 * std::max(sd[1], 1.0))
                    err = std::max(err, std::fabs(z[j] - exact(L.chi[j], T)));
            check(err < 1e-10, name + ": away from the break the profile is exact (" + num(err) + " m)");
            if (lim == flux_limiter::van_leer)
                check(r.n_substeps == 12 && std::fabs(r.max_courant_number_at_dt - 10.0) < 1e-5,
                      "12 substeps for C = 10 at safety 0.9, and C reported as " + num(r.max_courant_number_at_dt));
        }

        // The implicit kernel on the same line: variance (1 + C) X, exactly (C = 10).
        std::vector<float> zf(L.z.begin(), L.z.end());
        lsdtt_raster_cpu zr = raster(1, N, dx, zf);
        for (int k = 0; k < 20; ++k)
        {
            for (int j = 1; j < N; ++j) zr.get_data()[j] += static_cast<float>(U2 * dt);
            zr = compute_d8_stream_power_incision(zr, f, 1.0f, 0.5f, 1.0f, static_cast<float>(dt), 0.0f,
                                                  true, 1e-9f, 1, "nnno", L.K);
        }
        std::vector<double> zi(zr.get_data().begin(), zr.get_data().end());
        double ci, si, c0, s0;
        break_moments(L.z, dx, c0, s0);
        break_moments(zi, dx, ci, si);
        check(std::fabs((si * si - s0 * s0) / (11.0 * 200.0) - 1.0) < 0.03,
              "implicit, C = 10: variance gained / (1 + C) X = " + num((si * si - s0 * s0) / 2200.0)
              + " (width " + num(si) + " cells, break at " + num(ci) + ")");
    }

    std::cout << "-- W2: no pits, a gentle reach above a fixed outlet, n = 0.7, 1, 1.5, base level 0 and 1000 m --\n";
    for (const double base : {0.0, 1000.0})
    for (const double n : {0.7, 1.0, 1.5})
    {
        constexpr int N = 120;
        const double dx = 10.0, c = 0.05;
        std::vector<double> z0(N, 0.0);
        for (int j = 1; j < N; ++j)
            z0[j] = z0[j - 1] + dx * (j < 20 ? 1e-3 : (j < 60 ? 0.3 : (j < 61 ? 2.0 : 0.05)));
        const line L = make_line(N, dx, c, n, [&](double, int j) { return base + z0[j]; });
        const lsdtt_flowinfo f = line_flow(L);
        std::vector<double> z = L.z;
        bool monotone = true, finite = true;
        std::int64_t clamps = 0;
        for (int k = 0; k < 200; ++k)
        {
            const auto r = tvd_call(L, f, z, 50.0, 0.0, flux_limiter::van_leer);
            clamps += r.n_no_deposition_clamps;
            for (int j = 1; j < N; ++j) { monotone = monotone && z[j] >= z[j - 1]; finite = finite && std::isfinite(z[j]); }
        }
        check(monotone && finite, "base " + num(base) + " m, n = " + num(n) + ": every link still falls toward the outlet after 200 calls"
              + " (no-deposition clamps " + num(static_cast<double>(clamps)) + ")");
    }

    std::cout << "-- W3: the steady state is a fixed point (double, fixed outlets) --\n";
    {
        // A 2-D network: a plane with noise, routed by D8 (diagonal links included).
        constexpr int R = 30, C2 = 24;
        std::vector<float> zf(R * C2);
        for (int r = 0; r < R; ++r)
            for (int c = 0; c < C2; ++c)
                zf[static_cast<std::size_t>(r) * C2 + c] = static_cast<float>(
                    0.04 * 10.0 * (R - 1 - r) + 1.5 * std::sin(0.37 * c) * std::sin(0.23 * r) + 0.3 * std::sin(1.7 * c + 0.9 * r));
        const lsdtt_raster_cpu dem = raster(R, C2, 10.0, zf);
        lsdtt_flowinfo_options o;
        o.boundary_conditions = "nnon";
        o.allow_pits_as_outlets = true;
        o.interior_nodata_is_outlet = true;
        const lsdtt_flowinfo f(dem.get_data_array(), dem.get_mask_array(), dem.get_meta(), o);
        const std::vector<double> A = compute_d8_stream_power_drainage_area(dem, f, 1, "nnon");
        std::vector<float> Kf(R * C2);
        for (std::size_t i = 0; i < Kf.size(); ++i) Kf[i] = static_cast<float>(2e-4 * (1.0 + 0.5 * std::sin(0.3 * double(i))));
        const double U = 4e-4;
        for (const double n_in : {1.0, 1.5, 0.7})
        {
            const double n = static_cast<double>(static_cast<float>(n_in));   // as the kernel sees it
            // z_c = z_d + U^(1/n) dchi_d, built from the outlets up.
            std::vector<double> z(R * C2, 0.0);
            const auto& topo = f.topological_order();
            for (std::size_t q = topo.size(); q-- > 0;)
            {
                const std::int64_t i = topo[q];
                if (f.is_outlet_unchecked(i)) continue;
                const std::int64_t d = f.receiver_of_unchecked(i);
                const double L = (f.receiver_dir_of_unchecked(i) & 1u) ? 10.0 * std::sqrt(2.0) : 10.0;
                const double kam = static_cast<double>(Kf[static_cast<std::size_t>(i)]) * std::pow(A[static_cast<std::size_t>(i)] / 10.0, 0.5);
                z[static_cast<std::size_t>(i)] = z[static_cast<std::size_t>(d)] + std::pow(U, 1.0 / n) * L * std::pow(kam, -1.0 / n);
            }
            const std::vector<double> z_steady = z;
            double relief = 0.0;
            for (double v : z) relief = std::max(relief, v);
            std::vector<double> rate(R * C2, U);
            std::vector<std::int64_t> fixed;
            for (std::int64_t i = 0; i < R * C2; ++i)
                if (f.is_outlet_unchecked(i)) { rate[static_cast<std::size_t>(i)] = 0.0; fixed.push_back(i); }
            lsdtt_stream_power_tvd_options to;
            to.n_threads = 1;
            const auto r = compute_d8_stream_power_incision_tvd(
                z, dem, f, 1.0f, 0.5f, static_cast<float>(n), 500.0, 0.0f, true, 1e-6f, 1, "nnon",
                Kf, false, 1.0f, rate, fixed, to);
            double worst = 0.0;
            for (std::size_t i = 0; i < z.size(); ++i) worst = std::max(worst, std::fabs(z[i] - z_steady[i]));
            check(worst <= 1e-11 * relief, "n = " + num(n) + ": max |dz| after 500 yr = " + num(worst)
                  + " m (relief " + num(relief) + " m, " + num(static_cast<double>(r.n_substeps)) + " substeps)");
        }
    }

    std::cout << "-- W4: refusals, and the thread count does not change a bit --\n";
    {
        const line L = make_line(60, 10.0, 0.08, 1.5,
            [](double, int j) { return j == 0 ? 0.0 : 0.02 * 10.0 * j + 0.3 * std::sin(0.8 * j); });
        const lsdtt_flowinfo f = line_flow(L);
        bool threw = false;
        try { std::vector<double> z = L.z; (void)tvd_call(L, f, z, 100.0, 0.0, flux_limiter::van_leer, 1.5); }
        catch (const std::invalid_argument&) { threw = true; }
        check(threw, "cfl_safety 1.5 is refused");
        // A step that would need more than 1e7 substeps stops with a message
        // instead of overflowing the substep count.
        bool too_many = false;
        try { std::vector<double> z = L.z; (void)tvd_call(L, f, z, 1e13, 0.0, flux_limiter::van_leer); }
        catch (const std::runtime_error& e) { too_many = std::string(e.what()).find("substeps") != std::string::npos; }
        check(too_many, "a step needing more than 1e7 substeps is refused, with a message");
        std::vector<double> z1 = L.z, z4 = L.z, z3 = L.z;
        (void)tvd_call(L, f, z1, 400.0, 1e-4, flux_limiter::van_leer, 0.9, 1);
        (void)tvd_call(L, f, z4, 400.0, 1e-4, flux_limiter::van_leer, 0.9, 4);
        (void)tvd_call(L, f, z3, 400.0, 1e-4, flux_limiter::van_leer, 0.9, 3);
        check(z1 == z4 && z1 == z3, "1, 3 and 4 threads give identical bytes");
    }

    std::cout << "-- W5: run_lem_step with fluvial_incision_algorithm_choice tvd --\n";
    {
        const lsdtt_raster_cpu dem = plane();
        const lsdtt_flowinfo flow = d8(dem);
        lsdtt_lem_options o;
        o.erodibility = 1.5e-2f; o.m_exponent = 0.5f; o.n_exponent = 1.0f; o.timestep = 100.0f;
        o.uplift_rate = 1e-3f; o.enable_uplift = true; o.enable_hillslope_transport = false;
        o.baselevel_fall_rate = 2e-4f;
        o.boundary_conditions = BC; o.n_threads = 1;
        o.fluvial_incision_algorithm_choice = fluvial_incision_algorithm::tvd;
        o.fluvial_flux_limiter = flux_limiter::minmod;
        o.fluvial_cfl_safety = 0.8;
        const auto flats = build_boundary_flats(dem, BC);
        const auto [z1, stats] = run_lem_step(dem, o, flats);

        // The same step by hand: forcing U everywhere, minus the fall on base level.
        // The options hold floats; the LEM widens them, as here.
        std::vector<double> rate(NR * NC, static_cast<double>(1e-3f));
        for (std::int64_t f : flats) rate[static_cast<std::size_t>(f)] = -static_cast<double>(2e-4f);
        std::vector<double> z(dem.get_data().begin(), dem.get_data().end());
        lsdtt_stream_power_tvd_options to;
        to.cfl_safety = 0.8; to.limiter = flux_limiter::minmod; to.n_threads = 1;
        const auto r = compute_d8_stream_power_incision_tvd(
            z, dem, flow, 1.5e-2f, 0.5f, 1.0f, 100.0, 0.0f, true, o.slope_clamp, 1, BC,
            {}, false, 1.0f, rate, flats, to);
        bool same = true;
        for (std::size_t i = 0; i < z.size(); ++i)
            same = same && z1.get_data()[i] == static_cast<float>(z[i]);
        check(same, "the LEM step is the kernel with uplift and base-level fall as rates");
        check(stats.fluvial_n_substeps == r.n_substeps && r.n_substeps == 4
              && stats.fluvial_max_courant_number == r.max_courant_number_at_dt
              && stats.fluvial_courant_above_one == r.n_courant_above_one,
              "the step stats carry " + num(stats.fluvial_n_substeps) + " substeps and C = "
              + num(stats.fluvial_max_courant_number));
        lsdtt_lem_options dinf = o;
        dinf.enable_d8_fluvial_erosion = false;
        dinf.enable_dinf_fluvial_erosion = true;
        bool threw = false;
        try { (void)run_lem_step(dem, dinf, flats); } catch (const std::invalid_argument&) { threw = true; }
        check(threw, "tvd with D-infinity routing is refused");
    }

    std::cout << "\n" << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}
