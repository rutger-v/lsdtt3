// test_flux_limiters.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// The flux-limiter primitives (src/utils/lsdtt_flux_limiters.hpp):
//   F1  phi(r) against the closed forms;
//   F2  the division-free limited slope equals phi(b/a) a, and is finite at 0/0;
//   F3  the TVD property and the maximum principle on periodic advection, on a
//       uniform grid and on grids that alternate link lengths 1 : sqrt(2) and 1 : 2,
//       with the clipped weight;
//   F4  negative controls: unlimited Lax-Wendroff raises TV (not at nu = 1, where
//       it is an exact shift), and so does nu = 1.1;
//   F5  the weight restores second order on alternating link lengths, where the
//       unweighted stencil is first order.

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "lsdtt_flux_limiters.hpp"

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

const flux_limiter ALL[] = {flux_limiter::van_leer, flux_limiter::minmod, flux_limiter::mc,
                            flux_limiter::superbee, flux_limiter::upwind};
constexpr double PI = 3.14159265358979323846;

// A periodic 1-D grid: cell i sits at x[i]; its "downstream" (upwind) neighbour is
// i - 1, so z_t + z_x = 0 moves the profile toward +x. h[i] is the link (i-1) -> i.
struct grid
{
    std::vector<double> x, h;
    double length = 0.0;
};
grid make_grid(int n, double ratio)   // links alternate 1 and `ratio`
{
    grid g;
    g.h.resize(n);
    for (int i = 0; i < n; ++i) g.h[i] = (i % 2 == 0) ? 1.0 : ratio;
    double total = 0.0;
    for (double v : g.h) total += v;
    const double scale = 1.0 / total;     // unit period
    g.x.resize(n);
    double pos = 0.0;
    for (int i = 0; i < n; ++i) { g.h[i] *= scale; pos += g.h[i]; g.x[i] = pos; }
    g.length = 1.0;
    return g;
}

// One step of z_t + z_x = 0 with time step dt. `lw` replaces the limiter by
// unlimited Lax-Wendroff (phi = 1); `weighted` toggles the unequal-length weight.
std::vector<double> step(const grid& g, const std::vector<double>& z, double dt,
                         flux_limiter l, bool lw, bool weighted)
{
    const int n = static_cast<int>(z.size());
    std::vector<double> out(n);
    for (int i = 0; i < n; ++i)
    {
        const int d = (i - 1 + n) % n, dd = (i - 2 + n) % n, u = (i + 1) % n;
        const double hd = g.h[i], hdd = g.h[d], hu = g.h[u];
        const double s_d = (z[i] - z[d]) / hd, s_dd = (z[d] - z[dd]) / hdd, s_u = (z[u] - z[i]) / hu;
        const double nu = dt / hd;
        const double w = weighted ? flux_limiter_weight(hd, hu, nu) : 1.0;
        const double s_eff = lw ? s_d - 0.5 * (1.0 - nu) * w * (s_d - s_u)
                                : lw_limited_slope(s_d, s_dd, s_u, nu, w, l);
        out[i] = z[i] - dt * s_eff;
    }
    return out;
}
double tv(const std::vector<double>& z)
{
    double t = 0.0;
    for (std::size_t i = 0; i < z.size(); ++i) t += std::fabs(z[i] - z[(i + 1) % z.size()]);
    return t;
}
std::vector<double> square_plus_sine(const grid& g)
{
    std::vector<double> z(g.x.size());
    for (std::size_t i = 0; i < z.size(); ++i)
        z[i] = (g.x[i] > 0.2 && g.x[i] < 0.45 ? 1.0 : 0.0) + 0.3 * std::sin(2.0 * PI * g.x[i]);
    return z;
}
} // namespace

int main()
{
    std::cout << "=== Flux limiters ===\n";

    std::cout << "-- F1: phi(r) against the closed forms --\n";
    {
        const double rs[] = {-1.0, 0.0, 0.5, 1.0, 2.0, 10.0};
        const double vl[] = {0.0, 0.0, 2.0 / 3.0, 1.0, 4.0 / 3.0, 20.0 / 11.0};
        const double mm[] = {0.0, 0.0, 0.5, 1.0, 1.0, 1.0};
        const double mc[] = {0.0, 0.0, 0.75, 1.0, 1.5, 2.0};
        const double sb[] = {0.0, 0.0, 1.0, 1.0, 2.0, 2.0};
        bool ok = true;
        for (int k = 0; k < 6; ++k)
        {
            ok = ok && std::fabs(flux_limiter_phi(flux_limiter::van_leer, rs[k]) - vl[k]) < 1e-15
                    && flux_limiter_phi(flux_limiter::minmod, rs[k]) == mm[k]
                    && flux_limiter_phi(flux_limiter::mc, rs[k]) == mc[k]
                    && flux_limiter_phi(flux_limiter::superbee, rs[k]) == sb[k]
                    && flux_limiter_phi(flux_limiter::upwind, rs[k]) == 0.0;
        }
        check(ok, "van Leer, minmod, MC, superbee and upwind at r = -1, 0, 0.5, 1, 2, 10");
        bool sym = true;
        for (const flux_limiter l : ALL)
            for (double r : {0.3, 0.7, 1.5, 4.0})
                sym = sym && std::fabs(flux_limiter_phi(l, r) / r - flux_limiter_phi(l, 1.0 / r)) < 1e-14;
        check(sym, "every limiter is symmetric: phi(r)/r = phi(1/r)");
        bool names = true;
        for (const flux_limiter l : ALL) names = names && parse_flux_limiter(name_of(l)) == l;
        bool threw = false;
        try { (void)parse_flux_limiter("vanleer"); } catch (const std::invalid_argument&) { threw = true; }
        check(names && threw, "names round-trip, and an unknown name throws");
    }

    std::cout << "-- F2: the division-free limited slope --\n";
    {
        bool same = true, finite = true;
        const double as[] = {-2.0, -0.5, 0.3, 1.0, 3.0};
        const double bs[] = {-3.0, -1.0, 0.0, 0.2, 0.9, 4.0};
        for (const flux_limiter l : ALL)
        {
            for (double a : as)
                for (double b : bs)
                    same = same && std::fabs(flux_limited_slope(l, a, b) - flux_limiter_phi(l, b / a) * a) < 1e-14;
            finite = finite && flux_limited_slope(l, 0.0, 0.0) == 0.0
                            && std::isfinite(flux_limited_slope(l, 0.0, 2.0))
                            && std::isfinite(flux_limited_slope(l, 2.0, 0.0));
        }
        check(same, "equals phi(b/a) a for every limiter and finite a != 0");
        check(finite, "finite at 0/0 and s/0, and 0 at 0/0");
        // Slopes hundreds of orders of magnitude apart: the product would underflow.
        bool bounded = true;
        for (const flux_limiter l : ALL)
            for (const auto& ab : {std::pair<double, double>{8.7e-131, 2.9e-194}, {2.9e-194, 8.7e-131},
                                   {1e-300, 1e-10}, {-3e-200, -4e-150}})
            {
                const double v = flux_limited_slope(l, ab.first, ab.second);
                const double cap = 2.0 * std::min(std::fabs(ab.first), std::fabs(ab.second));
                bounded = bounded && std::fabs(v) <= cap * (1.0 + 1e-15) && (v == 0.0 || (v > 0.0) == (ab.first > 0.0));
            }
        check(bounded, "no underflow: |limited slope| <= 2 min(|a|, |b|) for slopes 1e-300 ... 1e-10 apart");
        check(lw_limited_slope(0.7, 0.7, 0.7, 0.4, 1.3, flux_limiter::van_leer) == 0.7,
              "on a uniform slope the correction vanishes, whatever the weight");
    }

    std::cout << "-- F3: TVD and the maximum principle on periodic advection --\n";
    for (double ratio : {1.0, std::sqrt(2.0), 2.0})
    {
        const grid g = make_grid(200, ratio);
        const double hmin = *std::min_element(g.h.begin(), g.h.end());
        for (const flux_limiter l : ALL)
        {
            bool tvd = true, bounded = true;
            double worst = 0.0;
            for (double nu : {0.1, 0.5, 0.9, 1.0})
            {
                std::vector<double> z = square_plus_sine(g);
                const double tv0 = tv(z);
                const double zmax = *std::max_element(z.begin(), z.end());
                const double zmin = *std::min_element(z.begin(), z.end());
                for (int k = 0; k < 200; ++k)
                {
                    const double before = tv(z);
                    z = step(g, z, nu * hmin, l, false, true);
                    const double after = tv(z);
                    worst = std::max(worst, (after - before) / tv0);
                    tvd = tvd && after <= before + 1e-12 * tv0;
                    for (double v : z) bounded = bounded && v <= zmax + 1e-12 && v >= zmin - 1e-12;
                }
            }
            check(tvd && bounded, std::string(name_of(l)) + ", link ratio " + num(ratio)
                  + ": TV never rises and no new extremum, nu = 0.1 ... 1 (largest TV rise "
                  + num(worst) + " of TV0)");
        }
    }

    std::cout << "-- F4: negative controls --\n";
    {
        const grid g = make_grid(200, 1.0);
        auto rises = [&](double nu, bool lw, flux_limiter l)
        {
            std::vector<double> z = square_plus_sine(g);
            const double tv0 = tv(z);
            for (int k = 0; k < 50; ++k) z = step(g, z, nu * g.h[0], l, lw, false);
            return tv(z) > tv0 * (1.0 + 1e-9);
        };
        check(rises(0.1, true, flux_limiter::van_leer) && rises(0.5, true, flux_limiter::van_leer)
              && rises(0.9, true, flux_limiter::van_leer),
              "unlimited Lax-Wendroff raises TV at nu = 0.1, 0.5, 0.9 (the test can fail)");
        check(!rises(1.0, true, flux_limiter::van_leer),
              "unlimited Lax-Wendroff at nu = 1 is an exact shift and does not");
        check(rises(1.1, false, flux_limiter::van_leer) && rises(1.1, false, flux_limiter::upwind),
              "nu = 1.1 raises TV, limited or not");
    }

    std::cout << "-- F5: the weight restores second order on alternating link lengths --\n";
    {
        // Smooth sine advected once round the period with unlimited Lax-Wendroff
        // (the limiter is not what is tested here), L1 error at two resolutions.
        auto error = [&](int n, double ratio, bool weighted)
        {
            const grid g = make_grid(n, ratio);
            const double hmin = *std::min_element(g.h.begin(), g.h.end());
            const int steps = static_cast<int>(std::ceil(0.5 / (0.8 * hmin)));
            const double dt = 0.5 / steps;
            std::vector<double> z(n);
            for (int i = 0; i < n; ++i) z[i] = std::sin(2.0 * PI * g.x[i]);
            for (int k = 0; k < steps; ++k) z = step(g, z, dt, flux_limiter::van_leer, true, weighted);
            double e = 0.0;
            for (int i = 0; i < n; ++i)
                e += g.h[i] * std::fabs(z[i] - std::sin(2.0 * PI * (g.x[i] - 0.5)));
            return e;
        };
        const double p_w = std::log2(error(200, std::sqrt(2.0), true) / error(400, std::sqrt(2.0), true));
        const double p_u = std::log2(error(200, std::sqrt(2.0), false) / error(400, std::sqrt(2.0), false));
        const double p_1 = std::log2(error(200, 1.0, true) / error(400, 1.0, true));
        check(p_1 > 1.9, "uniform links: order " + num(p_1));
        check(p_w > 1.8, "alternating 1 : sqrt(2), weighted: order " + num(p_w));
        check(p_u < 1.3, "alternating 1 : sqrt(2), unweighted: order " + num(p_u) + " (first order)");
    }

    std::cout << "\n" << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}
