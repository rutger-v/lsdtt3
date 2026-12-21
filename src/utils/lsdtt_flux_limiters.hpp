// lsdtt_flux_limiters.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Flux limiters for flux-limited (TVD) Lax-Wendroff advection, as pure numeric
// primitives. Used by the TVD river-incision kernel, which advects elevation
// upstream along a D8 tree (Campforts, Schwanghart & Govers 2017, ESurf 5:47).
//
// Sweby limiter functions phi(r) (Sweby 1984, SIAM J. Numer. Anal. 21:995):
//   van Leer  phi = (r + |r|) / (1 + |r|)
//   minmod    phi = max(0, min(1, r))
//   MC        phi = max(0, min(2r, (1 + r)/2, 2))
//   superbee  phi = max(0, min(2r, 1), min(r, 2))
//   upwind    phi = 0           (the scheme reduces to first-order upwind)
// All are symmetric, phi(r)/r = phi(1/r), and lie in the second-order TVD region.
//
// The stencil works on SLOPES, not elevation differences. Along a flow path with
// c the cell, d its receiver, dd the receiver's receiver and u the chosen donor,
//   s_d  = (z_c  - z_d ) / h_d,   s_dd = (z_d - z_dd) / h_dd,   s_u = (z_u - z_c) / h_u,
// where h is the link length in whatever coordinate the caller uses (chi in the
// incision kernel). The limited Lax-Wendroff slope is
//   s_eff = s_d - 1/2 (1 - nu) w [ phi(s_dd/s_d) s_d - phi(s_d/s_u) s_u ]
// and one forward-Euler step of z_t = -s is z_c <- z_c - dt * s_eff.
//
// The weight w corrects the second-order term for unequal link lengths (h_u != h_d,
// which D8 paths have at every cardinal/diagonal change). w = 2 h_d / (h_d + h_u)
// restores second order; clipping it at 1 / (1 - nu) keeps the scheme's Harten
// coefficient non-negative when h_d >> h_u.

#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace lsdtt
{

enum class flux_limiter { van_leer, minmod, mc, superbee, upwind };

[[nodiscard]] inline flux_limiter parse_flux_limiter(const std::string& name)
{
    if (name == "van_leer") return flux_limiter::van_leer;
    if (name == "minmod")   return flux_limiter::minmod;
    if (name == "mc")       return flux_limiter::mc;
    if (name == "superbee") return flux_limiter::superbee;
    if (name == "upwind")   return flux_limiter::upwind;
    throw std::invalid_argument("unknown flux limiter '" + name +
                                "': expected van_leer, minmod, mc, superbee or upwind");
}

[[nodiscard]] inline const char* name_of(flux_limiter l) noexcept
{
    switch (l)
    {
        case flux_limiter::van_leer: return "van_leer";
        case flux_limiter::minmod:   return "minmod";
        case flux_limiter::mc:       return "mc";
        case flux_limiter::superbee: return "superbee";
        case flux_limiter::upwind:   return "upwind";
    }
    return "unknown";
}

// phi(r). r may be any finite value; r = +inf gives the limit (2 for MC and
// superbee, 2 for van Leer, 1 for minmod).
[[nodiscard]] inline double flux_limiter_phi(flux_limiter l, double r) noexcept
{
    switch (l)
    {
        case flux_limiter::van_leer:
            if (std::isinf(r)) return r > 0.0 ? 2.0 : 0.0;
            return (r + std::fabs(r)) / (1.0 + std::fabs(r));
        case flux_limiter::minmod:
            return std::max(0.0, std::min(1.0, r));
        case flux_limiter::mc:
            return std::max(0.0, std::min({2.0 * r, 0.5 * (1.0 + r), 2.0}));
        case flux_limiter::superbee:
            return std::max({0.0, std::min(2.0 * r, 1.0), std::min(r, 2.0)});
        case flux_limiter::upwind:
            return 0.0;
    }
    return 0.0;
}

// phi(b / a) * a, without dividing by a: finite for every finite a and b, and 0
// when a = b = 0. It is the limited form of `a` given its neighbour `b`.
//
// No product a * b is ever formed. Slopes along a reach that is decaying to its
// base level can differ by hundreds of orders of magnitude (1e-131 next to
// 1e-194 occurs), and their product underflows into the subnormal range, where
// van Leer's 2ab / (a + b) came out at nearly 4b: twice its bound, enough to
// drive a cell below its receiver.
[[nodiscard]] inline double flux_limited_slope(flux_limiter l, double a, double b) noexcept
{
    if (l == flux_limiter::upwind) return 0.0;
    if (a == 0.0 || b == 0.0 || (a > 0.0) != (b > 0.0)) return 0.0;   // r <= 0: every limiter gives 0
    const double s = a > 0.0 ? 1.0 : -1.0;
    const double fa = std::fabs(a), fb = std::fabs(b);
    switch (l)
    {
        case flux_limiter::van_leer:
        {
            // 2 fa fb / (fa + fb) = 2 min * (max / (max + min)), with the ratio in [1/2, 1].
            const double lo = std::min(fa, fb), hi = std::max(fa, fb);
            return s * 2.0 * lo * (hi / (hi + lo));
        }
        case flux_limiter::minmod:   return s * std::min(fa, fb);
        case flux_limiter::mc:       return s * std::min({2.0 * fb, 0.5 * (fa + fb), 2.0 * fa});
        case flux_limiter::superbee: return s * std::max(std::min(2.0 * fb, fa), std::min(fb, 2.0 * fa));
        default:                     return 0.0;
    }
}

// The second-order weight for unequal link lengths, clipped (see header).
// h_d: link c -> d, h_u: link u -> c, nu: the cell's Courant number in [0, 1].
[[nodiscard]] inline double flux_limiter_weight(double h_d, double h_u, double nu) noexcept
{
    const double w = 2.0 * h_d / (h_d + h_u);
    return nu < 1.0 ? std::min(w, 1.0 / (1.0 - nu)) : w;
}

// The limited Lax-Wendroff slope s_eff (see header). Cells without a donor or
// without a second receiver take the first-order slope s_d; that is the caller's
// choice, not this function's.
[[nodiscard]] inline double lw_limited_slope(double s_d, double s_dd, double s_u,
                                             double nu, double w, flux_limiter l) noexcept
{
    return s_d - 0.5 * (1.0 - nu) * w
                 * (flux_limited_slope(l, s_d, s_dd) - flux_limited_slope(l, s_u, s_d));
}

} // namespace lsdtt
