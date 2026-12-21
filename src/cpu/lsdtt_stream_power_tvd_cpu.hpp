// lsdtt_stream_power_tvd_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Explicit river incision on the D8 tree, and the Courant number of the fluvial
// step.
//
// Stream-power incision z_t = U - K w a^m S^n is a kinematic wave that carries
// slope breaks (knickpoints) upstream at the celerity c = n K w a^m S^(n-1)
// (horizontal metres per year). The implicit Braun & Willett (2013) sweep is
// stable at any timestep, but first-order upwind in space and backward Euler in
// time: a slope break spreads to a width sigma = sqrt(dx (1 + C) X) after
// travelling a distance X, where C = c dt / L is the Courant number of the step
// on a link of length L. The Courant number therefore says how much the implicit
// step smears knickpoints, and how many substeps an explicit scheme needs.

#pragma once

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "lsdtt_flowinfo_cpu.hpp"
#include "lsdtt_raster_cpu.hpp"
#include "../utils/lsdtt_flux_limiters.hpp"

namespace lsdtt
{

struct lsdtt_fluvial_courant_report
{
    // max over incising cells of C = c dt / L, with c = n K w a^m S^(n-1) and L the
    // D8 link length (dx, or dx sqrt 2 on a diagonal). For n = 1 it does not depend
    // on the surface.
    double       max_courant_number = 0.0;
    // Cells the fluvial step erodes: valid, not an outlet, above the incision
    // threshold, with a receiver below them.
    std::int64_t n_incising_cells   = 0;
    // Of those, the cells with C > 1.
    std::int64_t n_courant_above_one = 0;
};

// The Courant number of one D8 stream-power step of length dt on `dem`, with the
// same parameters, drainage area, threshold and erodibility as
// compute_d8_stream_power_incision. For n < 1, slopes below slope_clamp are taken
// as slope_clamp (S^(n-1) is unbounded at S = 0).
lsdtt_fluvial_courant_report compute_d8_fluvial_courant(
    const lsdtt_raster_cpu&   dem,
    const lsdtt_flowinfo&     flow,
    float K,
    float m,
    float n,
    float dt,
    float incision_threshold_area,
    bool  divide_area_by_dx,
    float slope_clamp,
    int   drainage_area_moving_average_kernel_size_pixels = 1,
    const std::string& boundary_conditions = "",
    const std::vector<float>& erodibility_field = {},
    bool multiply_stream_power_term_by_w_over_dx = false,
    float channel_width_w = 1.0f,
    const std::vector<double>* drainage_area = nullptr,    // as for the D8 kernel
    int n_threads = 0);                                     // 0 = OpenMP default

// -----------------------------------------------------------------------------
// The explicit TVD scheme (Campforts, Schwanghart & Govers 2017, ESurf 5:47), in
// the erodibility-weighted chi coordinate.
//
// Each incising cell c drains to its D8 receiver d along a link of length L (dx or
// dx sqrt 2). With kam_c = K_c w a_c^m (as in the implicit kernel),
//   dchi_d = L kam_c^(-1/n),   sigma_d = (z_c - z_d) / dchi_d,
// and the stream-power law becomes z_t = U - sigma^n. The implicit kernel's steady
// state, z_c - z_d = U^(1/n) dchi_d, is linear in chi through junctions, diagonal
// links and erodibility contacts alike, so under uniform U it is an exact fixed
// point of this scheme for any limiter and substep.
//
// One substep of length h, with every value read from the substep's start:
//   nu_c    = lambda_c h / dchi_d,     lambda_c = n max(sigma_d, sigma_floor)^(n-1)
//   s_eff   = flux-limited Lax-Wendroff slope from sigma_dd (receiver's link),
//             sigma_d and sigma_u (the donor with the largest area, ties to the
//             smallest flat index), weighted for unequal links
//             (lsdtt_flux_limiters.hpp)
//   E_c     = s_eff max(s_eff, sigma_floor)^(n-1)  if s_eff > 0, else 0
//   z_c    <- z_c + f_c h - E_c h
// A cell with sigma_d <= 0 does not erode (as in the implicit kernel). A cell
// without a donor (a channel head) or whose receiver has no incising link (next to
// an outlet) takes the first-order slope. Cells that do not incise -- outlets,
// nodata, cells below the incision threshold, and fixed_cells -- move as
// z_start + f t throughout.
//
// The substep is the largest that divides the remaining time into equal parts
// with, at every incising cell,
//   n >= 1:  lambda h / dchi <= cfl_safety
//   n <  1:  2 max(sigma, sigma_floor)^(n-1) h / dchi <= cfl_safety
// The n < 1 bound keeps the scheme's Harten coefficient (nu / n) g^n, g <= 2,
// within [0, 1]; the plain Courant bound does not, and lets pits form. For n = 1
// the substep is fixed for the whole step; otherwise it is chosen again from the
// state at the start of every substep.
//
// sigma_floor = slope_clamp kam_c^(1/n): the slope floor in chi units.
// All substep values are max reductions and the update is Jacobi, so the result
// does not depend on the thread count, bit for bit.
// -----------------------------------------------------------------------------

// The fluvial incision scheme of the landscape model (fluvial_incision_algorithm_choice).
//   implicit  the Braun & Willett (2013) sweep: stable at any timestep, first order
//   tvd       the explicit scheme below, substepped within the timestep
enum class fluvial_incision_algorithm { implicit, tvd };

[[nodiscard]] inline fluvial_incision_algorithm parse_fluvial_incision_algorithm(const std::string& name)
{
    if (name == "implicit") return fluvial_incision_algorithm::implicit;
    if (name == "tvd")      return fluvial_incision_algorithm::tvd;
    throw std::invalid_argument("unknown fluvial_incision_algorithm_choice '" + name +
                                "': expected implicit or tvd");
}
[[nodiscard]] inline const char* name_of(fluvial_incision_algorithm a) noexcept
{
    return a == fluvial_incision_algorithm::tvd ? "tvd" : "implicit";
}

struct lsdtt_stream_power_tvd_options
{
    double       cfl_safety = 0.9;                       // (0, 1]
    flux_limiter limiter    = flux_limiter::van_leer;
    int          n_threads  = 0;                         // 0 = OpenMP default
};

struct lsdtt_stream_power_tvd_result
{
    int          n_substeps = 0;
    double       max_courant_number_at_dt = 0.0;  // max over incising cells of lambda dt / dchi, at the start
    std::int64_t n_incising_cells = 0;            // the cells the scheme updates
    std::int64_t n_first_order_cells = 0;         // of those, heads and cells next to an outlet
    std::int64_t n_no_deposition_clamps = 0;      // cell-substeps where sigma_d > 0 but s_eff <= 0
    std::int64_t n_courant_above_one = 0;         // incising cells with lambda dt / dchi > 1, at the start
};

// Advance `z` (double, flat raster order, the elevations at the start of the step)
// by dt, in place. `z_start` is the raster the flow was routed on; only its grid,
// mask and drainage area are used. Nodata cells are left as they are.
// forcing_rate: m/yr per cell (uplift, or minus the base-level fall rate on fixed
// pixels); empty means zero everywhere.
lsdtt_stream_power_tvd_result compute_d8_stream_power_incision_tvd(
    std::vector<double>&            z,
    const lsdtt_raster_cpu&         z_start,
    const lsdtt_flowinfo&           flow,
    float K,
    float m,
    float n,
    double dt,
    float incision_threshold_area,
    bool  divide_area_by_dx,
    float slope_clamp,
    int   drainage_area_moving_average_kernel_size_pixels,
    const std::string&              boundary_conditions,
    const std::vector<float>&       erodibility_field,
    bool  multiply_stream_power_term_by_w_over_dx,
    float channel_width_w,
    const std::vector<double>&      forcing_rate,
    const std::vector<std::int64_t>& fixed_cells,
    const lsdtt_stream_power_tvd_options& options,
    const std::vector<double>* drainage_area = nullptr);   // as for the D8 kernel

} // namespace lsdtt
