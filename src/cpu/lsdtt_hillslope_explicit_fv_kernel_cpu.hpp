// lsdtt_hillslope_explicit_fv_kernel_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

// =============================================================================
// The face-flux and rate kernel of the explicit finite-volume hillslope solver.
// Internal to lsdtt_hillslope_explicit_fv_cpu.
//
// Faces are classified once per call. A REGULAR face has its whole stencil (six
// cells) inside the grid and unmasked, and runs in a tight row loop. Every other
// active face (domain edges, masks, periodic wraps) resolves its neighbours with the
// shared lsdtt_hillslope_domain and then runs the same loop, on one face, so the
// fluxes do not depend on which path a face takes.
// =============================================================================

#ifndef LSDTT_HILLSLOPE_EXPLICIT_FV_KERNEL_CPU_HPP
#define LSDTT_HILLSLOPE_EXPLICIT_FV_KERNEL_CPU_HPP

#include <cstddef>
#include <cstdint>
#include <vector>

#include "lsdtt_hillslope_operator_cpu.hpp"

namespace lsdtt
{
namespace explicit_fv
{

// Dimensionless diffusivity multiplier and flux tangent at slope ratio r: Roering
// up to r_match, then continued with the tangent there.
double mobility(double r, double r_match);
double flux_tangent(double r, double r_match);

struct face_scan
{
    long active = 0;
    long r70 = 0;
    long r80 = 0;
    long r85 = 0;
    long r100 = 0;
    double max_r = 0.0;
    double max_tangent = 1.0;
};

// Constants of the flux law: 1/h, 1/Sc^2, D, r_match, and the mobility and its slope
// at r_match.
struct law { double ih, iSc2, D, match, mm, mp; };

// One stage of the RKL2 recurrence: Y_j = mu Y_{j-1} + nu Y_{j-2} + c Y_0 + mt L + gt L_0.
struct stage { double mu, nu, c, mt, gt; };

class kernel
{
public:
    // fixed: one byte per cell, non-zero for a cell that is not solved for (masked,
    // channel, or fixed edge). source_rate may be null. `dom` and its mask must
    // outlive the kernel.
    kernel(const lsdtt_hillslope_domain& dom, double cell_size, double D, double Sc,
           double r_match, double U, const double* source_rate,
           std::vector<std::uint8_t> fixed, int n_threads);

    // Face fluxes of z, into q_east and q_south (value at the cell west / north of
    // the face). Inactive faces are left untouched: they must hold zero. With
    // diagnostics, fills the counts of face_scan too; max_r and max_tangent always.
    face_scan fluxes(const double* z, double* q_east, double* q_south,
                     bool diagnostics) const;

    // out = z + dt * (source + divergence); a fixed cell moves at its source rate.
    // Returns the sum over solved cells of z + source * dt - out.
    double step(const double* z, const double* q_east, const double* q_south,
                double dt, double* out) const;

    // rate = source + divergence, for every cell.
    void rate(const double* q_east, const double* q_south, double* out) const;

    // One RKL2 stage in a single pass over the grid: y0 = k.mu y1 + k.nu y0 + k.c z
    // + k.mt L(y1) + k.gt l0. Fluxes are held for one row at a time, so a large grid
    // streams through the cache. Returns the largest flux tangent of y1.
    double stage_pass(const double* y1, double* y0, const double* z, const double* l0,
                      const stage& k) const;

    const std::vector<double>& source() const { return source_; }
    const std::vector<double>& solved() const { return solved_; }   // 1 solved, 0 fixed

private:
    struct run { int c0, c1; };
    struct row_buffers
    {
        explicit row_buffers(int nc) : ty(nc, 0.0), tx0(nc, 0.0), tx1(nc, 0.0) {}
        std::vector<double> ty, tx0, tx1;
        int tx1_row = -1;
    };
    template <bool Counted>
    double row_fluxes(const double* z, int r, double* q_east, double* q_south,
                      row_buffers& b, face_scan& counts) const;
    template <class Row>
    double for_rows(const double* q_east, const double* q_south, Row row) const;

    const lsdtt_hillslope_domain& dom_;
    law law_{};
    int n_threads_;
    bool periodic_ew_, periodic_ns_;
    std::vector<double> source_, solved_;
    // Per row: [offset[r], offset[r+1]) into the run and irregular-face lists.
    std::vector<run> east_runs_, south_runs_;
    std::vector<int> east_irregular_, south_irregular_;          // column
    std::vector<std::size_t> east_run_at_, south_run_at_, east_irr_at_, south_irr_at_;
};

} // namespace explicit_fv
} // namespace lsdtt

#endif
