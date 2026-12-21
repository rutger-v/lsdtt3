// lsdtt_hillslope_explicit_fv_kernel_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_hillslope_explicit_fv_kernel_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace lsdtt
{
namespace explicit_fv
{

double mobility(double r, double r_match)
{
    if (r <= r_match) return 1.0 / (1.0 - r * r);
    const double d = 1.0 - r_match * r_match;
    const double m = 1.0 / d;
    const double mp = 2.0 * r_match / (d * d);
    return m + mp * (r - r_match);
}

double flux_tangent(double r, double r_match)
{
    if (r <= r_match)
    {
        const double d = 1.0 - r * r;
        return (1.0 + r * r) / (d * d);
    }
    const double d = 1.0 - r_match * r_match;
    const double mp = 2.0 * r_match / (d * d);
    return mobility(r, r_match) + r * mp;
}

// Row loops, as plain functions so that the compiler can vectorise them. One
// division per face: the slope ratio is kept squared, and the few runs that go above
// r_match are done again with the continued law.
namespace
{

struct flux_counts { double max_r2; long n70, n80, n85, n100; };

// Fluxes of the faces [c0, c1) of one row. zn: elevation across the face; t0, t1:
// difference along the face at the two cells (twice the cell size times the slope).
template <bool Counted>
flux_counts flux_row(const double* zr, const double* zn, const double* t0, const double* t1,
                     double* q, int c0, int c1, const law& k)
{
    const double ih = k.ih, quarter_ih = 0.25 * k.ih, iSc2 = k.iSc2, mD = -k.D * k.ih;
    double m = 0.0;
    long n70 = 0, n80 = 0, n85 = 0, n100 = 0;
#ifdef _OPENMP
    #pragma omp simd reduction(max:m) reduction(+:n70,n80,n85,n100)
#endif
    for (int c = c0; c < c1; ++c)
    {
        const double dz = zn[c] - zr[c];
        const double sn = dz * ih;
        const double st = (t0[c] + t1[c]) * quarter_ih;
        const double r2 = (sn * sn + st * st) * iSc2;
        q[c] = mD * dz / (1.0 - r2);
        m = r2 > m ? r2 : m;
        if (Counted)
        {
            n70 += r2 >= 0.70 * 0.70 ? 1 : 0;
            n80 += r2 >= 0.80 * 0.80 ? 1 : 0;
            n85 += r2 >= 0.85 * 0.85 ? 1 : 0;
            n100 += r2 >= 1.0 ? 1 : 0;
        }
    }
    if (!(m <= k.match * k.match))
        for (int c = c0; c < c1; ++c)
        {
            const double dz = zn[c] - zr[c];
            const double st = (t0[c] + t1[c]) * quarter_ih;
            const double r2 = (dz * ih * (dz * ih) + st * st) * iSc2;
            if (r2 > k.match * k.match)
                q[c] = mD * dz * (k.mm + k.mp * (std::sqrt(r2) - k.match));
        }
    return {m, n70, n80, n85, n100};
}

void difference_row(const double* a, const double* b, double* out, int c0, int c1)
{
#ifdef _OPENMP
    #pragma omp simd
#endif
    for (int c = c0; c < c1; ++c) out[c] = a[c] - b[c];
}

double step_row(const double* z, const double* s, const double* w, const double* qw,
                const double* qe, const double* qn, const double* qs, double ih, double dt,
                double* o, int c0, int c1)
{
    double sum = 0.0;
#ifdef _OPENMP
    #pragma omp simd reduction(+:sum)
#endif
    for (int c = c0; c < c1; ++c)
    {
        const double div = (qw[c] - qe[c] + qn[c] - qs[c]) * ih;
        o[c] = z[c] + dt * (s[c] + w[c] * div);
        sum += w[c] * (z[c] + s[c] * dt - o[c]);
    }
    return sum;
}

void rate_row(const double* s, const double* w, const double* qw, const double* qe,
              const double* qn, const double* qs, double ih, double* o, int c0, int c1)
{
#ifdef _OPENMP
    #pragma omp simd
#endif
    for (int c = c0; c < c1; ++c)
        o[c] = s[c] + w[c] * ((qw[c] - qe[c] + qn[c] - qs[c]) * ih);
}

void stage_row(const double* y1, const double* z, const double* l0, const double* s,
               const double* w, const double* qw, const double* qe, const double* qn,
               const double* qs, double ih, const stage& k, double* y0, int c0, int c1)
{
    const double mu = k.mu, nu = k.nu, c = k.c, mt = k.mt, gt = k.gt;
#ifdef _OPENMP
    #pragma omp simd
#endif
    for (int i = c0; i < c1; ++i)
    {
        const double rate = s[i] + w[i] * ((qw[i] - qe[i] + qn[i] - qs[i]) * ih);
        y0[i] = mu * y1[i] + nu * y0[i] + c * z[i] + mt * rate + gt * l0[i];
    }
}

} // namespace

kernel::kernel(const lsdtt_hillslope_domain& dom, double cell_size, double D, double Sc,
               double r_match, double U, const double* source_rate,
               std::vector<std::uint8_t> fixed, int n_threads)
    : dom_(dom), n_threads_(n_threads),
      periodic_ew_(dom.bc_e == 'p' && dom.bc_w == 'p'),
      periodic_ns_(dom.bc_n == 'p' && dom.bc_s == 'p')
{
    const double md = 1.0 - r_match * r_match;
    law_ = {1.0 / cell_size, 1.0 / (Sc * Sc), D, r_match, 1.0 / md, 2.0 * r_match / (md * md)};

    const int nr = dom.n_rows, nc = dom.n_cols;
    const std::size_t n = static_cast<std::size_t>(nr) * nc;
    const std::uint8_t* const mask = dom.mask->data();
    source_.resize(n);
    solved_.resize(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        solved_[i] = fixed[i] ? 0.0 : 1.0;
        source_[i] = fixed[i] ? ((source_rate && mask[i]) ? source_rate[i] : 0.0)
                              : (source_rate ? U + source_rate[i] : U);
    }

    east_run_at_.assign(static_cast<std::size_t>(nr) + 1, 0);
    south_run_at_ = east_irr_at_ = south_irr_at_ = east_run_at_;
    for (int r = 0; r < nr; ++r)
    {
        const std::uint8_t* const m = mask + static_cast<std::size_t>(r) * nc;
        const std::uint8_t* const f = fixed.data() + static_cast<std::size_t>(r) * nc;
        const bool inner_row = r > 0 && r + 1 < nr;

        // East faces. The stencil is rows r-1..r+1 of columns c and c+1.
        int start = -1;
        for (int c = 0; c < nc; ++c)
        {
            bool regular = false, active = false;
            if (c + 1 < nc)
            {
                active = m[c] && m[c + 1] && !(f[c] && f[c + 1]);
                regular = active && inner_row
                       && m[c - nc] && m[c + nc] && m[c + 1 - nc] && m[c + 1 + nc];
            }
            else if (periodic_ew_ && nc > 1)
                active = m[c] && m[0] && !(f[c] && f[0]);

            if (regular) { if (start < 0) start = c; continue; }
            if (start >= 0) { east_runs_.push_back({start, c}); start = -1; }
            if (active) east_irregular_.push_back(c);
        }
        if (start >= 0) east_runs_.push_back({start, nc});

        // South faces. The stencil is columns c-1..c+1 of rows r and r+1.
        const int south = r + 1 < nr ? r + 1 : (periodic_ns_ && nr > 1 ? 0 : -1);
        start = -1;
        if (south >= 0)
        {
            const std::uint8_t* const ms = mask + static_cast<std::size_t>(south) * nc;
            const std::uint8_t* const fs = fixed.data() + static_cast<std::size_t>(south) * nc;
            for (int c = 0; c < nc; ++c)
            {
                const bool active = m[c] && ms[c] && !(f[c] && fs[c]);
                const bool regular = active && south == r + 1 && c > 0 && c + 1 < nc
                    && m[c - 1] && m[c + 1] && ms[c - 1] && ms[c + 1];
                if (regular) { if (start < 0) start = c; continue; }
                if (start >= 0) { south_runs_.push_back({start, c}); start = -1; }
                if (active) south_irregular_.push_back(c);
            }
            if (start >= 0) south_runs_.push_back({start, nc});
        }
        east_run_at_[static_cast<std::size_t>(r) + 1] = east_runs_.size();
        south_run_at_[static_cast<std::size_t>(r) + 1] = south_runs_.size();
        east_irr_at_[static_cast<std::size_t>(r) + 1] = east_irregular_.size();
        south_irr_at_[static_cast<std::size_t>(r) + 1] = south_irregular_.size();
    }
}

namespace
{
// Finish a scan: the tangent increases with r, so its maximum is the tangent of the
// largest r.
face_scan finish(face_scan f, double max_r2, double match)
{
    f.max_r = std::sqrt(max_r2);
    f.max_tangent = std::max(1.0, flux_tangent(f.max_r, match));
    return f;
}
} // namespace

// The fluxes of row r: q_east[c] on the east face of cell c, q_south[c] on its south
// face. Every inactive face is left untouched.
template <bool Counted>
double kernel::row_fluxes(const double* z, int r, double* q_east, double* q_south,
                          row_buffers& b, face_scan& counts) const
{
    const int nc = dom_.n_cols;
    const double* const zr = z + static_cast<std::size_t>(r) * nc;
    double max_r2 = 0.0;
    auto note = [&](const flux_counts& f, long active)
    {
        max_r2 = std::max(max_r2, f.max_r2);
        if (Counted)
        {
            counts.active += active;
            counts.r70 += f.n70; counts.r80 += f.n80; counts.r85 += f.n85; counts.r100 += f.n100;
        }
    };
    // An irregular face: the shared stencil resolves edges, masks and wraps.
    auto irregular = [&](int c, int dr, int dc, double& q)
    {
        int r2 = r, c2 = c;
        dom_.neighbour(r, c, dr, dc, r2, c2);
        auto at = [&](int rr, int cc, int ddr, int ddc)
        {
            int a = 0, d = 0;
            dom_.neighbour(rr, cc, ddr, ddc, a, d);
            return z[dom_.index(a, d)];
        };
        const double zn = z[dom_.index(r2, c2)];
        const double t0 = dc ? at(r, c, 1, 0) - at(r, c, -1, 0) : at(r, c, 0, 1) - at(r, c, 0, -1);
        const double t1 = dc ? at(r2, c2, 1, 0) - at(r2, c2, -1, 0)
                             : at(r2, c2, 0, 1) - at(r2, c2, 0, -1);
        note(flux_row<Counted>(zr + c, &zn, &t0, &t1, &q, 0, 1, law_), 1);
    };

    const std::size_t e0 = east_run_at_[r], e1 = east_run_at_[r + 1];
    if (e0 < e1)
    {
        difference_row(zr + nc, zr - nc, b.ty.data(), 0, nc);
        for (std::size_t i = e0; i < e1; ++i)
        {
            const run w = east_runs_[i];
            note(flux_row<Counted>(zr, zr + 1, b.ty.data(), b.ty.data() + 1, q_east, w.c0, w.c1,
                                   law_), w.c1 - w.c0);
        }
    }
    for (std::size_t i = east_irr_at_[r]; i < east_irr_at_[r + 1]; ++i)
        irregular(east_irregular_[i], 0, 1, q_east[east_irregular_[i]]);

    const std::size_t s0 = south_run_at_[r], s1 = south_run_at_[r + 1];
    if (s0 < s1)
    {
        if (b.tx1_row == r) b.tx0.swap(b.tx1);
        else difference_row(zr + 1, zr - 1, b.tx0.data(), 1, nc - 1);
        difference_row(zr + nc + 1, zr + nc - 1, b.tx1.data(), 1, nc - 1);
        b.tx1_row = r + 1;
        for (std::size_t i = s0; i < s1; ++i)
        {
            const run w = south_runs_[i];
            note(flux_row<Counted>(zr, zr + nc, b.tx0.data(), b.tx1.data(), q_south, w.c0, w.c1,
                                   law_), w.c1 - w.c0);
        }
    }
    for (std::size_t i = south_irr_at_[r]; i < south_irr_at_[r + 1]; ++i)
        irregular(south_irregular_[i], 1, 0, q_south[south_irregular_[i]]);
    return max_r2;
}

face_scan kernel::fluxes(const double* z, double* q_east, double* q_south,
                         bool diagnostics) const
{
    const int nr = dom_.n_rows, nc = dom_.n_cols;
    long active = 0, r70 = 0, r80 = 0, r85 = 0, r100 = 0;
    double max_r2 = 0.0;
#ifdef _OPENMP
    #pragma omp parallel num_threads(n_threads_) reduction(+:active,r70,r80,r85,r100) reduction(max:max_r2)
#endif
    {
        row_buffers b(nc);
        face_scan f;
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int r = 0; r < nr; ++r)
        {
            const std::size_t base = static_cast<std::size_t>(r) * nc;
            max_r2 = std::max(max_r2, diagnostics
                ? row_fluxes<true>(z, r, q_east + base, q_south + base, b, f)
                : row_fluxes<false>(z, r, q_east + base, q_south + base, b, f));
        }
        active += f.active; r70 += f.r70; r80 += f.r80; r85 += f.r85; r100 += f.r100;
    }
    return finish({active, r70, r80, r85, r100, 0.0, 1.0}, max_r2, law_.match);
}

// Calls row(base, first column, last column, west, east, north and south fluxes) over
// every cell. The first column is separate because its west face may wrap.
template <class Row>
double kernel::for_rows(const double* q_east, const double* q_south, Row row) const
{
    const int nr = dom_.n_rows, nc = dom_.n_cols;
    double total = 0.0;
#ifdef _OPENMP
    #pragma omp parallel num_threads(n_threads_) reduction(+:total)
#endif
    {
        std::vector<double> none(static_cast<std::size_t>(nc), 0.0);
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int r = 0; r < nr; ++r)
        {
            const std::size_t base = static_cast<std::size_t>(r) * nc;
            const double* const qe = q_east + base;
            const double* const qs = q_south + base;
            const double* const qn = r > 0 ? qs - nc
                : (periodic_ns_ ? q_south + static_cast<std::size_t>(nr - 1) * nc : none.data());
            const double first_west = periodic_ew_ ? qe[nc - 1] : 0.0;
            total += row(base, 0, 1, &first_west, qe, qn, qs);
            total += row(base, 1, nc, qe - 1, qe, qn, qs);
        }
    }
    return total;
}

double kernel::step(const double* z, const double* q_east, const double* q_south,
                    double dt, double* out) const
{
    const double ih = law_.ih;
    return for_rows(q_east, q_south,
        [&](std::size_t base, int c0, int c1, const double* qw, const double* qe,
            const double* qn, const double* qs)
        {
            return step_row(z + base, source_.data() + base, solved_.data() + base,
                            qw, qe, qn, qs, ih, dt, out + base, c0, c1);
        });
}

void kernel::rate(const double* q_east, const double* q_south, double* out) const
{
    const double ih = law_.ih;
    (void)for_rows(q_east, q_south,
        [&](std::size_t base, int c0, int c1, const double* qw, const double* qe,
            const double* qn, const double* qs)
        {
            rate_row(source_.data() + base, solved_.data() + base, qw, qe, qn, qs, ih,
                     out + base, c0, c1);
            return 0.0;
        });
}

double kernel::stage_pass(const double* y1, double* y0, const double* z, const double* l0,
                          const stage& k) const
{
    const int nr = dom_.n_rows, nc = dom_.n_cols;
    double max_r2 = 0.0;
#ifdef _OPENMP
    #pragma omp parallel num_threads(n_threads_) reduction(max:max_r2)
#endif
    {
        row_buffers b(nc);
        face_scan unused;
        std::vector<double> qe(static_cast<std::size_t>(nc), 0.0), qs = qe, qn = qe;
        int qn_row = -2;                              // the row whose south fluxes qn holds
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int r = 0; r < nr; ++r)
        {
            const int north = r > 0 ? r - 1 : (periodic_ns_ ? nr - 1 : -1);
            if (qn_row != north)
            {
                // First row of this thread: the north fluxes are another thread's.
                std::fill(qn.begin(), qn.end(), 0.0);
                if (north >= 0)
                {
                    row_buffers b2(nc);
                    std::vector<double> scratch(static_cast<std::size_t>(nc), 0.0);
                    (void)row_fluxes<false>(y1, north, scratch.data(), qn.data(), b2, unused);
                }
            }
            std::fill(qe.begin(), qe.end(), 0.0);
            std::fill(qs.begin(), qs.end(), 0.0);
            max_r2 = std::max(max_r2, row_fluxes<false>(y1, r, qe.data(), qs.data(), b, unused));
            const std::size_t a = static_cast<std::size_t>(r) * nc;
            const double first_west = periodic_ew_ ? qe[static_cast<std::size_t>(nc) - 1] : 0.0;
            stage_row(y1 + a, z + a, l0 + a, source_.data() + a, solved_.data() + a, &first_west,
                      qe.data(), qn.data(), qs.data(), law_.ih, k, y0 + a, 0, 1);
            stage_row(y1 + a, z + a, l0 + a, source_.data() + a, solved_.data() + a, qe.data() - 1,
                      qe.data(), qn.data(), qs.data(), law_.ih, k, y0 + a, 1, nc);
            qn.swap(qs);
            qn_row = r;
        }
    }
    return std::max(1.0, flux_tangent(std::sqrt(max_r2), law_.match));
}

} // namespace explicit_fv
} // namespace lsdtt
