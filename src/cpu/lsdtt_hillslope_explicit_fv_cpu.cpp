// lsdtt_hillslope_explicit_fv_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_hillslope_explicit_fv_cpu.hpp"
#include "../utils/lsdtt_grid_neighbours.hpp"
#include "../utils/lsdtt_random.hpp"
#include "../utils/lsdtt_thread_utils.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "lsdtt_hillslope_explicit_fv_kernel_cpu.hpp"
#include "lsdtt_hillslope_operator_cpu.hpp"

namespace lsdtt
{
namespace
{

using explicit_fv::face_scan;
using explicit_fv::flux_tangent;
using explicit_fv::mobility;

using random::splitmix64;   // src/utils/lsdtt_random.hpp

double particle_uniform(std::uint64_t seed, std::uint64_t id,
                        std::uint64_t step, std::uint64_t draw)
{
    const std::uint64_t bits = splitmix64(seed
        ^ splitmix64(id + 0x632be59bd9b4e019ULL)
        ^ splitmix64(step + 0x8cb92baa3f3d8dd7ULL)
        ^ splitmix64(draw + 0xdb4f0b9175ae2165ULL));
    return static_cast<double>(bits >> 11) * (1.0 / 9007199254740992.0);
}

} // namespace

lsdtt_hillslope_particle_tracker seed_sparse_hillslope_particles(
    const lsdtt_raster_cpu& dem,
    std::size_t inverse_density,
    double mixing_depth,
    std::uint64_t seed,
    const std::vector<std::uint8_t>& exclude)
{
    if (inverse_density == 0)
        throw std::invalid_argument("particle inverse density must be > 0");
    if (!(mixing_depth > 0.0) || !std::isfinite(mixing_depth))
        throw std::invalid_argument("particle mixing depth must be finite and > 0");
    if (!exclude.empty() && exclude.size() != dem.get_data().size())
        throw std::invalid_argument("particle exclusion mask size mismatch");

    std::vector<std::int64_t> valid;
    valid.reserve(dem.get_data().size());
    for (std::size_t i = 0; i < dem.get_mask().size(); ++i)
        if (dem.get_mask()[i] && (exclude.empty() || exclude[i] == 0u))
            valid.push_back(static_cast<std::int64_t>(i));

    lsdtt_hillslope_particle_tracker out;
    out.mixing_depth = mixing_depth;
    out.seed = seed;
    if (valid.empty()) return out;
    const std::size_t count = std::max<std::size_t>(
        1, (valid.size() + inverse_density - 1) / inverse_density);
    const double cell_area = dem.get_meta().cell_size * dem.get_meta().cell_size;
    const double particle_weight =
        static_cast<double>(valid.size()) * cell_area * mixing_depth / count;
    out.id.resize(count);
    out.cell.resize(count);
    out.weight.assign(count, particle_weight);
    out.source_id.resize(count);
    out.age.assign(count, 0.0);
    out.distance_cells.assign(count, 0.0);
    out.status.assign(count,
        static_cast<std::uint8_t>(lsdtt_hillslope_particle_status::active));
    for (std::size_t p = 0; p < count; ++p)
    {
        const std::size_t rank = std::min(valid.size() - 1,
            static_cast<std::size_t>((static_cast<double>(p) + 0.5)
                * static_cast<double>(valid.size()) / count));
        out.id[p] = p;
        out.cell[p] = valid[rank];
        out.source_id[p] = static_cast<std::uint32_t>(valid[rank]);
    }
    return out;
}

const char* name_of(explicit_fv_integrator i) noexcept
{
    switch (i)
    {
        case explicit_fv_integrator::ftcs:      return "ftcs";
        case explicit_fv_integrator::rkl2:      return "rkl2";
        case explicit_fv_integrator::automatic: return "auto";
    }
    return "unknown";
}

explicit_fv_integrator parse_explicit_fv_integrator(const std::string& name)
{
    if (name == "ftcs") return explicit_fv_integrator::ftcs;
    if (name == "rkl2") return explicit_fv_integrator::rkl2;
    if (name == "auto") return explicit_fv_integrator::automatic;
    throw std::invalid_argument("unrecognised explicit finite-volume integrator '" + name
                                + "' - expected one of: ftcs, rkl2, auto");
}

namespace
{

// -----------------------------------------------------------------------------
// Second-order Runge-Kutta-Legendre super-time-stepping (Meyer, Balsara & Aslam
// 2014, J. Comput. Phys. 257). A superstep of s stages (s odd) is stable up to
//
//     tau = dt_expl (s^2 + s - 2) / 4,    dt_expl = h^2 / (4 D T)
//
// with T the largest flux tangent, so s rate evaluations cover about s/4 times the
// interval that s forward-Euler substeps would.
//
// T is known only at the start of a superstep, so the limit is tested again with the
// T of every stage, and a superstep that outgrows it is abandoned and halved. The
// test must cover the stages: where slopes steepen during a superstep the middle
// stages can be unstable, and the continued flux law lets them grow without bound.
//
// Stability does not bound the ERROR: one superstep can cover longer than the
// terrain's own response time. Each is therefore also tested against
// rkl2_error_tol with the estimate
//
//     e = (12 (y0 - y1) + 6 tau (L0 + L1)) / 15
//
// of Sommeijer, Shampine & Verwer (1998, J. Comput. Appl. Math. 88), which needs only
// the states and rates at the two ends. It is O(tau^3), as the error of a
// second-order superstep is. The next superstep is at most twice the last. A fixed cell moves at its (constant) source rate, which
// the stage recurrence integrates exactly.
//
// ws.elevation holds the state on entry and exit, and ws.q_* its fluxes on entry.
// Returns the time left over, which is non-zero only if max_substeps is reached.
// -----------------------------------------------------------------------------
double advance_rkl2(const explicit_fv::kernel& kernel,
                    lsdtt_hillslope_explicit_fv_workspace& ws,
                    const face_scan& initial, double dt_total, double h,
                    const lsdtt_hillslope_explicit_fv_options& options,
                    lsdtt_hillslope_explicit_fv_result& result)
{
    const std::size_t n = ws.elevation.size();
    const long long nll = static_cast<long long>(n);
    const int n_threads = resolve_thread_count(options.n_threads);
#ifndef _OPENMP
    (void)n_threads;
#endif
    const int max_stages = options.rkl2_max_stages - (options.rkl2_max_stages % 2 == 0);
    auto factor = [](int s) { return (static_cast<double>(s) * s + s - 2.0) / 4.0; };
    auto b = [](int j) { return j < 2 ? 1.0 / 3.0
                                      : (static_cast<double>(j) * j + j - 2.0) / (2.0 * j * (j + 1.0)); };
    auto limit = [&](double tangent) { return h * h / (4.0 * options.D * tangent); };

    ws.rate_start.resize(n);
    ws.rate_stage.resize(n);
    ws.stage_old.resize(n);
    std::vector<double>& y0 = ws.elevation;         // state at the start of the superstep
    std::vector<double>& older = ws.stage_old;      // Y_{j-2}, then overwritten by Y_j
    std::vector<double>& newer = ws.elevation_new;  // Y_{j-1}
    std::vector<double>& L0 = ws.rate_start;
    std::vector<double>& L = ws.rate_stage;

    auto evaluate = [&](const std::vector<double>& z, std::vector<double>& out) -> double
    {
        const face_scan f = kernel.fluxes(z.data(), ws.q_east.data(), ws.q_south.data(), false);
        kernel.rate(ws.q_east.data(), ws.q_south.data(), out.data());
        ++result.n_rate_evaluations;
        result.n_face_evaluations += initial.active;
        return f.max_tangent;
    };

    kernel.rate(ws.q_east.data(), ws.q_south.data(), L0.data());
    ++result.n_rate_evaluations;
    result.n_face_evaluations += initial.active;
    double tangent = initial.max_tangent;
    double remaining = dt_total;
    const double tol = options.rkl2_error_tol;
    double growth_limit = std::numeric_limits<double>::infinity();

    while (remaining > 0.0 && result.n_substeps + result.n_rejected_supersteps
                                  < options.max_substeps)
    {
        const double reach = options.cfl_safety * limit(tangent);
        const double tau = std::min({remaining, reach * factor(max_stages), growth_limit});
        if (!(tau > 0.0) || !std::isfinite(tau)) break;
        int s = 3;
        while (s < max_stages && reach * factor(s) < tau) s += 2;

        const double w1 = 4.0 / (static_cast<double>(s) * s + s - 2.0);
        const double mu1 = tau * w1 / 3.0;
#ifdef _OPENMP
        #pragma omp parallel for simd schedule(static) num_threads(n_threads)
#endif
        for (long long i = 0; i < nll; ++i)
        {
            older[i] = y0[i];
            newer[i] = y0[i] + mu1 * L0[i];
        }
        bool stable = true;
        for (int j = 2; j <= s && stable; ++j)
        {
            const double mu = (2.0 * j - 1.0) / j * b(j) / b(j - 1);
            const double nu = -(j - 1.0) / j * b(j) / b(j - 2);
            const double mt = mu * w1 * tau;
            const double gt = -(1.0 - b(j - 1)) * mt;
            const double c0 = 1.0 - mu - nu;
            const double stage_tangent = kernel.stage_pass(
                newer.data(), older.data(), y0.data(), L0.data(), {mu, nu, c0, mt, gt});
            ++result.n_rate_evaluations;
            result.n_face_evaluations += initial.active;
            stable = tau <= limit(stage_tangent) * factor(s);
            older.swap(newer);
        }

        double end_tangent = 0.0;
        if (stable)
        {
            end_tangent = evaluate(newer, L);
            stable = tau <= limit(end_tangent) * factor(s);
        }

        const std::vector<double>& src = kernel.source();
        const std::vector<double>& solved = kernel.solved();
        double exported = 0.0, error = 0.0;
        if (stable)
        {
#ifdef _OPENMP
            #pragma omp parallel for simd schedule(static) num_threads(n_threads) reduction(+:exported) reduction(max:error)
#endif
            for (long long i = 0; i < nll; ++i)
            {
                exported += solved[i] * (y0[i] + src[i] * tau - newer[i]);
                const double e = std::fabs(12.0 * (y0[i] - newer[i]) + 6.0 * tau * (L0[i] + L[i]));
                error = e > error ? e : error;
            }
            error /= 15.0;
        }
        const bool accurate = !(tol > 0.0) || error <= tol;
        const double wanted = (tol > 0.0 && error > 0.0) ? 0.8 * std::cbrt(tol / error) : 2.0;
        if (!stable || !std::isfinite(exported) || !accurate)
        {
            ++result.n_rejected_supersteps;
            if (stable && std::isfinite(exported)) ++result.n_rejected_for_error;
            growth_limit = tau * (accurate ? 0.5 : std::max(0.1, std::min(0.8, wanted)));
            continue;                               // y0, L0 and tangent are unchanged
        }
        result.net_dirichlet_export_volume += exported * h * h;

        y0.swap(newer);
        L0.swap(L);
        tangent = end_tangent;
        growth_limit = tau * std::max(0.5, std::min(2.0, wanted));
        result.max_error_estimate = std::max(result.max_error_estimate, error);
        ++result.n_substeps;
        result.max_stages = std::max(result.max_stages, s);
        result.min_substep = std::min(result.min_substep, tau);
        result.max_substep = std::max(result.max_substep, tau);
        remaining = tau >= remaining * (1.0 - 1e-12) ? 0.0 : remaining - tau;
    }
    return remaining;
}

} // namespace

lsdtt_hillslope_explicit_fv_result compute_hillslope_explicit_fv_transport(
    const lsdtt_raster_cpu& dem,
    const std::vector<std::uint8_t>& is_channel,
    double dt_total,
    const lsdtt_hillslope_explicit_fv_options& options,
    lsdtt_hillslope_explicit_fv_workspace* workspace,
    lsdtt_hillslope_particle_tracker* tracker)
{
    if (!(options.D > 0.0) || !std::isfinite(options.D))
        throw std::invalid_argument("explicit finite-volume hillslope D must be finite and > 0");
    if (!std::isfinite(options.U))
        throw std::invalid_argument("explicit finite-volume hillslope U must be finite");
    if (!(options.Sc > 0.0) || !std::isfinite(options.Sc))
        throw std::invalid_argument("explicit finite-volume hillslope Sc must be finite and > 0");
    if (!(options.r_match > 0.0 && options.r_match < 1.0))
        throw std::invalid_argument("explicit finite-volume hillslope r_match must be in (0, 1)");
    if (!(options.cfl_safety > 0.0 && options.cfl_safety <= 1.0))
        throw std::invalid_argument("explicit finite-volume hillslope cfl_safety must be in (0, 1]");
    if (!(options.nonlocal_fraction >= 0.0 && options.nonlocal_fraction <= 1.0))
        throw std::invalid_argument("explicit finite-volume hillslope nonlocal_fraction must be in [0, 1]");
    if (!(options.nonlocal_activation_ratio >= 0.0
          && options.nonlocal_activation_ratio < 1.0))
        throw std::invalid_argument("explicit finite-volume hillslope nonlocal activation must be in [0, 1)");
    if (!(options.nonlocal_deposition_probability > 0.0
          && options.nonlocal_deposition_probability <= 1.0))
        throw std::invalid_argument("explicit finite-volume hillslope deposition probability must be in (0, 1]");
    if (options.nonlocal_fraction > 0.0 && options.nonlocal_max_hops < 2)
        throw std::invalid_argument("explicit finite-volume hillslope nonlocal_max_hops must be >= 2");
    if (!(dt_total >= 0.0) || !std::isfinite(dt_total))
        throw std::invalid_argument("explicit finite-volume hillslope dt_total must be finite and >= 0");
    if (options.max_substeps <= 0)
        throw std::invalid_argument("explicit finite-volume hillslope max_substeps must be > 0");
    if (tracker)
    {
        const std::size_t np = tracker->size();
        if (tracker->cell.size() != np || tracker->weight.size() != np
            || tracker->source_id.size() != np || tracker->age.size() != np
            || tracker->distance_cells.size() != np || tracker->status.size() != np)
            throw std::invalid_argument("explicit finite-volume particle tracker array size mismatch");
        if (!(tracker->mixing_depth > 0.0) || !std::isfinite(tracker->mixing_depth))
            throw std::invalid_argument("explicit finite-volume particle mixing depth must be finite and > 0");
        for (std::int64_t cell : tracker->cell)
            if (cell < 0 || static_cast<std::size_t>(cell) >= dem.get_data().size())
                throw std::invalid_argument("explicit finite-volume particle cell index out of range");
    }

    const lsdtt_raster_meta& meta = dem.get_meta();
    const int nr = meta.n_rows;
    const int nc = meta.n_cols;
    const std::size_t n = static_cast<std::size_t>(nr) * nc;
    if (!is_channel.empty() && is_channel.size() != n)
        throw std::invalid_argument("explicit finite-volume hillslope channel mask size mismatch");
    if (options.integrator != explicit_fv_integrator::ftcs)
    {
        if (!(options.rkl2_error_tol >= 0.0) || !std::isfinite(options.rkl2_error_tol))
            throw std::invalid_argument("explicit finite-volume rkl2_error_tol must be finite and >= 0");
        if (options.rkl2_max_stages < 3)
            throw std::invalid_argument("explicit finite-volume rkl2_max_stages must be >= 3");
        if (options.integrator == explicit_fv_integrator::rkl2
            && (options.nonlocal_fraction > 0.0 || tracker))
            throw std::invalid_argument("explicit finite-volume rkl2 is not available with "
                                        "nonlocal transport or particle tracking");
    }
    const double* const rate = options.source_rate.empty()
        ? nullptr : options.source_rate.data();
    if (rate)
    {
        if (options.source_rate.size() != n)
            throw std::invalid_argument("explicit finite-volume hillslope source_rate size mismatch");
        for (std::size_t i = 0; i < n; ++i)
            if (dem.get_mask()[i] && !std::isfinite(rate[i]))
                throw std::invalid_argument("explicit finite-volume hillslope source_rate must be finite");
        if (options.nonlocal_fraction > 0.0 || tracker)
            throw std::invalid_argument("explicit finite-volume hillslope source_rate is not available with "
                                        "nonlocal transport or particle tracking");
    }

    const lsdtt_hillslope_domain dom = lsdtt_hillslope_domain::make(
        nr, nc, options.boundary_conditions, dem.get_mask());
    if ((dom.bc_n == 'p') != (dom.bc_s == 'p')
        || (dom.bc_e == 'p') != (dom.bc_w == 'p'))
        throw std::invalid_argument("explicit finite-volume hillslope periodic boundaries must be paired");

    // The thread count goes on the parallel loops (num_threads clauses); the
    // process-wide OpenMP setting is left alone (decision D4).
    const int n_omp_threads = resolve_thread_count(options.n_threads);
#ifndef _OPENMP
    (void)n_omp_threads;
#endif

    lsdtt_hillslope_explicit_fv_workspace local;
    lsdtt_hillslope_explicit_fv_workspace& ws = workspace ? *workspace : local;
    ws.elevation.resize(n);
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(n_omp_threads)
#endif
    for (long long i = 0; i < static_cast<long long>(n); ++i)
        ws.elevation[static_cast<std::size_t>(i)] =
            static_cast<double>(dem.get_data()[static_cast<std::size_t>(i)]);
    ws.elevation_new.resize(n);
    ws.q_east.resize(n);
    ws.q_south.resize(n);
    const bool nonlocal_enabled = options.nonlocal_fraction > 0.0;
    if (nonlocal_enabled)
    {
        ws.q_nonlocal_east.resize(n);
        ws.q_nonlocal_south.resize(n);
    }

    auto fixed = [&](std::size_t i, int r, int c) -> bool
    {
        return !dem.get_mask()[i]
            || (!is_channel.empty() && is_channel[i] != 0u)
            || dom.is_dirichlet_edge(r, c);
    };

    const bool periodic_ew = dom.bc_e == 'p' && dom.bc_w == 'p';
    const bool periodic_ns = dom.bc_n == 'p' && dom.bc_s == 'p';

    std::vector<std::uint8_t> fixed_cells(n);
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
        {
            const std::size_t i = dom.index(r, c);
            fixed_cells[i] = fixed(i, r, c) ? 1u : 0u;
        }
    const explicit_fv::kernel kernel(
        dom, meta.cell_size, options.D, options.Sc, options.r_match, options.U, rate,
        std::move(fixed_cells), n_omp_threads);
    std::fill(ws.q_east.begin(), ws.q_east.end(), 0.0);
    std::fill(ws.q_south.begin(), ws.q_south.end(), 0.0);

    // Nonlocal transport splits the flux of each face, which the kernel does not do.
    auto compute_faces_nonlocal = [&](bool write_flux, bool collect_diagnostics) -> face_scan
    {
        long active = 0, r70 = 0, r80 = 0, r85 = 0, r100 = 0;
        double max_r = 0.0, max_tangent = 1.0;
        const lsdtt_hillslope_stencil<double> st(dom, ws.elevation.data(), meta.cell_size);

#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(n_omp_threads) reduction(+:active,r70,r80,r85,r100) reduction(max:max_r,max_tangent)
#endif
        for (long long flat = 0; flat < static_cast<long long>(n); ++flat)
        {
            const std::size_t i = static_cast<std::size_t>(flat);
            const int r = static_cast<int>(flat / nc);
            const int c = static_cast<int>(flat % nc);
            double qe = 0.0, qs = 0.0, qne = 0.0, qns = 0.0;

            if (dem.get_mask()[i])
            {
                const bool have_e = c + 1 < nc || (c == nc - 1 && periodic_ew);
                if (have_e)
                {
                    int er = r, ec = c;
                    dom.neighbour(r, c, 0, 1, er, ec);
                    const std::size_t ei = dom.index(er, ec);
                    if (ei != i && dem.get_mask()[ei]
                        && !(fixed(i, r, c) && fixed(ei, er, ec)))
                    {
                        const double sn = (st.at(er, ec) - st.at(r, c)) / meta.cell_size;
                        const double stg = 0.5 * (st.slope_y(r, c) + st.slope_y(er, ec));
                        const double ratio = std::sqrt(sn * sn + stg * stg) / options.Sc;
                        const double total_q =
                            -options.D * mobility(ratio, options.r_match) * sn;
                        if (nonlocal_enabled
                            && ratio > options.nonlocal_activation_ratio)
                        {
                            const std::size_t source = total_q >= 0.0 ? i : ei;
                            const int source_r = total_q >= 0.0 ? r : er;
                            const int source_c = total_q >= 0.0 ? c : ec;
                            if (!fixed(source, source_r, source_c))
                            {
                                const double ramp = std::min(1.0,
                                    (ratio - options.nonlocal_activation_ratio)
                                    / (1.0 - options.nonlocal_activation_ratio));
                                const double excess = mobility(ratio, options.r_match)
                                    - mobility(options.nonlocal_activation_ratio,
                                               options.r_match);
                                qne = -options.D * options.nonlocal_fraction * ramp
                                    * excess * sn;
                            }
                        }
                        qe = total_q - qne;
                        if (collect_diagnostics)
                        {
                            ++active;
                            if (ratio >= 0.70) ++r70;
                            if (ratio >= 0.80) ++r80;
                            if (ratio >= 0.85) ++r85;
                            if (ratio >= 1.00) ++r100;
                            max_r = std::max(max_r, ratio);
                        }
                        max_tangent = std::max(max_tangent,
                                               flux_tangent(ratio, options.r_match));
                    }
                }

                const bool have_s = r + 1 < nr || (r == nr - 1 && periodic_ns);
                if (have_s)
                {
                    int sr = r, sc = c;
                    dom.neighbour(r, c, 1, 0, sr, sc);
                    const std::size_t si = dom.index(sr, sc);
                    if (si != i && dem.get_mask()[si]
                        && !(fixed(i, r, c) && fixed(si, sr, sc)))
                    {
                        const double sn = (st.at(sr, sc) - st.at(r, c)) / meta.cell_size;
                        const double stg = 0.5 * (st.slope_x(r, c) + st.slope_x(sr, sc));
                        const double ratio = std::sqrt(sn * sn + stg * stg) / options.Sc;
                        const double total_q =
                            -options.D * mobility(ratio, options.r_match) * sn;
                        if (nonlocal_enabled
                            && ratio > options.nonlocal_activation_ratio)
                        {
                            const std::size_t source = total_q >= 0.0 ? i : si;
                            const int source_r = total_q >= 0.0 ? r : sr;
                            const int source_c = total_q >= 0.0 ? c : sc;
                            if (!fixed(source, source_r, source_c))
                            {
                                const double ramp = std::min(1.0,
                                    (ratio - options.nonlocal_activation_ratio)
                                    / (1.0 - options.nonlocal_activation_ratio));
                                const double excess = mobility(ratio, options.r_match)
                                    - mobility(options.nonlocal_activation_ratio,
                                               options.r_match);
                                qns = -options.D * options.nonlocal_fraction * ramp
                                    * excess * sn;
                            }
                        }
                        qs = total_q - qns;
                        if (collect_diagnostics)
                        {
                            ++active;
                            if (ratio >= 0.70) ++r70;
                            if (ratio >= 0.80) ++r80;
                            if (ratio >= 0.85) ++r85;
                            if (ratio >= 1.00) ++r100;
                            max_r = std::max(max_r, ratio);
                        }
                        max_tangent = std::max(max_tangent,
                                               flux_tangent(ratio, options.r_match));
                    }
                }
            }
            if (write_flux)
            {
                ws.q_east[i] = qe;
                ws.q_south[i] = qs;
                if (nonlocal_enabled)
                {
                    ws.q_nonlocal_east[i] = qne;
                    ws.q_nonlocal_south[i] = qns;
                }
            }
        }
        return {active, r70, r80, r85, r100, max_r, max_tangent};
    };

    auto compute_faces = [&](bool write_flux, bool collect_diagnostics) -> face_scan
    {
        return nonlocal_enabled
            ? compute_faces_nonlocal(write_flux, collect_diagnostics)
            : kernel.fluxes(ws.elevation.data(), ws.q_east.data(), ws.q_south.data(),
                            collect_diagnostics);
    };

    lsdtt_hillslope_explicit_fv_result result;
    result.min_substep = dt_total > 0.0
        ? std::numeric_limits<double>::infinity() : 0.0;

    const face_scan initial = compute_faces(dt_total > 0.0, true);
    // automatic: FTCS while it needs no more than three substeps (an RKL2 superstep
    // costs at least three evaluations), judged at the start of the interval.
    const double initial_stable_dt = options.cfl_safety * meta.cell_size * meta.cell_size
                                   / (4.0 * options.D * initial.max_tangent);
    const bool use_rkl2 = options.integrator == explicit_fv_integrator::rkl2
        || (options.integrator == explicit_fv_integrator::automatic
            && !nonlocal_enabled && !tracker && dt_total > 3.0 * initial_stable_dt);
    result.initial_active_faces = initial.active;
    result.initial_faces_r70 = initial.r70;
    result.initial_faces_r80 = initial.r80;
    result.initial_faces_r85 = initial.r85;
    result.initial_faces_r100 = initial.r100;
    result.initial_max_slope_ratio = initial.max_r;

    double remaining = dt_total;
    face_scan scan = initial;

    if (use_rkl2 && remaining > 0.0)
    {
        result.used_rkl2 = true;
        remaining = advance_rkl2(kernel, ws, initial, dt_total, meta.cell_size, options, result);
    }

    while (remaining > 0.0 && !use_rkl2 && result.n_substeps < options.max_substeps)
    {
        if (result.n_substeps > 0) scan = compute_faces(true, false);
        ++result.n_rate_evaluations;
        result.n_face_evaluations += initial.active;

        const double stable_dt = options.cfl_safety * meta.cell_size * meta.cell_size
                               / (4.0 * options.D * scan.max_tangent);
        const double dt = std::min(remaining, stable_dt);
        if (!(dt > 0.0) || !std::isfinite(dt)) break;
        result.min_substep = std::min(result.min_substep, dt);
        result.max_substep = std::max(result.max_substep, dt);

        double exported_height_sum = kernel.step(
            ws.elevation.data(), ws.q_east.data(), ws.q_south.data(), dt,
            ws.elevation_new.data());

        // Route only the split excess flux nonlocally. Routing reads the old
        // substep field and applies transfers to elevation_new in stable flat
        // face order, so stochastic/atomic accumulation cannot change the
        // topography with thread count.
        if (nonlocal_enabled)
        {
            auto route = [&](std::size_t a, int ar, int ac,
                             std::size_t b, int br, int bc, double signed_q,
                             int preferred_dr, int preferred_dc)
            {
                if (signed_q == 0.0) return;
                const bool forward = signed_q > 0.0;
                const std::size_t source = forward ? a : b;
                int cr = forward ? br : ar;
                int cc = forward ? bc : ac;
                const double amount = std::fabs(signed_q) * dt / meta.cell_size;
                const double volume = amount * meta.cell_size * meta.cell_size;
                ws.elevation_new[source] -= amount;
                ++result.nonlocal_face_events;
                result.nonlocal_routed_volume += volume;

                double remaining_amount = amount;
                int hops = 1;
                while (remaining_amount > 0.0)
                {
                    const std::size_t current = dom.index(cr, cc);
                    if (fixed(current, cr, cc))
                    {
                        const double exported = remaining_amount
                            * meta.cell_size * meta.cell_size;
                        result.nonlocal_export_volume += exported;
                        result.net_dirichlet_export_volume += exported;
                        result.nonlocal_mean_hops += exported * hops;
                        break;
                    }

                    if (hops >= options.nonlocal_max_hops)
                    {
                        ws.elevation_new[current] += remaining_amount;
                        result.nonlocal_mean_hops += remaining_amount
                            * meta.cell_size * meta.cell_size * hops;
                        break;
                    }

                    // No deposition in the adjacent cell. From hop two onward,
                    // geometric deposition gives a deterministic expected kernel.
                    if (hops >= 2)
                    {
                        const double deposited = remaining_amount
                            * options.nonlocal_deposition_probability;
                        ws.elevation_new[current] += deposited;
                        result.nonlocal_mean_hops += deposited
                            * meta.cell_size * meta.cell_size * hops;
                        remaining_amount -= deposited;
                    }

                    static constexpr const auto& dr = grid::d4_nesw_row;
                    static constexpr const auto& dc = grid::d4_nesw_col;
                    int next_r = cr, next_c = cc;
                    double next_z = ws.elevation[current];

                    // Continue in the originating face direction while it is
                    // downhill. This avoids an arbitrary E-before-S tie bias on
                    // planar diagonal slopes. Turn only when the preferred path
                    // is blocked or ceases to descend.
                    int pr = cr, pc = cc;
                    dom.neighbour(cr, cc, preferred_dr, preferred_dc, pr, pc);
                    const std::size_t preferred = dom.index(pr, pc);
                    if (preferred != current && dem.get_mask()[preferred]
                        && ws.elevation[preferred] < next_z)
                    {
                        next_z = ws.elevation[preferred];
                        next_r = pr;
                        next_c = pc;
                    }
                    else for (int k = 0; k < 4; ++k)
                    {
                        int rr = cr, rc = cc;
                        dom.neighbour(cr, cc, dr[k], dc[k], rr, rc);
                        const std::size_t candidate = dom.index(rr, rc);
                        if (candidate == current || !dem.get_mask()[candidate]) continue;
                        if (ws.elevation[candidate] < next_z)
                        {
                            next_z = ws.elevation[candidate];
                            next_r = rr;
                            next_c = rc;
                        }
                    }
                    if (next_r == cr && next_c == cc)
                    {
                        ws.elevation_new[current] += remaining_amount;
                        result.nonlocal_mean_hops += remaining_amount
                            * meta.cell_size * meta.cell_size * hops;
                        break;
                    }
                    cr = next_r;
                    cc = next_c;
                    ++hops;
                }
            };

            for (int r = 0; r < nr; ++r)
                for (int c = 0; c < nc; ++c)
                {
                    const std::size_t i = dom.index(r, c);
                    if (ws.q_nonlocal_east[i] != 0.0)
                    {
                        int er = r, ec = c;
                        dom.neighbour(r, c, 0, 1, er, ec);
                        route(i, r, c, dom.index(er, ec), er, ec,
                              ws.q_nonlocal_east[i], 0,
                              ws.q_nonlocal_east[i] > 0.0 ? 1 : -1);
                    }
                    if (ws.q_nonlocal_south[i] != 0.0)
                    {
                        int sr = r, sc = c;
                        dom.neighbour(r, c, 1, 0, sr, sc);
                        route(i, r, c, dom.index(sr, sc), sr, sc,
                              ws.q_nonlocal_south[i],
                              ws.q_nonlocal_south[i] > 0.0 ? 1 : -1, 0);
                    }
                }
        }

        if (tracker && tracker->size() > 0)
        {
            long long moved = 0, exported = 0;
            const std::uint64_t particle_step = tracker->substep_index;
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) num_threads(n_omp_threads) reduction(+:moved,exported)
#endif
            for (long long pp = 0;
                 pp < static_cast<long long>(tracker->size()); ++pp)
            {
                const std::size_t p = static_cast<std::size_t>(pp);
                if (tracker->status[p] != static_cast<std::uint8_t>(
                        lsdtt_hillslope_particle_status::active))
                    continue;

                const std::size_t cell = static_cast<std::size_t>(tracker->cell[p]);
                const int r = static_cast<int>(cell / static_cast<std::size_t>(nc));
                const int c = static_cast<int>(cell % static_cast<std::size_t>(nc));
                tracker->age[p] += dt;
                if (cell >= n || fixed(cell, r, c))
                {
                    tracker->status[p] = static_cast<std::uint8_t>(
                        lsdtt_hillslope_particle_status::exported);
                    ++exported;
                    continue;
                }

                struct particle_event
                {
                    double rate;
                    int dr;
                    int dc;
                    bool nonlocal;
                };
                particle_event events[8];
                int event_count = 0;
                double total_rate = 0.0;
                auto add_event = [&](double rate, int dr, int dc, bool is_nonlocal)
                {
                    if (!(rate > 0.0)) return;
                    events[event_count++] = {rate, dr, dc, is_nonlocal};
                    total_rate += rate;
                };

                // East and south faces are stored at this cell; west and north
                // faces are stored at the neighbouring cell with opposite sign.
                if (ws.q_east[cell] > 0.0)
                    add_event(ws.q_east[cell], 0, 1, false);
                if (ws.q_south[cell] > 0.0)
                    add_event(ws.q_south[cell], 1, 0, false);
                if (c > 0 || periodic_ew)
                {
                    const std::size_t west = c > 0
                        ? cell - 1
                        : static_cast<std::size_t>(r) * nc + nc - 1;
                    if (ws.q_east[west] < 0.0)
                        add_event(-ws.q_east[west], 0, -1, false);
                }
                if (r > 0 || periodic_ns)
                {
                    const std::size_t north = r > 0
                        ? cell - static_cast<std::size_t>(nc)
                        : static_cast<std::size_t>(nr - 1) * nc + c;
                    if (ws.q_south[north] < 0.0)
                        add_event(-ws.q_south[north], -1, 0, false);
                }
                if (nonlocal_enabled)
                {
                    if (ws.q_nonlocal_east[cell] > 0.0)
                        add_event(ws.q_nonlocal_east[cell], 0, 1, true);
                    if (ws.q_nonlocal_south[cell] > 0.0)
                        add_event(ws.q_nonlocal_south[cell], 1, 0, true);
                    if (c > 0 || periodic_ew)
                    {
                        const std::size_t west = c > 0
                            ? cell - 1
                            : static_cast<std::size_t>(r) * nc + nc - 1;
                        if (ws.q_nonlocal_east[west] < 0.0)
                            add_event(-ws.q_nonlocal_east[west], 0, -1, true);
                    }
                    if (r > 0 || periodic_ns)
                    {
                        const std::size_t north = r > 0
                            ? cell - static_cast<std::size_t>(nc)
                            : static_cast<std::size_t>(nr - 1) * nc + c;
                        if (ws.q_nonlocal_south[north] < 0.0)
                            add_event(-ws.q_nonlocal_south[north], -1, 0, true);
                    }
                }
                if (!(total_rate > 0.0)) continue;

                std::uint64_t draw = 0;
                const double exported_thickness =
                    total_rate * dt / meta.cell_size;
                const double move_probability = 1.0 - std::exp(
                    -exported_thickness / tracker->mixing_depth);
                if (particle_uniform(tracker->seed, tracker->id[p],
                                     particle_step, draw++) >= move_probability)
                    continue;

                double pick = particle_uniform(tracker->seed, tracker->id[p],
                                               particle_step, draw++) * total_rate;
                int chosen = event_count - 1;
                for (int e = 0; e < event_count; ++e)
                {
                    pick -= events[e].rate;
                    if (pick <= 0.0) { chosen = e; break; }
                }
                const particle_event event = events[chosen];
                int cr = r, cc = c;
                dom.neighbour(r, c, event.dr, event.dc, cr, cc);
                int hops = 1;

                if (event.nonlocal)
                {
                    while (true)
                    {
                        const std::size_t current = dom.index(cr, cc);
                        if (fixed(current, cr, cc)) break;
                        if (hops >= options.nonlocal_max_hops) break;
                        if (hops >= 2
                            && particle_uniform(tracker->seed, tracker->id[p],
                                                particle_step, draw++)
                               < options.nonlocal_deposition_probability)
                            break;

                        int next_r = cr, next_c = cc;
                        double next_z = ws.elevation[current];
                        int pr = cr, pc = cc;
                        dom.neighbour(cr, cc, event.dr, event.dc, pr, pc);
                        const std::size_t preferred = dom.index(pr, pc);
                        if (preferred != current && dem.get_mask()[preferred]
                            && ws.elevation[preferred] < next_z)
                        {
                            next_z = ws.elevation[preferred];
                            next_r = pr;
                            next_c = pc;
                        }
                        else
                        {
                            static constexpr const auto& dr = grid::d4_nesw_row;
                            static constexpr const auto& dc = grid::d4_nesw_col;
                            for (int k = 0; k < 4; ++k)
                            {
                                int rr = cr, rc = cc;
                                dom.neighbour(cr, cc, dr[k], dc[k], rr, rc);
                                const std::size_t candidate = dom.index(rr, rc);
                                if (candidate != current && dem.get_mask()[candidate]
                                    && ws.elevation[candidate] < next_z)
                                {
                                    next_z = ws.elevation[candidate];
                                    next_r = rr;
                                    next_c = rc;
                                }
                            }
                        }
                        if (next_r == cr && next_c == cc) break;
                        cr = next_r;
                        cc = next_c;
                        ++hops;
                    }
                }

                const std::size_t destination = dom.index(cr, cc);
                tracker->cell[p] = static_cast<std::int64_t>(destination);
                tracker->distance_cells[p] += hops;
                ++moved;
                if (fixed(destination, cr, cc))
                {
                    tracker->status[p] = static_cast<std::uint8_t>(
                        lsdtt_hillslope_particle_status::exported);
                    ++exported;
                }
            }
            result.tracker_moves += moved;
            result.tracker_exports += exported;
            ++tracker->substep_index;
        }
        result.net_dirichlet_export_volume +=
            exported_height_sum * meta.cell_size * meta.cell_size;
        ws.elevation.swap(ws.elevation_new);
        ++result.n_substeps;
        if (dt >= remaining) remaining = 0.0;
        else remaining -= dt;
    }

    const face_scan final_scan = compute_faces(false, true);
    result.final_max_slope_ratio = final_scan.max_r;
    result.completed = remaining == 0.0;
    result.message = result.completed ? "completed" : "maximum substeps reached";
    if (result.nonlocal_routed_volume > 0.0)
        result.nonlocal_mean_hops /= result.nonlocal_routed_volume;
    if (tracker)
        for (std::uint8_t s : tracker->status)
            if (s == static_cast<std::uint8_t>(
                    lsdtt_hillslope_particle_status::active))
                ++result.tracker_active;

    std::vector<float> output(n);
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(n_omp_threads)
#endif
    for (long long i = 0; i < static_cast<long long>(n); ++i)
        output[static_cast<std::size_t>(i)] =
            static_cast<float>(ws.elevation[static_cast<std::size_t>(i)]);
    result.elevation = lsdtt_raster_cpu(
        std::move(output), std::vector<std::uint8_t>(dem.get_mask()), meta);
    return result;
}

lsdtt_hillslope_explicit_fv_result compute_hillslope_explicit_fv_transport_multirate(
    const lsdtt_raster_cpu& dem,
    const std::vector<std::uint8_t>& is_channel,
    double dt_total,
    const lsdtt_hillslope_explicit_fv_options& options,
    lsdtt_hillslope_explicit_fv_workspace* workspace)
{
    if (!(options.D > 0.0) || !std::isfinite(options.D))
        throw std::invalid_argument("explicit finite-volume multirate D must be finite and > 0");
    if (!options.source_rate.empty())
        throw std::invalid_argument("explicit finite-volume multirate does not support source_rate");
    if (options.U != 0.0)
        throw std::invalid_argument("explicit finite-volume multirate requires U=0; uplift is a separate LEM process");
    if (options.nonlocal_fraction != 0.0)
        throw std::invalid_argument("explicit finite-volume multirate does not support nonlocal transport");
    if (!(options.Sc > 0.0) || !std::isfinite(options.Sc))
        throw std::invalid_argument("explicit finite-volume multirate Sc must be finite and > 0");
    if (!(options.r_match > 0.0 && options.r_match < 1.0))
        throw std::invalid_argument("explicit finite-volume multirate r_match must be in (0, 1)");
    if (!(options.cfl_safety > 0.0 && options.cfl_safety <= 1.0))
        throw std::invalid_argument("explicit finite-volume multirate cfl_safety must be in (0, 1]");
    if (!(dt_total >= 0.0) || !std::isfinite(dt_total))
        throw std::invalid_argument("explicit finite-volume multirate dt_total must be finite and >= 0");
    if (options.max_multirate_level < 0 || options.max_multirate_level > 20)
        throw std::invalid_argument("explicit finite-volume multirate level must be in [0, 20]");

    const lsdtt_raster_meta& meta = dem.get_meta();
    const int nr = meta.n_rows;
    const int nc = meta.n_cols;
    const std::size_t n = static_cast<std::size_t>(nr) * nc;
    if (!is_channel.empty() && is_channel.size() != n)
        throw std::invalid_argument("explicit finite-volume multirate channel mask size mismatch");

    const lsdtt_hillslope_domain dom = lsdtt_hillslope_domain::make(
        nr, nc, options.boundary_conditions, dem.get_mask());
    if ((dom.bc_n == 'p') != (dom.bc_s == 'p')
        || (dom.bc_e == 'p') != (dom.bc_w == 'p'))
        throw std::invalid_argument("explicit finite-volume multirate periodic boundaries must be paired");

    // The thread count goes on the parallel loops (num_threads clauses); the
    // process-wide OpenMP setting is left alone (decision D4).
    const int n_omp_threads = resolve_thread_count(options.n_threads);
#ifndef _OPENMP
    (void)n_omp_threads;
#endif

    lsdtt_hillslope_explicit_fv_workspace local;
    lsdtt_hillslope_explicit_fv_workspace& ws = workspace ? *workspace : local;
    ws.elevation.assign(dem.get_data().begin(), dem.get_data().end());
    ws.edge_a.clear();
    ws.edge_b.clear();
    ws.edge_row.clear();
    ws.edge_col.clear();
    ws.edge_direction.clear();
    ws.edge_colour.clear();
    ws.edge_level.clear();
    ws.edge_transfer.clear();
    const std::size_t edge_reserve = 2 * n;
    ws.edge_a.reserve(edge_reserve);
    ws.edge_b.reserve(edge_reserve);
    ws.edge_row.reserve(edge_reserve);
    ws.edge_col.reserve(edge_reserve);
    ws.edge_direction.reserve(edge_reserve);
    ws.edge_colour.reserve(edge_reserve);

    auto fixed = [&](std::size_t i, int r, int c) -> bool
    {
        return !dem.get_mask()[i]
            || (!is_channel.empty() && is_channel[i] != 0u)
            || dom.is_dirichlet_edge(r, c);
    };
    const bool periodic_ew = dom.bc_e == 'p' && dom.bc_w == 'p';
    const bool periodic_ns = dom.bc_n == 'p' && dom.bc_s == 'p';

    auto add_edge = [&](int r, int c, int dr, int dc,
                        std::uint8_t direction, std::uint8_t colour)
    {
        const std::size_t a = dom.index(r, c);
        int br = r, bc = c;
        dom.neighbour(r, c, dr, dc, br, bc);
        const std::size_t b = dom.index(br, bc);
        if (a == b || !dem.get_mask()[a] || !dem.get_mask()[b]) return;
        if (fixed(a, r, c) && fixed(b, br, bc)) return;
        ws.edge_a.push_back(a);
        ws.edge_b.push_back(b);
        ws.edge_row.push_back(r);
        ws.edge_col.push_back(c);
        ws.edge_direction.push_back(direction);
        ws.edge_colour.push_back(colour);
    };

    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
        {
            if (c + 1 < nc)
                add_edge(r, c, 0, 1, 0u, static_cast<std::uint8_t>(c & 1));
            else if (periodic_ew)
                add_edge(r, c, 0, 1, 0u, 4u); // odd periodic seam is separate

            if (r + 1 < nr)
                add_edge(r, c, 1, 0, 1u, static_cast<std::uint8_t>(2 + (r & 1)));
            else if (periodic_ns)
                add_edge(r, c, 1, 0, 1u, 5u);
        }

    const std::size_t ne = ws.edge_a.size();
    ws.edge_level.resize(ne, 0u);
    ws.edge_transfer.resize(ne, 0.0);
    lsdtt_hillslope_explicit_fv_result result;
    result.initial_active_faces = static_cast<long>(ne);
    if (dt_total == 0.0)
    {
        result.elevation = dem;
        result.completed = true;
        result.message = "completed";
        return result;
    }

    auto ratio_for_edge = [&](std::size_t e,
                              const lsdtt_hillslope_stencil<double>& st,
                              double* normal) -> double
    {
        const int r = ws.edge_row[e];
        const int c = ws.edge_col[e];
        int br = r, bc = c;
        if (ws.edge_direction[e] == 0u) dom.neighbour(r, c, 0, 1, br, bc);
        else                            dom.neighbour(r, c, 1, 0, br, bc);
        const double sn = (st.at(br, bc) - st.at(r, c)) / meta.cell_size;
        const double tang = ws.edge_direction[e] == 0u
            ? 0.5 * (st.slope_y(r, c) + st.slope_y(br, bc))
            : 0.5 * (st.slope_x(r, c) + st.slope_x(br, bc));
        if (normal) *normal = sn;
        return std::sqrt(sn * sn + tang * tang) / options.Sc;
    };

    // Assign with half the requested CFL safety, leaving one level of headroom
    // for local slope growth during the macro step. A runtime check below still
    // rejects the step if that headroom is insufficient.
    const lsdtt_hillslope_stencil<double> initial_st(dom, ws.elevation.data(), meta.cell_size);
    int max_level = 0;
    for (std::size_t e = 0; e < ne; ++e)
    {
        const double ratio = ratio_for_edge(e, initial_st, nullptr);
        result.initial_max_slope_ratio = std::max(result.initial_max_slope_ratio, ratio);
        if (ratio >= 0.70) ++result.initial_faces_r70;
        if (ratio >= 0.80) ++result.initial_faces_r80;
        if (ratio >= 0.85) ++result.initial_faces_r85;
        if (ratio >= 1.00) ++result.initial_faces_r100;
        const double stable = 0.5 * options.cfl_safety * meta.cell_size * meta.cell_size
                            / (4.0 * options.D * flux_tangent(ratio, options.r_match));
        int level = 0;
        while (level < options.max_multirate_level
               && dt_total / static_cast<double>(1u << level) > stable)
            ++level;
        if (dt_total / static_cast<double>(1u << level) > stable)
        {
            result.elevation = dem;
            result.message = "required multirate level exceeds configured maximum";
            return result;
        }
        ws.edge_level[e] = static_cast<std::uint8_t>(level);
        max_level = std::max(max_level, level);
    }
    result.max_multirate_level = max_level;

    const int levels = max_level + 1;
    std::vector<std::vector<std::size_t>> bins(static_cast<std::size_t>(6 * levels));
    for (std::size_t e = 0; e < ne; ++e)
        bins[static_cast<std::size_t>(ws.edge_colour[e]) * levels + ws.edge_level[e]].push_back(e);

    const unsigned fine_ticks = 1u << max_level;
    bool stable = true;
    for (unsigned tick = 0; tick < fine_ticks && stable; ++tick)
    {
        const lsdtt_hillslope_stencil<double> st(dom, ws.elevation.data(), meta.cell_size);

        // Phase 1: all due transfers read the same field. This prevents colour
        // order from changing fluxes and makes the parallel reads race-free.
        for (int level = 0; level <= max_level; ++level)
        {
            const unsigned stride = 1u << (max_level - level);
            if (tick % stride != 0u) continue;
            const double edge_dt = dt_total / static_cast<double>(1u << level);
            for (int colour = 0; colour < 6; ++colour)
            {
                const auto& bin = bins[static_cast<std::size_t>(colour) * levels + level];
                long violations = 0;
#ifdef _OPENMP
                #pragma omp parallel for schedule(static) num_threads(n_omp_threads) reduction(+:violations)
#endif
                for (long long j = 0; j < static_cast<long long>(bin.size()); ++j)
                {
                    const std::size_t e = bin[static_cast<std::size_t>(j)];
                    double sn = 0.0;
                    const double ratio = ratio_for_edge(e, st, &sn);
                    const double stable_dt = options.cfl_safety * meta.cell_size * meta.cell_size
                        / (4.0 * options.D * flux_tangent(ratio, options.r_match));
                    if (edge_dt > stable_dt * (1.0 + 1e-12)) ++violations;
                    ws.edge_transfer[e] = -options.D * mobility(ratio, options.r_match)
                                        * sn * edge_dt / meta.cell_size;
                }
                result.stability_bin_violations += violations;
                result.n_face_evaluations += static_cast<long long>(bin.size());
                result.n_face_events += static_cast<long long>(bin.size());
            }
        }
        if (result.stability_bin_violations > 0)
        {
            stable = false;
            break;
        }

        // Phase 2: a colour contains no faces sharing a primary endpoint. Seam
        // colours are separate so odd-sized periodic grids remain conflict-free.
        for (int colour = 0; colour < 6; ++colour)
            for (int level = 0; level <= max_level; ++level)
            {
                const unsigned stride = 1u << (max_level - level);
                if (tick % stride != 0u) continue;
                const auto& bin = bins[static_cast<std::size_t>(colour) * levels + level];
                double export_sum = 0.0;
#ifdef _OPENMP
                #pragma omp parallel for schedule(static) num_threads(n_omp_threads) reduction(+:export_sum)
#endif
                for (long long j = 0; j < static_cast<long long>(bin.size()); ++j)
                {
                    const std::size_t e = bin[static_cast<std::size_t>(j)];
                    const std::size_t a = ws.edge_a[e];
                    const std::size_t b = ws.edge_b[e];
                    const int r = ws.edge_row[e];
                    const int c = ws.edge_col[e];
                    int br = r, bc = c;
                    if (ws.edge_direction[e] == 0u) dom.neighbour(r, c, 0, 1, br, bc);
                    else                            dom.neighbour(r, c, 1, 0, br, bc);
                    const bool af = fixed(a, r, c);
                    const bool bf = fixed(b, br, bc);
                    const double dz = ws.edge_transfer[e];
                    if (!af) ws.elevation[a] -= dz;
                    else     export_sum -= dz;
                    if (!bf) ws.elevation[b] += dz;
                    else     export_sum += dz;
                }
                result.net_dirichlet_export_volume +=
                    export_sum * meta.cell_size * meta.cell_size;
            }
    }

    std::vector<float> output(n);
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(n_omp_threads)
#endif
    for (long long i = 0; i < static_cast<long long>(n); ++i)
        output[static_cast<std::size_t>(i)] = static_cast<float>(ws.elevation[static_cast<std::size_t>(i)]);
    result.elevation = lsdtt_raster_cpu(
        std::move(output), std::vector<std::uint8_t>(dem.get_mask()), meta);

    const lsdtt_hillslope_stencil<double> final_st(dom, ws.elevation.data(), meta.cell_size);
    for (std::size_t e = 0; e < ne; ++e)
        result.final_max_slope_ratio = std::max(
            result.final_max_slope_ratio, ratio_for_edge(e, final_st, nullptr));
    result.n_substeps = static_cast<long>(fine_ticks);
    result.min_substep = dt_total / static_cast<double>(fine_ticks);
    result.max_substep = dt_total;
    result.completed = stable;
    result.message = stable ? "completed" : "multirate stability bin violated; reduce macro dt";
    return result;
}

} // namespace lsdtt
