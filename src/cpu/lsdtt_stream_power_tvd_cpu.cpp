// lsdtt_stream_power_tvd_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_stream_power_tvd_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

#include "../utils/lsdtt_grid_neighbours.hpp"
#include "../utils/lsdtt_thread_utils.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif
#include "lsdtt_stream_power_cpu.hpp"

namespace lsdtt
{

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
    int   drainage_area_moving_average_kernel_size_pixels,
    const std::string& boundary_conditions,
    const std::vector<float>& erodibility_field,
    bool multiply_stream_power_term_by_w_over_dx,
    float channel_width_w,
    const std::vector<double>* drainage_area,
    int n_threads_requested)
{
    const lsdtt_raster_meta& meta = dem.get_meta();
    const std::int64_t n_cells = static_cast<std::int64_t>(meta.n_rows) * meta.n_cols;
    if (!erodibility_field.empty() && erodibility_field.size() != static_cast<std::size_t>(n_cells))
        throw std::invalid_argument("compute_d8_fluvial_courant: erodibility_field size mismatch");
    if (multiply_stream_power_term_by_w_over_dx &&
        (!(channel_width_w > 0.0f) || !std::isfinite(channel_width_w)))
        throw std::invalid_argument(
            "channel_width_w must be finite and positive when the width correction is enabled");

    // The parameters below mirror compute_d8_stream_power_incision exactly, so the
    // report describes the step that kernel takes.
    const double dx = meta.cell_size;
    const double dx_diag = dx * grid::k_sqrt2_d;
    const double width_factor = multiply_stream_power_term_by_w_over_dx
        ? static_cast<double>(channel_width_w) / dx : 1.0;
    const bool n_is_one = std::abs(n - 1.0f) < 1e-6f;
    std::vector<double> area_own;
    if (drainage_area)
    {
        if (drainage_area->size() != static_cast<std::size_t>(n_cells))
            throw std::invalid_argument("compute_d8_fluvial_courant: drainage_area size mismatch");
    }
    else
        area_own = compute_d8_stream_power_drainage_area(
            dem, flow, drainage_area_moving_average_kernel_size_pixels, boundary_conditions);
    const std::vector<double>& area_d = drainage_area ? *drainage_area : area_own;
    const std::vector<float>& z = dem.get_data();

    // A max and two counts: the same result for any thread count.
    double c_max = 0.0;
    std::int64_t n_incising = 0, n_above = 0;
    const int n_threads = resolve_thread_count(n_threads_requested);
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) reduction(max:c_max) reduction(+:n_incising,n_above) num_threads(n_threads)
#endif
    for (std::int64_t flat = 0; flat < n_cells; ++flat)
    {
        if (flow.is_outlet_unchecked(flat) || !flow.is_valid_cell(flat)) continue;
        const std::int64_t recv = flow.receiver_of_unchecked(flat);
        if (recv < 0 || recv >= n_cells) continue;
        double area = area_d[static_cast<std::size_t>(flat)];
        if (divide_area_by_dx) area /= dx;
        if (incision_threshold_area > 0.0f && area < static_cast<double>(incision_threshold_area))
            continue;
        const double drop = static_cast<double>(z[static_cast<std::size_t>(flat)])
                          - z[static_cast<std::size_t>(recv)];
        if (!(drop > 0.0)) continue;   // the kernel does not erode this cell
        const double L = (flow.receiver_dir_of_unchecked(flat) & 1u) ? dx_diag : dx;
        const double K_i = erodibility_field.empty() ? K : erodibility_field[static_cast<std::size_t>(flat)];
        double c = K_i * width_factor * std::pow(area, static_cast<double>(m));
        if (!n_is_one)
        {
            const double S = std::max(drop / L, static_cast<double>(slope_clamp));
            c *= n * std::pow(S, static_cast<double>(n) - 1.0);
        }
        const double C = c * dt / L;
        ++n_incising;
        if (C > 1.0) ++n_above;
        if (C > c_max) c_max = C;
    }
    lsdtt_fluvial_courant_report out;
    out.max_courant_number = c_max;
    out.n_incising_cells = n_incising;
    out.n_courant_above_one = n_above;
    return out;
}

} // namespace lsdtt

// =============================================================================
// The explicit TVD scheme in the chi coordinate (see the header).
// =============================================================================



namespace lsdtt
{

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
    const std::vector<double>* drainage_area)
{
    const lsdtt_raster_meta& meta = z_start.get_meta();
    const std::int64_t n_cells = static_cast<std::int64_t>(meta.n_rows) * meta.n_cols;
    const std::size_t N = static_cast<std::size_t>(n_cells);
    if (!(options.cfl_safety > 0.0 && options.cfl_safety <= 1.0))
        throw std::invalid_argument("fluvial_cfl_safety must be in (0, 1]");
    if (!(dt >= 0.0) || !std::isfinite(dt))
        throw std::invalid_argument("compute_d8_stream_power_incision_tvd: dt must be finite and >= 0");
    if (!(n > 0.0f) || !(K > 0.0f))
        throw std::invalid_argument("compute_d8_stream_power_incision_tvd: K and n must be positive");
    if (!erodibility_field.empty() && erodibility_field.size() != N)
        throw std::invalid_argument("compute_d8_stream_power_incision_tvd: erodibility_field size mismatch");
    if (!forcing_rate.empty() && forcing_rate.size() != N)
        throw std::invalid_argument("compute_d8_stream_power_incision_tvd: forcing_rate size mismatch");
    if (multiply_stream_power_term_by_w_over_dx &&
        (!(channel_width_w > 0.0f) || !std::isfinite(channel_width_w)))
        throw std::invalid_argument(
            "channel_width_w must be finite and positive when the width correction is enabled");

    if (z.size() != N)
        throw std::invalid_argument("compute_d8_stream_power_incision_tvd: z must hold the start "
                                    "elevations, one per cell");
    const std::vector<double> zs = z;          // the start of the step
    const std::vector<std::uint8_t>& valid = z_start.get_mask();

    // ---------------------------------------------------------------- prepare
    // The same drainage area, threshold, erodibility and link lengths as the
    // implicit kernel (compute_d8_stream_power_incision).
    const double dx = meta.cell_size;
    const double dx_diag = dx * grid::k_sqrt2_d;
    const double width_factor = multiply_stream_power_term_by_w_over_dx
        ? static_cast<double>(channel_width_w) / dx : 1.0;
    const double nd = n;
    const bool n_is_one = std::abs(n - 1.0f) < 1e-6f;
    std::vector<double> area_own;
    if (drainage_area)
    {
        if (drainage_area->size() != N)
            throw std::invalid_argument("compute_d8_stream_power_incision_tvd: drainage_area size mismatch");
    }
    else
        area_own = compute_d8_stream_power_drainage_area(
            z_start, flow, drainage_area_moving_average_kernel_size_pixels, boundary_conditions);
    const std::vector<double>& area_d = drainage_area ? *drainage_area : area_own;

    const int n_threads = resolve_thread_count(options.n_threads);

    std::vector<std::uint8_t> is_fixed(N, 0u);
    for (const std::int64_t f : fixed_cells)
        if (f >= 0 && f < n_cells) is_fixed[static_cast<std::size_t>(f)] = 1u;

    // Incising cells, in flat order (so every derived ordering is deterministic).
    // Built in parallel: mark, number by a running count, then fill. The result is
    // the same as a serial pass in flat order, for any thread count.
    std::vector<std::uint8_t> incises(N, 0u);
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(n_threads)
#endif
    for (std::int64_t flat = 0; flat < n_cells; ++flat)
    {
        const std::size_t i = static_cast<std::size_t>(flat);
        if (is_fixed[i] || !flow.is_valid_cell(flat) || flow.is_outlet_unchecked(flat)) continue;
        const std::int64_t recv = flow.receiver_of_unchecked(flat);
        if (recv < 0 || recv >= n_cells || recv == flat) continue;
        double area = area_d[i];
        if (divide_area_by_dx) area /= dx;
        if (incision_threshold_area > 0.0f && area < static_cast<double>(incision_threshold_area))
            continue;
        incises[i] = 1u;
    }
    // The work arrays are allocated WITHOUT zero-filling (every element is written
    // below, by the threads that later read it). Zero-filling them on one thread
    // was a quarter of the setup on 2e6 cells.
    std::unique_ptr<std::int64_t[]> compact_buf(new std::int64_t[N]);   // flat -> compact, -1 if not incising
    std::int64_t* const compact = compact_buf.get();
    std::size_t M = 0;
    for (std::size_t i = 0; i < N; ++i)
        compact[i] = incises[i] ? static_cast<std::int64_t>(M++) : -1;

    std::unique_ptr<std::int64_t[]> cell_of_buf(new std::int64_t[M]), d_of_buf(new std::int64_t[M]);
    std::unique_ptr<double[]> area_of_buf(new double[M]), dchi_buf(new double[M]), kam_pow_buf(new double[M]);
    std::int64_t* const cell_of = cell_of_buf.get();      // compact -> flat
    std::int64_t* const d_of = d_of_buf.get();            // receiver (flat)
    double* const area_of = area_of_buf.get();            // for the donor choice
    double* const dchi = dchi_buf.get();                  // dchi_d
    double* const kam_pow = kam_pow_buf.get();            // kam^(1/n): sigma = S kam^(1/n)
    int bad_kam = 0;
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) reduction(max:bad_kam) num_threads(n_threads)
#endif
    for (std::int64_t flat = 0; flat < n_cells; ++flat)
    {
        const std::size_t i = static_cast<std::size_t>(flat);
        if (!incises[i]) continue;
        const std::size_t k = static_cast<std::size_t>(compact[i]);
        double area = area_d[i];
        if (divide_area_by_dx) area /= dx;
        const double L = (flow.receiver_dir_of_unchecked(flat) & 1u) ? dx_diag : dx;
        const double K_i = erodibility_field.empty() ? K : erodibility_field[i];
        const double kam = K_i * width_factor * std::pow(area, static_cast<double>(m));
        if (!(kam > 0.0) || !std::isfinite(kam)) { bad_kam = 1; continue; }
        const double kp = n_is_one ? kam : std::pow(kam, 1.0 / nd);
        cell_of[k] = flat;
        area_of[k] = area;
        kam_pow[k] = kp;
        dchi[k] = L / kp;
        d_of[k] = flow.receiver_of_unchecked(flat);
    }
    if (bad_kam)
        throw std::invalid_argument("compute_d8_stream_power_incision_tvd: K w a^m must be finite "
                                    "and positive on every incising cell");

    // Stencil: dd (receiver's receiver, only when the receiver incises), and u, the
    // donor with the largest area, ties to the smallest flat index. A D8 donor is
    // one of the 8 neighbours whose receiver is this cell; the neighbours are
    // taken with wrapping on both axes so periodic edges are covered (a wrapped
    // cell that is not a donor fails the receiver test).
    std::unique_ptr<std::int64_t[]> dd_of_buf(new std::int64_t[M]), u_of_buf(new std::int64_t[M]);
    std::unique_ptr<double[]> dchi_dd_buf(new double[M]);
    std::int64_t* const dd_of = dd_of_buf.get();          // -1 if the receiver does not incise
    std::int64_t* const u_of = u_of_buf.get();            // compact index of the donor, -1 if none
    double* const dchi_dd = dchi_dd_buf.get();
    const int nr = meta.n_rows, nc = meta.n_cols;
    std::int64_t n_first_order = 0;
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) reduction(+:n_first_order) num_threads(n_threads)
#endif
    for (std::int64_t kk = 0; kk < static_cast<std::int64_t>(M); ++kk)
    {
        const std::size_t k = static_cast<std::size_t>(kk);
        const std::int64_t flat = cell_of[k];
        const std::int64_t kd = compact[static_cast<std::size_t>(d_of[k])];
        dd_of[k] = -1;
        dchi_dd[k] = 0.0;
        if (kd >= 0)
        {
            dd_of[k] = flow.receiver_of_unchecked(d_of[k]);
            dchi_dd[k] = dchi[static_cast<std::size_t>(kd)];
        }
        const int r = static_cast<int>(flat / nc), c = static_cast<int>(flat % nc);
        std::int64_t best = -1, best_flat = 0;
        for (int dr = -1; dr <= 1; ++dr)
            for (int dc = -1; dc <= 1; ++dc)
            {
                if (dr == 0 && dc == 0) continue;
                const std::int64_t nb = static_cast<std::int64_t>((r + dr + nr) % nr) * nc + (c + dc + nc) % nc;
                if (nb == flat) continue;
                const std::int64_t kn = compact[static_cast<std::size_t>(nb)];
                if (kn < 0 || d_of[static_cast<std::size_t>(kn)] != flat) continue;
                const double a = area_of[static_cast<std::size_t>(kn)];
                if (best < 0 || a > area_of[static_cast<std::size_t>(best)]
                    || (a == area_of[static_cast<std::size_t>(best)] && nb < best_flat))
                { best = kn; best_flat = nb; }
            }
        u_of[k] = best;
        if (best < 0 || dd_of[k] < 0) ++n_first_order;
    }

    lsdtt_stream_power_tvd_result out;
    out.n_incising_cells = static_cast<std::int64_t>(M);
    out.n_first_order_cells = n_first_order;

    const double* const f = forcing_rate.empty() ? nullptr : forcing_rate.data();

    // sigma_floor for cell k is slope_clamp * kam_pow[k].
    auto sigma_of = [&](const std::vector<double>& zz, std::size_t k) -> double
    {
        return (zz[static_cast<std::size_t>(cell_of[k])] - zz[static_cast<std::size_t>(d_of[k])]) / dchi[k];
    };
    // The largest stable step rate (1 / time) on the state zz: h <= cfl_safety / rate.
    auto step_rate = [&](const std::vector<double>& zz) -> double
    {
        double rate = 0.0;
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(max:rate) num_threads(n_threads)
#endif
        for (std::int64_t kk = 0; kk < static_cast<std::int64_t>(M); ++kk)
        {
            const std::size_t k = static_cast<std::size_t>(kk);
            double r;
            if (n_is_one) r = 1.0 / dchi[k];
            else
            {
                const double s = sigma_of(zz, k);
                const double floor_k = static_cast<double>(slope_clamp) * kam_pow[k];
                if (nd > 1.0)
                    r = s > 0.0 ? nd * std::pow(std::max(s, floor_k), nd - 1.0) / dchi[k] : 0.0;
                else
                    r = 2.0 * std::pow(std::max(s, floor_k), nd - 1.0) / dchi[k];
            }
            rate = std::max(rate, r);
        }
        return rate;
    };

    {
        // The Courant number lambda dt / dchi: rate * dt for n >= 1, (n / 2) rate dt for n < 1.
        const double to_courant = (n_is_one || nd > 1.0) ? dt : 0.5 * nd * dt;
        const double r0 = step_rate(z);
        out.max_courant_number_at_dt = r0 * to_courant;
        std::int64_t above = 0;
        for (std::size_t k = 0; k < M; ++k)
        {
            double r;
            if (n_is_one) r = 1.0 / dchi[k];
            else
            {
                const double s = sigma_of(z, k);
                const double floor_k = static_cast<double>(slope_clamp) * kam_pow[k];
                r = nd > 1.0 ? (s > 0.0 ? nd * std::pow(std::max(s, floor_k), nd - 1.0) / dchi[k] : 0.0)
                             : 2.0 * std::pow(std::max(s, floor_k), nd - 1.0) / dchi[k];
            }
            if (r * to_courant > 1.0) ++above;
        }
        out.n_courant_above_one = above;
    }
    if (dt == 0.0) return out;

    // A link whose drop is below `tiny` does not erode. 1e-292 m has no physical
    // meaning, and below it a reach decaying toward a base level at exactly 0 m
    // enters the subnormal range, where a double keeps too few bits for any
    // update to preserve the sign of a link (a pit formed at 5e-321 m). Above it
    // every quantity in the update is a normal double.
    const double tiny = std::numeric_limits<double>::min() / std::numeric_limits<double>::epsilon();

    // Substeps needed to cover `span` at `rate`. A count beyond max_substeps cannot
    // be run (and would overflow an int): stop with a message instead.
    constexpr double max_substeps = 1e7;
    auto substeps_for = [&](double span, double rate) -> int
    {
        if (!(rate > 0.0)) return 1;
        const double k = std::ceil(span * rate / options.cfl_safety - 1e-12);
        if (!(k <= max_substeps))
            throw std::runtime_error(
                "compute_d8_stream_power_incision_tvd: this step needs " + std::to_string(k)
                + " substeps (largest Courant number " + std::to_string(span * rate)
                + "), more than the limit of 1e7. The substep is set by stability, so the "
                "number of substeps per year of simulated time does not depend on the "
                "timestep. For n < 1 it grows without bound as incising reaches flatten: "
                "raise slope_clamp, or look for near-flat incising reaches.");
        return std::max(1, static_cast<int>(k));
    };

    std::vector<double> znew = z;
    double t = 0.0;
    int n_sub_fixed = 0;
    if (n_is_one) n_sub_fixed = substeps_for(dt, step_rate(z));
    const flux_limiter lim = options.limiter;
    std::int64_t clamps = 0;
    while (t < dt)
    {
        double h;
        if (n_is_one) h = dt / n_sub_fixed;
        else
        {
            const int k_left = substeps_for(dt - t, step_rate(z));
            h = (dt - t) / k_left;
        }
        const bool last = (n_is_one && out.n_substeps + 1 == n_sub_fixed) || (!n_is_one && t + h >= dt * (1.0 - 1e-15));
        const double t_next = last ? dt : t + h;
        h = t_next - t;

        // Cells the scheme does not update move with their forcing.
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(n_threads)
#endif
        for (std::int64_t flat = 0; flat < n_cells; ++flat)
        {
            const std::size_t i = static_cast<std::size_t>(flat);
            if (compact[i] < 0 && valid[i]) znew[i] = zs[i] + (f ? f[i] : 0.0) * t_next;
        }

        std::int64_t clamps_here = 0;
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(+:clamps_here) num_threads(n_threads)
#endif
        for (std::int64_t kk = 0; kk < static_cast<std::int64_t>(M); ++kk)
        {
            const std::size_t k = static_cast<std::size_t>(kk);
            const std::size_t c = static_cast<std::size_t>(cell_of[k]);
            const double sd = sigma_of(z, k);
            double E = 0.0;
            if (z[c] - z[static_cast<std::size_t>(d_of[k])] > tiny)
            {
                const double floor_k = static_cast<double>(slope_clamp) * kam_pow[k];
                const double lam = n_is_one ? 1.0 : nd * std::pow(std::max(sd, floor_k), nd - 1.0);
                const double nu = std::min(1.0, lam * h / dchi[k]);
                double se = sd;
                if (u_of[k] >= 0 && dd_of[k] >= 0)
                {
                    const std::size_t d = static_cast<std::size_t>(d_of[k]);
                    const std::size_t dd = static_cast<std::size_t>(dd_of[k]);
                    const std::size_t ku = static_cast<std::size_t>(u_of[k]);
                    const double sdd = (z[d] - z[dd]) / dchi_dd[k];
                    const double su = (z[static_cast<std::size_t>(cell_of[ku])] - z[c]) / dchi[ku];
                    const double w = flux_limiter_weight(dchi[k], dchi[ku], nu);
                    se = lw_limited_slope(sd, sdd, su, nu, w, lim);
                }
                if (se > 0.0)
                    E = n_is_one ? se : se * std::pow(std::max(se, floor_k), nd - 1.0);
                else
                    ++clamps_here;
            }
            znew[c] = z[c] + ((f ? f[c] : 0.0) - E) * h;
        }
        clamps += clamps_here;
        z.swap(znew);
        t = t_next;
        ++out.n_substeps;
    }
    out.n_no_deposition_clamps = clamps;
    return out;
}

} // namespace lsdtt
