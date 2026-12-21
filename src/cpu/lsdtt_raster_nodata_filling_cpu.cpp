// lsdtt_raster_nodata_filling.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2025 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_raster_nodata_filling_cpu.hpp"
#include "../utils/lsdtt_grid_neighbours.hpp"
#include "../cpu/lsdtt_raster_cpu.hpp"
#include "../utils/lsdtt_statistics.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <queue>
#include <unordered_map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace lsdtt {

// =============================================================================
// Step 1 - interior nodata classification
// =============================================================================

// 8-neighbour offsets (used throughout this file)
static constexpr const auto& k_nd_dr = grid::d8_clockwise_row;
static constexpr const auto& k_nd_dc = grid::d8_clockwise_col;

lsdtt_array2d<uint8_t> identify_interior_nodata(
    const lsdtt_raster_cpu&raster)
{
    const lsdtt_raster_meta& meta = raster.get_meta();
    if (!meta.is_valid())
    {
        throw std::runtime_error(
            "lsdtt::identify_interior_nodata: invalid raster metadata"
        );
    }

    const int nrows = meta.n_rows;
    const int ncols = meta.n_cols;

    const lsdtt_array2d<uint8_t> mask(nrows, ncols,
                                      lsdtt_array2d<uint8_t>::from_ptr,
                                      raster.get_mask().data());

    // Classification array:
    //   0 = valid pixel or edge-connected nodata (untouched)
    //   1 = interior nodata (to be filled)
    // We initialise all nodata pixels to 1 (interior) and then flood-fill
    // from the edges, setting edge-connected nodata back to 0.
    lsdtt_array2d<uint8_t> interior(nrows, ncols, uint8_t{0});

    // Mark all nodata pixels as potentially interior
    for (int r = 0; r < nrows; ++r)
    {
        for (int c = 0; c < ncols; ++c)
        {
            if (mask(r, c) == 0)
            {
                interior(r, c) = uint8_t{1};
            }
        }
    }

    // Flood fill from edge nodata pixels using a FIFO queue.
    // Any nodata pixel reachable from the edge is edge-connected -> set to 0.
    std::queue<std::pair<int,int>> q;

    auto enqueue_if_edge_nodata = [&](int r, int c)
    {
        if (interior(r, c) == 1)
        {
            interior(r, c) = uint8_t{0};  // mark as edge-connected
            q.push({r, c});
        }
    };

    // Seed from all four raster edges
    for (int c = 0; c < ncols; ++c)
    {
        enqueue_if_edge_nodata(0,        c);
        enqueue_if_edge_nodata(nrows - 1, c);
    }
    for (int r = 1; r < nrows - 1; ++r)
    {
        enqueue_if_edge_nodata(r, 0);
        enqueue_if_edge_nodata(r, ncols - 1);
    }

    // Flood fill - 8-connected through nodata pixels
    while (!q.empty())
    {
        auto [r, c] = q.front();
        q.pop();

        for (int n = 0; n < 8; ++n)
        {
            const int nr = r + k_nd_dr[n];
            const int nc = c + k_nd_dc[n];

            if (nr < 0 || nr >= nrows || nc < 0 || nc >= ncols) continue;
            if (interior(nr, nc) != 1) continue;  // already classified or valid

            interior(nr, nc) = uint8_t{0};  // edge-connected
            q.push({nr, nc});
        }
    }

    return interior;
}

// =============================================================================
// Step 2a - iterative distance-weighted average
// =============================================================================

// One pass over the interior void pixels.
// Each interior nodata pixel that has at least one valid 8-neighbour is
// assigned the distance-weighted mean of its valid neighbours.
// Returns the number of pixels filled in this pass.
static int iterative_average_pass(
    lsdtt_array2d<float>&         dem,
    lsdtt_array2d<uint8_t>&       interior,  // modified in place as pixels are filled
    const lsdtt_raster_meta&      meta,
    int nrows, int ncols,
    int n_threads)
{
    const float nodata = static_cast<float>(meta.no_data_value);

    // Collect pixels to fill this pass - those with at least one valid neighbour
    // We compute updates into a separate array to avoid order-dependence
    lsdtt_array2d<float>   new_vals(nrows, ncols, nodata);
    lsdtt_array2d<uint8_t> filled_this_pass(nrows, ncols, uint8_t{0});

    // Distances: cardinal = 1.0, diagonal = 1/sqrt(2) for inverse weighting
    static const float k_inv_dist[8] = {
        1.0f,
        1.0f / grid::k_sqrt2_f,
        1.0f,
        1.0f / grid::k_sqrt2_f,
        1.0f,
        1.0f / grid::k_sqrt2_f,
        1.0f,
        1.0f / grid::k_sqrt2_f
    };

#ifdef _OPENMP
    #pragma omp parallel for collapse(2) schedule(dynamic) num_threads(n_threads)
#endif
    for (int r = 0; r < nrows; ++r)
    {
        for (int c = 0; c < ncols; ++c)
        {
            if (interior(r, c) == 0) continue;  // not an interior void pixel

            float weight_sum = 0.0f;
            float value_sum  = 0.0f;

            for (int n = 0; n < 8; ++n)
            {
                const int nr = r + k_nd_dr[n];
                const int nc = c + k_nd_dc[n];

                if (nr < 0 || nr >= nrows || nc < 0 || nc >= ncols) continue;
                if (interior(nr, nc) != 0) continue;  // neighbour is also void
                if (meta.is_nodata(dem(nr, nc))) continue;  // neighbour is nodata

                weight_sum += k_inv_dist[n];
                value_sum  += k_inv_dist[n] * dem(nr, nc);
            }

            if (weight_sum > 0.0f)
            {
                new_vals(r, c)          = value_sum / weight_sum;
                filled_this_pass(r, c) = uint8_t{1};
            }
        }
    }

    // Apply updates and count filled pixels
    int n_filled = 0;
    for (int r = 0; r < nrows; ++r)
    {
        for (int c = 0; c < ncols; ++c)
        {
            if (filled_this_pass(r, c) != 0)
            {
                dem(r, c)      = new_vals(r, c);
                interior(r, c) = uint8_t{0};  // no longer void
                ++n_filled;
            }
        }
    }

    return n_filled;
}

static void fill_iterative_weighted_average(
    lsdtt_array2d<float>&    dem,
    lsdtt_array2d<uint8_t>&  interior,
    const lsdtt_raster_meta& meta,
    int nrows, int ncols,
    int max_iter, int n_threads)
{
    int total_filled = 0;
    int iter         = 0;

    while (iter < max_iter)
    {
        int filled = iterative_average_pass(dem, interior, meta,
                                            nrows, ncols, n_threads);
        total_filled += filled;
        ++iter;

        if (filled == 0) break;  // no more pixels can be filled
    }

    // Count any remaining unfilled pixels
    int remaining = 0;
    for (int r = 0; r < nrows; ++r)
    {
        for (int c = 0; c < ncols; ++c)
        {
            if (interior(r, c) != 0) ++remaining;
        }
    }

    std::cout << "lsdtt::fill_interior_nodata (iterative): filled "
              << total_filled << " pixels in " << iter << " passes.";
    if (remaining > 0)
    {
        std::cout << " WARNING: " << remaining
                  << " interior void pixels could not be filled "
                  << "(isolated from all valid neighbours).";
    }
    std::cout << "\n";
}

// =============================================================================
// Step 2b - Laplacian inpainting (conjugate gradient solver)
// =============================================================================
//
// Formulation:
//   For each interior void pixel p, the discrete Laplacian equation is:
//     z(p) = (1/k) * sum of z(neighbours of p)
//   where k is the number of valid or void neighbours (all 8 in the interior).
//
//   This is equivalent to solving A*x = b where:
//     - x is the vector of unknown elevations at void pixels
//     - A is the graph Laplacian matrix of the void region
//     - b encodes the known boundary values (valid pixels adjacent to the void)
//
//   We solve this using a matrix-free conjugate gradient iteration - no
//   external sparse matrix library is required.
//
// The system is symmetric positive definite so CG is guaranteed to converge.
//
// The operator is described by a node-class array rather than the interior
// mask, so the same solver serves fill_voids:
//   k_node_unknown  - a solve node (an entry of x)
//   k_node_known    - a Dirichlet value; counted in k, contributes to b
//   k_node_excluded - left out of the stencil (zero flux), like the raster edge
// fill_interior_nodata marks interior voids unknown and everything else known,
// which is exactly the operator it has always used: every in-bounds neighbour
// of an interior void is either a void or a valid pixel.
//
// The matvec, right-hand side and CG are templated on the scalar type T.
// fill_interior_nodata, the fill_voids laplacian and the delta surface all use
// the double instance without restart. Until 2026-12-06 fill_interior_nodata
// used the float instance with a restart every 50 iterations; that stalled at
// max_iter on a ~1000 px void, leaving a 1.71 m error (measure_void_fill_solver),
// so it was changed and its output pins were re-frozen.

static constexpr uint8_t k_node_excluded = 0;
static constexpr uint8_t k_node_known    = 1;
static constexpr uint8_t k_node_unknown  = 2;

// Index unknown pixels - assign each unknown pixel a sequential integer ID in
// row-major order. Returns the number of unknowns.
static int index_void_pixels(
    const lsdtt_array2d<uint8_t>& node,
    lsdtt_array2d<int>&           void_id,   // output: -1 = not unknown, else ID
    std::vector<int>&             void_rows, // output: row of unknown i
    std::vector<int>&             void_cols, // output: col of unknown i
    int nrows, int ncols)
{
    int n_void = 0;
    for (int r = 0; r < nrows; ++r)
    {
        for (int c = 0; c < ncols; ++c)
        {
            if (node(r, c) == k_node_unknown)
            {
                void_id(r, c) = n_void;
                void_rows.push_back(r);
                void_cols.push_back(c);
                ++n_void;
            }
        }
    }
    return n_void;
}

// Matrix-vector product A*x for the Laplacian system.
// A*x[i] = n_nbr[i] * x[i] - sum of x[j] for unknown neighbours j
// where n_nbr counts the in-bounds, non-excluded neighbours. Known neighbours
// contribute to b, handled separately.
template <typename T>
static void laplacian_matvec(
    const std::vector<T>&         x,
    std::vector<T>&               result,
    const lsdtt_array2d<uint8_t>& node,
    const lsdtt_array2d<int>&     void_id,
    const std::vector<int>&       void_rows,
    const std::vector<int>&       void_cols,
    int nrows, int ncols, int n_void)
{
    result.assign(n_void, T(0));

    for (int i = 0; i < n_void; ++i)
    {
        const int r = void_rows[i];
        const int c = void_cols[i];
        int n_nbr = 0;

        for (int n = 0; n < 8; ++n)
        {
            const int nr = r + k_nd_dr[n];
            const int nc = c + k_nd_dc[n];

            if (nr < 0 || nr >= nrows || nc < 0 || nc >= ncols) continue;
            if (node(nr, nc) == k_node_excluded) continue;  // zero flux
            ++n_nbr;

            if (node(nr, nc) == k_node_unknown)
            {
                // Unknown neighbour - contributes to A*x
                const int j = void_id(nr, nc);
                result[i] -= x[j];
            }
            // Known-value neighbours contribute to b, handled separately
        }

        result[i] += static_cast<T>(n_nbr) * x[i];
    }
}

// Build the right-hand side vector b.
// b[i] = sum of known values for all known neighbours of unknown i.
// If row_offset is given, b[i] = sum of (value - row_offset[i]) instead: the
// system for x - row_offset, exact because constants solve the operator.
template <typename T, typename V>
static std::vector<T> build_rhs(
    const lsdtt_array2d<V>&       values,
    const lsdtt_array2d<uint8_t>& node,
    const std::vector<int>&       void_rows,
    const std::vector<int>&       void_cols,
    int nrows, int ncols, int n_void,
    const std::vector<double>*    row_offset = nullptr)
{
    std::vector<T> b(n_void, T(0));

    for (int i = 0; i < n_void; ++i)
    {
        const int r = void_rows[i];
        const int c = void_cols[i];

        for (int n = 0; n < 8; ++n)
        {
            const int nr = r + k_nd_dr[n];
            const int nc = c + k_nd_dc[n];

            if (nr < 0 || nr >= nrows || nc < 0 || nc >= ncols) continue;
            if (node(nr, nc) != k_node_known) continue;  // unknown: in A; excluded: nowhere

            // Known neighbour - contributes to b
            if (row_offset)
                b[i] += static_cast<T>(static_cast<double>(values(nr, nc)) - (*row_offset)[i]);
            else
                b[i] += values(nr, nc);
        }
    }

    return b;
}

// Conjugate gradient solver for A*x = b.
// The system matrix A is never formed explicitly - it is applied via matvec.
//
// Numerical safety measures:
//   - Dot products accumulated in double to avoid float32 rounding errors
//     that cause stagnation or divergence for elevation-scale values.
//   - Warm start from b[i] / max(n_boundary_neighbours, 1) (local mean of
//     known boundary values) rather than raw b[i] sum, unless zero_start.
//   - p_dot_Ap <= 0 triggers an early-exit restart rather than silent divergence.
//   - Residual r is recomputed from scratch every restart_interval
//     iterations to prevent drift from accumulated rounding errors.
//   - Voids with no boundary conditions (b entirely zero) are detected and
//     returned as zero rather than attempting to solve an underdetermined system.
//
// Stopping test: ||r||^2 <= tolerance^2 * max(||b||^2, norm_floor_sq).
// fill_interior_nodata uses norm_floor_sq = 1, i.e. effectively absolute for
// small right-hand sides.

struct cg_settings
{
    int         max_iter         = 10000;
    double      tolerance        = 1e-6;
    double      norm_floor_sq    = 1.0;
    int         restart_interval = 0;  // 0 = never
    bool        zero_start       = false;
    const char* label            = "lsdtt::fill_interior_nodata (laplacian)";
    const char* zero_rhs_message = "void region has no boundary conditions - returning zero fill.";
};

struct cg_report
{
    int    iterations        = 0;
    double relative_residual = 0.0;
};

template <typename T>
static std::vector<T> conjugate_gradient(
    const std::vector<T>&         b,
    const lsdtt_array2d<uint8_t>& node,
    const lsdtt_array2d<int>&     void_id,
    const std::vector<int>&       void_rows,
    const std::vector<int>&       void_cols,
    int nrows, int ncols,
    int n_void,
    const cg_settings& settings,
    cg_report*         report = nullptr)
{
    const int max_iter = settings.max_iter;

    // Check for a singular system - void with no boundary conditions at all.
    // This happens when a void pixel is entirely surrounded by other void pixels.
    // In this case b is all zero and the system is underdetermined.
    // Return zeros rather than attempting to solve. (For fill_voids, whose
    // callers only pass anchored components, b == 0 means the solution is 0.)
    double b_norm_sq_d = 0.0;
    for (T v : b) b_norm_sq_d += static_cast<double>(v) * v;

    if (b_norm_sq_d < 1e-30)
    {
        std::cout << settings.label << ": " << settings.zero_rhs_message << "\n";
        if (report) { report->iterations = 0; report->relative_residual = 0.0; }
        return std::vector<T>(n_void, T(0));
    }

    // Warm start: local mean of known boundary values at each void pixel.
    // Count how many known (non-void) neighbours each pixel has.
    std::vector<T> x(n_void, T(0));
    if (!settings.zero_start)
    {
        for (int i = 0; i < n_void; ++i)
        {
            const int r = void_rows[i];
            const int c = void_cols[i];
            int n_known = 0;
            for (int n = 0; n < 8; ++n)
            {
                const int nr = r + k_nd_dr[n];
                const int nc = c + k_nd_dc[n];
                if (nr < 0 || nr >= nrows || nc < 0 || nc >= ncols) continue;
                if (node(nr, nc) == k_node_known && b[i] != T(0)) ++n_known;
            }
            x[i] = (n_known > 0) ? (b[i] / static_cast<T>(n_known)) : T(0);
        }
    }

    // r = b - A*x  (computed in T, converted to double for accumulation)
    std::vector<T> Ax(n_void);
    laplacian_matvec(x, Ax, node, void_id, void_rows, void_cols,
                     nrows, ncols, n_void);

    std::vector<T> r(n_void), p(n_void);
    for (int i = 0; i < n_void; ++i)
    {
        r[i] = b[i] - Ax[i];
        p[i] = r[i];
    }

    // All dot products accumulated in double to avoid float32 rounding issues
    // with elevation-scale values (typical DEMs: 0-8000m, dot products can
    // reach 10^9 for even modest void sizes, exceeding float32 precision)
    double r_dot_r = 0.0;
    for (T v : r) r_dot_r += static_cast<double>(v) * v;

    const double tol_sq = settings.tolerance * settings.tolerance
                          * std::max(b_norm_sq_d, settings.norm_floor_sq);

    std::vector<T> Ap(n_void);
    int iter = 0;

    while (r_dot_r > tol_sq && iter < max_iter)
    {
        // Periodic restart: recompute r from scratch to prevent drift from
        // accumulated floating point errors in the residual update
        if (iter > 0 && settings.restart_interval > 0 &&
            iter % settings.restart_interval == 0)
        {
            laplacian_matvec(x, Ax, node, void_id, void_rows, void_cols,
                             nrows, ncols, n_void);
            r_dot_r = 0.0;
            for (int i = 0; i < n_void; ++i)
            {
                r[i]     = b[i] - Ax[i];
                p[i]     = r[i];    // restart search direction too
                r_dot_r += static_cast<double>(r[i]) * r[i];
            }
            if (r_dot_r <= tol_sq) break;
        }

        laplacian_matvec(p, Ap, node, void_id, void_rows, void_cols,
                         nrows, ncols, n_void);

        double p_dot_Ap = 0.0;
        for (int i = 0; i < n_void; ++i)
        {
            p_dot_Ap += static_cast<double>(p[i]) * Ap[i];
        }

        // p_dot_Ap must be strictly positive for SPD systems.
        // If it is not, the solver has broken down due to numerical error.
        // Restart from the current x rather than diverging.
        if (p_dot_Ap <= 0.0)
        {
            std::cout << settings.label << ": "
                      << "CG breakdown at iteration " << iter
                      << " - restarting.\n";
            laplacian_matvec(x, Ax, node, void_id, void_rows, void_cols,
                             nrows, ncols, n_void);
            r_dot_r = 0.0;
            for (int i = 0; i < n_void; ++i)
            {
                r[i]     = b[i] - Ax[i];
                p[i]     = r[i];
                r_dot_r += static_cast<double>(r[i]) * r[i];
            }
            if (r_dot_r <= tol_sq) break;
            continue;
        }

        const double alpha = r_dot_r / p_dot_Ap;

        for (int i = 0; i < n_void; ++i)
        {
            x[i] += static_cast<T>(alpha) * p[i];
            r[i] -= static_cast<T>(alpha) * Ap[i];
        }

        const double r_dot_r_new = [&]()
        {
            double s = 0.0;
            for (T v : r) s += static_cast<double>(v) * v;
            return s;
        }();

        const double beta = r_dot_r_new / r_dot_r;
        for (int i = 0; i < n_void; ++i)
        {
            p[i] = r[i] + static_cast<T>(beta) * p[i];
        }

        r_dot_r = r_dot_r_new;
        ++iter;
    }

    const double rel = std::sqrt(r_dot_r / std::max(b_norm_sq_d, settings.norm_floor_sq));
    std::cout << settings.label << ": CG finished after "
              << iter << " iterations, relative residual = "
              << rel << "\n";
    if (report) { report->iterations = iter; report->relative_residual = rel; }

    return x;
}

// Solve the elevation Laplacian over the unknowns of `node` and write the
// solution into dem. Double instance, no restart (see above).
static cg_report fill_laplacian(
    lsdtt_array2d<float>&         dem,
    const lsdtt_array2d<uint8_t>& node,
    int nrows, int ncols,
    int max_iter, double tolerance)
{
    // Index void pixels
    lsdtt_array2d<int> void_id(nrows, ncols, -1);
    std::vector<int>   void_rows, void_cols;

    int n_void = index_void_pixels(node, void_id,
                                   void_rows, void_cols, nrows, ncols);

    if (n_void == 0) return cg_report{};

    std::cout << "lsdtt::fill_interior_nodata (laplacian): solving for "
              << n_void << " void pixels.\n";

    // Build right-hand side
    std::vector<double> b = build_rhs<double>(dem, node, void_rows, void_cols,
                                              nrows, ncols, n_void);

    // Solve A*x = b
    cg_settings settings;
    settings.max_iter         = max_iter;
    settings.tolerance        = tolerance;
    settings.restart_interval = 0;
    cg_report report;
    std::vector<double> x = conjugate_gradient<double>(
        b, node, void_id, void_rows, void_cols,
        nrows, ncols, n_void, settings, &report
    );

    // Write solution back into dem
    for (int i = 0; i < n_void; ++i)
    {
        dem(void_rows[i], void_cols[i]) = static_cast<float>(x[i]);
    }
    return report;
}

// Node classes of fill_interior_nodata: interior voids unknown, all else known.
static lsdtt_array2d<uint8_t> interior_node_classes(
    const lsdtt_array2d<uint8_t>& interior, int nrows, int ncols)
{
    lsdtt_array2d<uint8_t> node(nrows, ncols, k_node_known);
    for (int r = 0; r < nrows; ++r)
        for (int c = 0; c < ncols; ++c)
            if (interior(r, c) != 0) node(r, c) = k_node_unknown;
    return node;
}

// =============================================================================
// fill_interior_nodata - public function
// =============================================================================

lsdtt_raster_cpu fill_interior_nodata(
    const lsdtt_raster_cpu&raster,
    nodata_fill_method method,
    int                max_iter,
    float              tolerance,
    int                n_threads)
{
    const lsdtt_raster_meta& meta = raster.get_meta();
    if (!meta.is_valid())
    {
        throw std::runtime_error(
            "lsdtt::fill_interior_nodata: invalid raster metadata"
        );
    }

    const int   nrows  = meta.n_rows;
    const int   ncols  = meta.n_cols;

    // Working copy of elevations
    lsdtt_array2d<float> dem(nrows, ncols,
                             lsdtt_array2d<float>::from_ptr,
                             raster.get_data().data());

    // Resolve thread count
    int threads = n_threads;
#ifdef _OPENMP
    if (threads <= 0) threads = omp_get_max_threads();
#else
    threads = 1;
#endif

    // Step 1 - classify nodata pixels
    lsdtt_array2d<uint8_t> interior = identify_interior_nodata(raster);

    // Count interior void pixels before filling
    int n_interior = 0;
    for (int r = 0; r < nrows; ++r)
    {
        for (int c = 0; c < ncols; ++c)
        {
            if (interior(r, c) != 0) ++n_interior;
        }
    }

    if (n_interior == 0)
    {
        std::cout << "lsdtt::fill_interior_nodata: no interior void pixels found.\n";
        // Return a copy of the input unchanged
        std::vector<float>   data_copy = raster.get_data();
        std::vector<uint8_t> mask_copy = raster.get_mask();
        return lsdtt_raster_cpu(
            std::move(data_copy),
            std::move(mask_copy),
            raster.get_meta()
        );
    }

    std::cout << "lsdtt::fill_interior_nodata: found "
              << n_interior << " interior void pixels to fill.\n";

    // Step 2 - fill using the selected method
    if (method == nodata_fill_method::iterative_weighted_average)
    {
        fill_iterative_weighted_average(dem, interior, meta,
                                        nrows, ncols, max_iter, threads);
    }
    else  // laplacian
    {
        fill_laplacian(dem, interior_node_classes(interior, nrows, ncols),
                       nrows, ncols, max_iter, static_cast<double>(tolerance));
    }

    // Build output mask - valid wherever dem is not nodata
    lsdtt_array2d<uint8_t> out_mask(nrows, ncols, uint8_t{0});
    for (int r = 0; r < nrows; ++r)
    {
        for (int c = 0; c < ncols; ++c)
        {
            if (!meta.is_nodata(dem(r, c))) out_mask(r, c) = uint8_t{1};
        }
    }

    return lsdtt_raster_cpu(
        std::move(dem.get_vector()),
        std::move(out_mask.get_vector()),
        meta
    );
}

// =============================================================================
// clip_to_maximum_rectangle
// =============================================================================

// Largest rectangle in a histogram - classic O(n) stack algorithm.
//
// Given a histogram of bar heights, finds the largest rectangle that fits
// entirely within the bars. Returns the rectangle as {left_col, width, height}.
//
// We also need the row at which this rectangle ends (provided by the caller
// as current_row) to recover the top-left pixel in the raster.
struct hist_rect
{
    int left;    // leftmost column of the rectangle
    int width;   // width in columns
    int height;  // height in rows
    int area()   const { return width * height; }
};

static hist_rect largest_rect_in_histogram(
    const std::vector<int>& heights,
    int ncols)
{
    // Stack stores column indices of bars whose rectangles are still open
    std::vector<int> stack;
    stack.reserve(ncols + 1);

    hist_rect best{ 0, 0, 0 };

    auto update = [&](int right_boundary)
    {
        while (!stack.empty())
        {
            const int h = heights[stack.back()];
            stack.pop_back();
            const int left  = stack.empty() ? 0 : stack.back() + 1;
            const int width = right_boundary - left;
            if (h * width > best.area())
            {
                best = { left, width, h };
            }
        }
    };

    for (int c = 0; c < ncols; ++c)
    {
        // Pop bars taller than the current bar - their rectangles cannot
        // extend past this column
        while (!stack.empty() && heights[stack.back()] > heights[c])
        {
            const int h     = heights[stack.back()];
            stack.pop_back();
            const int left  = stack.empty() ? 0 : stack.back() + 1;
            const int width = c - left;
            if (h * width > best.area())
            {
                best = { left, width, h };
            }
        }
        stack.push_back(c);
    }

    // Flush remaining bars
    update(ncols);

    return best;
}

// -----------------------------------------------------------------------------
// parse_nodata_fill_method
// -----------------------------------------------------------------------------
nodata_fill_method parse_nodata_fill_method(const std::string& choice)
{
    if (choice == "laplacian") return nodata_fill_method::laplacian;
    if (choice == "iterative_weighted_average")
        return nodata_fill_method::iterative_weighted_average;
    throw std::invalid_argument(
        "nodata_fill_method_choice must be laplacian or iterative_weighted_average, not '" +
        choice + "'");
}

// -----------------------------------------------------------------------------
// apply_interior_nodata_method
// -----------------------------------------------------------------------------
std::string apply_interior_nodata_method(
    lsdtt_raster_cpu&  dem,
    const std::string& method,
    const std::string& fill_choice,
    int                max_iter,
    int                n_threads)
{
    if (method != "sink" && method != "fill")
        throw std::invalid_argument(
            "interior_nodata_method must be sink or fill, not '" + method + "'");
    const nodata_fill_method fill_method = parse_nodata_fill_method(fill_choice);

    const auto count_interior = [](const lsdtt_raster_cpu& r) {
        const lsdtt_array2d<uint8_t> interior = identify_interior_nodata(r);
        std::size_t n = 0;
        for (int row = 0; row < r.n_rows(); ++row)
            for (int col = 0; col < r.n_cols(); ++col)
                if (interior(row, col) != 0) ++n;
        return n;
    };

    const std::size_t n_interior = count_interior(dem);
    if (n_interior == 0)
        return "Interior nodata: none (interior_nodata_method: " + method + ")";
    if (method == "sink")
        return "Interior nodata: " + std::to_string(n_interior) +
               " pixel(s), kept as sinks (interior_nodata_method: " + method + ")";

    dem = fill_interior_nodata(dem, fill_method, max_iter, 1e-6f, n_threads);
    const std::size_t n_left = count_interior(dem);
    std::string summary = "Interior nodata: " + std::to_string(n_interior - n_left) +
                          " pixel(s) filled by " + fill_choice +
                          " (interior_nodata_method: fill)";
    if (n_left > 0)
        summary += "; " + std::to_string(n_left) + " pixel(s) could not be filled and stay sinks";
    return summary;
}

lsdtt_raster_cpu clip_to_maximum_rectangle(
    const lsdtt_raster_cpu&raster)
{
    const lsdtt_raster_meta& meta = raster.get_meta();
    if (!meta.is_valid())
    {
        throw std::runtime_error(
            "lsdtt::clip_to_maximum_rectangle: invalid raster metadata"
        );
    }

    const int   nrows  = meta.n_rows;
    const int   ncols  = meta.n_cols;

    const lsdtt_array2d<uint8_t> mask(nrows, ncols,
                                      lsdtt_array2d<uint8_t>::from_ptr,
                                      raster.get_mask().data());

    const lsdtt_array2d<float> dem(nrows, ncols,
                                   lsdtt_array2d<float>::from_ptr,
                                   raster.get_data().data());

    // Height array: height[c] = number of consecutive valid pixels from
    // the current row upward (inclusive) in column c.
    // A nodata pixel resets the height to 0.
    std::vector<int> heights(ncols, 0);

    // Track the best rectangle found so far
    struct best_rect
    {
        int row_end  = -1;  // row index where the rectangle's bottom edge is
        int col_left =  0;  // leftmost column
        int width    =  0;
        int height   =  0;
        int area()   const { return width * height; }
    } best;

    for (int r = 0; r < nrows; ++r)
    {
        // Update height array for this row
        for (int c = 0; c < ncols; ++c)
        {
            if (mask(r, c) != 0 && !meta.is_nodata(dem(r, c)))
            {
                heights[c] += 1;
            }
            else
            {
                heights[c] = 0;  // nodata resets the run
            }
        }

        // Find the largest rectangle in this row's histogram
        hist_rect candidate = largest_rect_in_histogram(heights, ncols);

        if (candidate.area() > best.area())
        {
            best.row_end  = r;
            best.col_left = candidate.left;
            best.width    = candidate.width;
            best.height   = candidate.height;
        }
    }

    if (best.area() == 0)
    {
        throw std::runtime_error(
            "lsdtt::clip_to_maximum_rectangle: no valid rectangle found - "
            "the raster may be entirely nodata"
        );
    }

    // Recover the pixel coordinates of the rectangle
    // row_end is the bottom row of the rectangle (0-indexed, row 0 = north)
    // row_start is the top row
    const int row_start = best.row_end - best.height + 1;
    const int row_end   = best.row_end;               // inclusive
    const int col_start = best.col_left;
    const int col_end   = best.col_left + best.width - 1; // inclusive

    const int out_nrows = best.height;
    const int out_ncols = best.width;

    std::cout << "lsdtt::clip_to_maximum_rectangle:\n"
              << "  Input  : " << nrows << " x " << ncols << " pixels\n"
              << "  Output : " << out_nrows << " x " << out_ncols << " pixels\n"
              << "  Rows   : " << row_start << " to " << row_end   << "\n"
              << "  Cols   : " << col_start << " to " << col_end   << "\n"
              << "  Retained : "
              << (100.0 * best.area()) / static_cast<double>(nrows * ncols)
              << "% of original pixels\n";

    // Extract the clipped data and build output mask
    lsdtt_array2d<float>   out_dem(out_nrows, out_ncols,
                                   static_cast<float>(meta.no_data_value));
    lsdtt_array2d<uint8_t> out_mask(out_nrows, out_ncols, uint8_t{0});

    for (int r = 0; r < out_nrows; ++r)
    {
        for (int c = 0; c < out_ncols; ++c)
        {
            const int src_r = row_start + r;
            const int src_c = col_start + c;
            out_dem(r, c)  = dem(src_r, src_c);
            out_mask(r, c) = mask(src_r, src_c);
        }
    }

    // Build updated metadata
    // x_min shifts right by col_start columns
    // y_min shifts up by (nrows - row_end - 1) rows from the original bottom
    //   because row 0 is the northernmost row and y_min is the southern edge
    lsdtt_raster_meta out_meta = meta;
    out_meta.n_rows   = out_nrows;
    out_meta.n_cols   = out_ncols;
    out_meta.x_min    = meta.x_min + col_start * meta.cell_size;
    out_meta.y_min    = meta.y_min + (nrows - row_end - 1) * meta.cell_size;

    return lsdtt_raster_cpu(
        std::move(out_dem.get_vector()),
        std::move(out_mask.get_vector()),
        out_meta
    );
}

// =============================================================================
// clip_raster_to_bbox
// =============================================================================
lsdtt_raster_cpu clip_raster_to_bbox(
    const lsdtt_raster_cpu& raster,
    double xmin,
    double ymin,
    double xmax,
    double ymax)
{
    const lsdtt_raster_meta& meta = raster.get_meta();

    if (!meta.is_valid())
    {
        throw std::runtime_error(
            "lsdtt::clip_raster_to_bbox: invalid raster metadata");
    }

    const double cs     = meta.cell_size;
    const int    nrows  = meta.n_rows;
    const int    ncols  = meta.n_cols;
    const double x_min  = meta.x_min;
    const double y_max  = meta.y_min + nrows * cs;  // northern edge

    // Convert bbox to pixel indices (snap outward).
    // Columns: col c spans [x_min + c*cs, x_min + (c+1)*cs].
    // Rows: row r spans [y_max - (r+1)*cs, y_max - r*cs].
    int col_start = static_cast<int>(std::floor((xmin - x_min) / cs));
    int col_end   = static_cast<int>(std::ceil ((xmax - x_min) / cs)) - 1;
    int row_start = static_cast<int>(std::floor((y_max - ymax) / cs));
    int row_end   = static_cast<int>(std::ceil ((y_max - ymin) / cs)) - 1;

    // Clamp to raster extent.
    col_start = std::max(0, col_start);
    col_end   = std::min(ncols - 1, col_end);
    row_start = std::max(0, row_start);
    row_end   = std::min(nrows - 1, row_end);

    if (col_start > col_end || row_start > row_end)
    {
        throw std::runtime_error(
            "lsdtt::clip_raster_to_bbox: bbox does not overlap the raster "
            "extent");
    }

    const int out_nrows = row_end - row_start + 1;
    const int out_ncols = col_end - col_start + 1;

    const lsdtt_array2d<float>   dem (nrows, ncols,
                                      lsdtt_array2d<float>::from_ptr,
                                      raster.get_data().data());
    const lsdtt_array2d<uint8_t> mask(nrows, ncols,
                                      lsdtt_array2d<uint8_t>::from_ptr,
                                      raster.get_mask().data());

    lsdtt_array2d<float>   out_dem (out_nrows, out_ncols,
                                    static_cast<float>(meta.no_data_value));
    lsdtt_array2d<uint8_t> out_mask(out_nrows, out_ncols, uint8_t{0});

    for (int r = 0; r < out_nrows; ++r)
    {
        for (int c = 0; c < out_ncols; ++c)
        {
            out_dem (r, c) = dem (row_start + r, col_start + c);
            out_mask(r, c) = mask(row_start + r, col_start + c);
        }
    }

    lsdtt_raster_meta out_meta = meta;
    out_meta.n_rows = out_nrows;
    out_meta.n_cols = out_ncols;
    // x_min shifts right by col_start columns.
    out_meta.x_min  = meta.x_min + col_start * cs;
    // y_min shifts up: (nrows - row_end - 1) rows above the original bottom.
    out_meta.y_min  = meta.y_min + (nrows - row_end - 1) * cs;

    std::cout << "lsdtt::clip_raster_to_bbox:\n"
              << "  Input  : " << nrows << " x " << ncols << " pixels\n"
              << "  Output : " << out_nrows << " x " << out_ncols << " pixels\n"
              << "  Rows   : " << row_start << " to " << row_end   << "\n"
              << "  Cols   : " << col_start << " to " << col_end   << "\n";

    return lsdtt_raster_cpu(
        std::move(out_dem.get_vector()),
        std::move(out_mask.get_vector()),
        out_meta
    );
}

// =============================================================================
// fill_voids
// =============================================================================

void_fill_method parse_void_fill_method(const std::string& choice)
{
    if (choice == "laplacian")                  return void_fill_method::laplacian;
    if (choice == "iterative_weighted_average") return void_fill_method::iterative_weighted_average;
    if (choice == "delta_surface")              return void_fill_method::delta_surface;
    if (choice == "secondary_direct")           return void_fill_method::secondary_direct;
    if (choice == "flat_minimum")               return void_fill_method::flat_minimum;
    throw std::invalid_argument(
        "nodata_fill_method_choice must be laplacian, iterative_weighted_average, "
        "delta_surface, secondary_direct or flat_minimum, not '" + choice + "'");
}

void_fill_scope parse_void_fill_scope(const std::string& choice)
{
    if (choice == "interior") return void_fill_scope::interior;
    if (choice == "all")      return void_fill_scope::all;
    throw std::invalid_argument(
        "nodata_fill_scope_choice must be interior or all, not '" + choice + "'");
}

bool void_fill_method_needs_secondary(void_fill_method method)
{
    return method == void_fill_method::delta_surface ||
           method == void_fill_method::secondary_direct;
}

// MAD floor (metres) of the rim outlier test. Float rounding of an exact
// constant offset gives a rim MAD of ~1e-5 m (float spacing is 6e-5 m at
// 1000 m, 5e-4 m at 8000 m); without a floor a 3-MAD cut would then reject
// cells over rounding noise. 0.01 m (cut 0.03 m at 3 MADs) is far above float
// noise and far below a canopy or building offset.
static constexpr double k_delta_mad_floor_m = 0.01;

// Floor (metres) of ||b|| in the delta solve's stopping test: the residual
// target never drops below tolerance x 1 mm.
static constexpr double k_delta_rhs_floor_m = 1e-3;

// The rim outlier window in cells: delta_outlier_window_metres over the cell
// size (metres; a geographic grid's degrees are taken as 111.32 km), at least
// delta_ring_pixels + 1 so a window always holds the ring's neighbours.
static int delta_outlier_window_pixels(const lsdtt_raster_meta& meta,
                                       const lsdtt_void_fill_options& options)
{
    double cell_m = meta.pixel_height();
    if (meta.is_geographic()) cell_m *= 111320.0;
    const double w = options.delta_outlier_window_metres / std::max(cell_m, 1e-9);
    const int px = static_cast<int>(std::lround(std::min(w, 1e6)));
    return std::max(px, options.delta_ring_pixels + 1);
}

namespace {

// Throws unless `other` is on `ref`'s grid. Offsets and the accumulated cell
// size difference across the raster must stay within 1e-3 pixel.
void check_same_grid(const lsdtt_raster_meta& ref, const lsdtt_raster_meta& other,
                     const char* what)
{
    const std::string prefix = std::string("lsdtt::fill_voids: the ") + what +
                               " is not on the primary DEM's grid: ";
    if (other.n_rows != ref.n_rows || other.n_cols != ref.n_cols)
        throw std::invalid_argument(prefix + std::to_string(other.n_rows) + " x " +
            std::to_string(other.n_cols) + " cells against " +
            std::to_string(ref.n_rows) + " x " + std::to_string(ref.n_cols));
    const double tol = 1e-3 * ref.cell_size;
    const int    n   = std::max(ref.n_rows, ref.n_cols);
    if (std::abs(other.cell_size - ref.cell_size) * n > tol ||
        std::abs(other.pixel_height() - ref.pixel_height()) * n > tol)
        throw std::invalid_argument(prefix + "cell size differs");
    if (std::abs(other.x_min - ref.x_min) > tol || std::abs(other.y_min - ref.y_min) > tol)
        throw std::invalid_argument(prefix + "origin differs");
    if (ref.epsg_code != 0 && other.epsg_code != 0 && ref.epsg_code != other.epsg_code)
        throw std::invalid_argument(prefix + "EPSG " + std::to_string(other.epsg_code) +
                                    " against " + std::to_string(ref.epsg_code));
}

void check_same_shape(const lsdtt_raster_meta& ref, const lsdtt_array2d<uint8_t>& m,
                      const char* what)
{
    if (m.n_rows() != ref.n_rows || m.n_cols() != ref.n_cols)
        throw std::invalid_argument(std::string("lsdtt::fill_voids: the ") + what +
            " is " + std::to_string(m.n_rows()) + " x " + std::to_string(m.n_cols()) +
            " cells, the primary DEM " + std::to_string(ref.n_rows) + " x " +
            std::to_string(ref.n_cols));
}

// 8-connected components of the cells where member(r, c) is true.
// comp(r, c) = component id (0..n-1) or -1. Returns n.
template <typename Pred>
int label_components(int nrows, int ncols, Pred member, lsdtt_array2d<int>& comp)
{
    comp.resize(nrows, ncols, -1);
    int n_comp = 0;
    std::vector<std::pair<int,int>> stack;
    for (int r0 = 0; r0 < nrows; ++r0)
    {
        for (int c0 = 0; c0 < ncols; ++c0)
        {
            if (comp(r0, c0) != -1 || !member(r0, c0)) continue;
            comp(r0, c0) = n_comp;
            stack.push_back({r0, c0});
            while (!stack.empty())
            {
                const auto [r, c] = stack.back();
                stack.pop_back();
                for (int n = 0; n < 8; ++n)
                {
                    const int nr = r + k_nd_dr[n];
                    const int nc = c + k_nd_dc[n];
                    if (nr < 0 || nr >= nrows || nc < 0 || nc >= ncols) continue;
                    if (comp(nr, nc) != -1 || !member(nr, nc)) continue;
                    comp(nr, nc) = n_comp;
                    stack.push_back({nr, nc});
                }
            }
            ++n_comp;
        }
    }
    return n_comp;
}

// Mark unknowns whose component (8-connected through unknowns) has no known
// neighbour as excluded, and set `unanchored` to 1 on them. Such a component
// has no Dirichlet condition and its system is singular.
void exclude_unanchored(lsdtt_array2d<uint8_t>& node, lsdtt_array2d<uint8_t>& unanchored,
                        int nrows, int ncols)
{
    lsdtt_array2d<int> comp;
    const int n_comp = label_components(nrows, ncols,
        [&](int r, int c) { return node(r, c) == k_node_unknown; }, comp);
    std::vector<uint8_t> anchored(n_comp, 0);
    for (int r = 0; r < nrows; ++r)
        for (int c = 0; c < ncols; ++c)
        {
            if (comp(r, c) < 0 || anchored[comp(r, c)]) continue;
            for (int n = 0; n < 8; ++n)
            {
                const int nr = r + k_nd_dr[n];
                const int nc = c + k_nd_dc[n];
                if (nr < 0 || nr >= nrows || nc < 0 || nc >= ncols) continue;
                if (node(nr, nc) == k_node_known) { anchored[comp(r, c)] = 1; break; }
            }
        }
    unanchored.resize(nrows, ncols, uint8_t{0});
    for (int r = 0; r < nrows; ++r)
        for (int c = 0; c < ncols; ++c)
            if (comp(r, c) >= 0 && !anchored[comp(r, c)])
            {
                node(r, c)       = k_node_excluded;
                unanchored(r, c) = 1;
            }
}

// Laplacian on elevations (double CG instance) over the cells with
// candidate == 1, anchored on every neighbour with has_value == 1. Writes the
// solution into dem and sets solved(r, c) = 1. Components with no anchor are
// left untouched. Returns the CG report.
cg_report solve_elevation_laplacian_double(
    lsdtt_array2d<float>&         dem,
    const lsdtt_array2d<uint8_t>& candidate,
    const lsdtt_array2d<uint8_t>& has_value,
    lsdtt_array2d<uint8_t>&       solved,
    int nrows, int ncols, int max_iter, double tolerance)
{
    lsdtt_array2d<uint8_t> node(nrows, ncols, k_node_excluded);
    for (int r = 0; r < nrows; ++r)
        for (int c = 0; c < ncols; ++c)
        {
            if (candidate(r, c))      node(r, c) = k_node_unknown;
            else if (has_value(r, c)) node(r, c) = k_node_known;
        }
    lsdtt_array2d<uint8_t> unanchored;
    exclude_unanchored(node, unanchored, nrows, ncols);

    lsdtt_array2d<int> void_id(nrows, ncols, -1);
    std::vector<int>   rows, cols;
    const int n = index_void_pixels(node, void_id, rows, cols, nrows, ncols);
    solved.resize(nrows, ncols, uint8_t{0});
    if (n == 0) return cg_report{};

    const std::vector<double> b = build_rhs<double>(dem, node, rows, cols, nrows, ncols, n);
    cg_settings settings;
    settings.max_iter  = max_iter;
    settings.tolerance = tolerance;
    settings.label     = "lsdtt::fill_voids (laplacian, cells with no secondary)";
    // No restart: measured (measure_void_fill_solver) to multiply iterations
    // ~D^0.6-fold for a void of diameter D px.
    settings.restart_interval = 0;
    cg_report report;
    const std::vector<double> x = conjugate_gradient<double>(
        b, node, void_id, rows, cols, nrows, ncols, n, settings, &report);
    for (int i = 0; i < n; ++i)
    {
        dem(rows[i], cols[i])    = static_cast<float>(x[i]);
        solved(rows[i], cols[i]) = 1;
    }
    return report;
}

// Delta solve over the node classes, instance T. delta_known holds the
// Dirichlet values; row_offset[i] = m0 of unknown i's component. Writes the
// solution (offset added back) into delta_out at the unknowns.
template <typename T>
cg_report solve_delta(
    const lsdtt_array2d<double>&  delta_known,
    const lsdtt_array2d<uint8_t>& node,
    const lsdtt_array2d<int>&     void_id,
    const std::vector<int>&       rows,
    const std::vector<int>&       cols,
    const std::vector<double>&    row_offset,
    int nrows, int ncols,
    const lsdtt_void_fill_options& options,
    lsdtt_array2d<double>&        delta_out)
{
    const int n = static_cast<int>(rows.size());
    const std::vector<T> b = build_rhs<T>(delta_known, node, rows, cols,
                                          nrows, ncols, n, &row_offset);
    cg_settings settings;
    settings.max_iter         = options.max_iter;
    settings.tolerance        = options.tolerance;
    settings.norm_floor_sq    = k_delta_rhs_floor_m * k_delta_rhs_floor_m;
    settings.restart_interval = options.solver_detail.restart_interval;
    settings.zero_start       = true;
    settings.label            = "lsdtt::fill_voids (delta_surface)";
    settings.zero_rhs_message = "rim delta is constant about m0 - delta = m0, no iterations.";
    cg_report report;
    const std::vector<T> x = conjugate_gradient<T>(
        b, node, void_id, rows, cols, nrows, ncols, n, settings, &report);
    for (int i = 0; i < n; ++i)
        delta_out(rows[i], cols[i]) = row_offset[i] + static_cast<double>(x[i]);
    return report;
}

} // namespace

lsdtt_void_fill_result fill_voids(
    const lsdtt_raster_cpu&        primary,
    const lsdtt_raster_cpu*        secondary,
    const lsdtt_array2d<uint8_t>*  sea_mask,
    const lsdtt_array2d<uint8_t>*  land_mask,
    const lsdtt_void_fill_options& options)
{
    const lsdtt_raster_meta& meta = primary.get_meta();
    if (!meta.is_valid())
        throw std::runtime_error("lsdtt::fill_voids: invalid raster metadata");

    const void_fill_method method = parse_void_fill_method(options.method);
    const void_fill_scope  scope  = parse_void_fill_scope(options.scope);

    if (void_fill_method_needs_secondary(method) && secondary == nullptr)
        throw std::invalid_argument(
            "lsdtt::fill_voids: nodata_fill_method_choice " + options.method +
            " needs a secondary DEM");
    if (scope == void_fill_scope::all)
    {
        if (!void_fill_method_needs_secondary(method))
            throw std::invalid_argument(
                "lsdtt::fill_voids: nodata_fill_scope_choice all needs "
                "delta_surface or secondary_direct (extrapolating a membrane off "
                "the raster edge is refused), not " + options.method);
        if (secondary == nullptr)
            throw std::invalid_argument(
                "lsdtt::fill_voids: nodata_fill_scope_choice all needs a secondary DEM");
    }
    if (options.delta_ring_pixels < 0)
        throw std::invalid_argument("lsdtt::fill_voids: delta_ring_pixels must be >= 0");
    if (secondary) check_same_grid(meta, secondary->get_meta(), "secondary DEM");
    if (sea_mask)  check_same_shape(meta, *sea_mask, "sea mask");
    if (land_mask) check_same_shape(meta, *land_mask, "land mask");

    const int nrows = meta.n_rows;
    const int ncols = meta.n_cols;
    const lsdtt_array2d<uint8_t>& pmask = primary.get_mask_array();

    int threads = options.n_threads;
#ifdef _OPENMP
    if (threads <= 0) threads = omp_get_max_threads();
#else
    threads = 1;
#endif

    // Secondary values (double) and validity.
    lsdtt_array2d<uint8_t> svalid(nrows, ncols, uint8_t{0});
    lsdtt_array2d<double>  sval(nrows, ncols, 0.0);
    if (secondary)
    {
        const lsdtt_raster_meta& smeta = secondary->get_meta();
        const lsdtt_array2d<float>&   sd = secondary->get_data_array();
        const lsdtt_array2d<uint8_t>& sm = secondary->get_mask_array();
        for (int r = 0; r < nrows; ++r)
            for (int c = 0; c < ncols; ++c)
            {
                const float v = sd(r, c);
                if (sm(r, c) != 0 && !smeta.is_nodata(v) && std::isfinite(v))
                {
                    svalid(r, c) = 1;
                    sval(r, c)   = static_cast<double>(v);
                }
            }
    }

    auto is_void = [&](int r, int c) { return pmask(r, c) == 0; };

    // ---- interior vs edge-connected
    const lsdtt_array2d<uint8_t> interior = identify_interior_nodata(primary);

    // ---- the sea
    lsdtt_array2d<uint8_t> sea(nrows, ncols, uint8_t{0});
    if (secondary)
    {
        const double tol   = options.sea_tolerance_metres;
        const double min_z = options.min_elevation;
        const bool   use_min = std::isfinite(min_z);
        auto eligible = [&](int r, int c) {
            if (!is_void(r, c)) return false;
            if (land_mask && (*land_mask)(r, c) == 1) return false;
            if (svalid(r, c) == 0) return true;
            return use_min ? sval(r, c) < min_z : std::abs(sval(r, c)) <= tol;
        };
        std::queue<std::pair<int,int>> q;
        auto seed = [&](int r, int c) {
            if (sea(r, c) == 0 && eligible(r, c)) { sea(r, c) = 1; q.push({r, c}); }
        };
        for (int c = 0; c < ncols; ++c) { seed(0, c); seed(nrows - 1, c); }
        for (int r = 1; r < nrows - 1; ++r) { seed(r, 0); seed(r, ncols - 1); }
        while (!q.empty())
        {
            const auto [r, c] = q.front();
            q.pop();
            for (int n = 0; n < 8; ++n)
            {
                const int nr = r + k_nd_dr[n];
                const int nc = c + k_nd_dc[n];
                if (nr < 0 || nr >= nrows || nc < 0 || nc >= ncols) continue;
                seed(nr, nc);
            }
        }
    }
    if (sea_mask)
        for (int r = 0; r < nrows; ++r)
            for (int c = 0; c < ncols; ++c)
                if (is_void(r, c) && (*sea_mask)(r, c) == 1) sea(r, c) = 1;

    // ---- codes and targets
    constexpr uint8_t k_pending = 255;
    lsdtt_void_fill_result res;
    res.code.resize(nrows, ncols, void_fill_code::valid);
    lsdtt_array2d<uint8_t> target(nrows, ncols, uint8_t{0});
    for (int r = 0; r < nrows; ++r)
        for (int c = 0; c < ncols; ++c)
        {
            if (!is_void(r, c)) continue;
            if (sea(r, c))
                res.code(r, c) = void_fill_code::sea;
            else if (interior(r, c) != 0 || scope == void_fill_scope::all)
            {
                res.code(r, c) = k_pending;
                target(r, c)   = 1;
            }
            else
                res.code(r, c) = void_fill_code::left_nodata;
        }

    lsdtt_array2d<float> dem(nrows, ncols, lsdtt_array2d<float>::from_ptr,
                             primary.get_data().data());
    const float nodata_f = static_cast<float>(meta.no_data_value);
    std::string note;

    if (method == void_fill_method::laplacian)
    {
        // As fill_interior_nodata: targets unknown, valid cells known; sea
        // cells (sea_mask on an interior void) are excluded.
        lsdtt_array2d<uint8_t> node(nrows, ncols, k_node_excluded);
        for (int r = 0; r < nrows; ++r)
            for (int c = 0; c < ncols; ++c)
            {
                if (target(r, c))       node(r, c) = k_node_unknown;
                else if (!is_void(r, c)) node(r, c) = k_node_known;
            }
        lsdtt_array2d<uint8_t> unanchored;
        exclude_unanchored(node, unanchored, nrows, ncols);
        const cg_report rep = fill_laplacian(dem, node, nrows, ncols, options.max_iter,
                                             options.tolerance);
        res.solver_iterations = rep.iterations;
        res.solver_residual   = rep.relative_residual;
        for (int r = 0; r < nrows; ++r)
            for (int c = 0; c < ncols; ++c)
            {
                if (res.code(r, c) != k_pending) continue;
                res.code(r, c) = node(r, c) == k_node_unknown ? void_fill_code::algorithmic
                                                              : void_fill_code::left_nodata;
            }
    }
    else if (method == void_fill_method::iterative_weighted_average)
    {
        lsdtt_array2d<uint8_t> work = target;
        fill_iterative_weighted_average(dem, work, meta, nrows, ncols,
                                        options.max_iter, threads);
        for (int r = 0; r < nrows; ++r)
            for (int c = 0; c < ncols; ++c)
            {
                if (res.code(r, c) != k_pending) continue;
                res.code(r, c) = work(r, c) == 0 ? void_fill_code::algorithmic
                                                 : void_fill_code::left_nodata;
            }
    }
    else if (method == void_fill_method::flat_minimum)
    {
        lsdtt_array2d<int> comp;
        const int n_comp = label_components(nrows, ncols,
            [&](int r, int c) { return target(r, c) != 0; }, comp);
        std::vector<double> rim_min(n_comp, std::numeric_limits<double>::infinity());
        for (int r = 0; r < nrows; ++r)
            for (int c = 0; c < ncols; ++c)
            {
                if (comp(r, c) < 0) continue;
                double& m = rim_min[comp(r, c)];
                for (int n = 0; n < 8; ++n)
                {
                    const int nr = r + k_nd_dr[n];
                    const int nc = c + k_nd_dc[n];
                    if (nr < 0 || nr >= nrows || nc < 0 || nc >= ncols) continue;
                    if (is_void(nr, nc)) continue;
                    m = std::min(m, static_cast<double>(dem(nr, nc)));
                }
            }
        for (int r = 0; r < nrows; ++r)
            for (int c = 0; c < ncols; ++c)
            {
                if (comp(r, c) < 0) continue;
                const double m = rim_min[comp(r, c)];
                if (std::isfinite(m))
                {
                    dem(r, c)      = static_cast<float>(m);
                    res.code(r, c) = void_fill_code::flat_minimum;
                }
                else
                    res.code(r, c) = void_fill_code::left_nodata;
            }
    }
    else  // delta_surface or secondary_direct
    {
        if (method == void_fill_method::secondary_direct)
        {
            for (int r = 0; r < nrows; ++r)
                for (int c = 0; c < ncols; ++c)
                    if (target(r, c) && svalid(r, c))
                    {
                        dem(r, c)      = static_cast<float>(sval(r, c));
                        res.code(r, c) = void_fill_code::secondary_direct;
                    }
        }
        else
        {
            // ---- rim cells and their robust delta
            lsdtt_array2d<uint8_t> rim(nrows, ncols, uint8_t{0});
            for (int r = 0; r < nrows; ++r)
                for (int c = 0; c < ncols; ++c)
                {
                    if (is_void(r, c)) continue;
                    for (int n = 0; n < 8; ++n)
                    {
                        const int nr = r + k_nd_dr[n];
                        const int nc = c + k_nd_dc[n];
                        if (nr < 0 || nr >= nrows || nc < 0 || nc >= ncols) continue;
                        if (target(nr, nc)) { rim(r, c) = 1; break; }
                    }
                }

            const int k = options.delta_ring_pixels;
            lsdtt_array2d<double>  delta(nrows, ncols, 0.0);
            lsdtt_array2d<uint8_t> has_delta(nrows, ncols, uint8_t{0});
            std::vector<double> ring;
            for (int r = 0; r < nrows; ++r)
                for (int c = 0; c < ncols; ++c)
                {
                    if (!rim(r, c)) continue;
                    ++res.n_rim;
                    ring.clear();
                    for (int rr = std::max(0, r - k); rr <= std::min(nrows - 1, r + k); ++rr)
                        for (int cc = std::max(0, c - k); cc <= std::min(ncols - 1, c + k); ++cc)
                            if (!is_void(rr, cc) && svalid(rr, cc))
                                ring.push_back(static_cast<double>(dem(rr, cc)) - sval(rr, cc));
                    if (ring.empty()) { ++res.n_rim_no_delta; continue; }
                    delta(r, c)     = compute_median_in_place(ring);
                    has_delta(r, c) = 1;
                }

            // ---- outliers, per component of target voids
            lsdtt_array2d<int> tcomp;
            const int n_tcomp = label_components(nrows, ncols,
                [&](int r, int c) { return target(r, c) != 0; }, tcomp);
            auto bordering = [&](int r, int c, int* ids) {
                int n_ids = 0;
                for (int n = 0; n < 8; ++n)
                {
                    const int nr = r + k_nd_dr[n];
                    const int nc = c + k_nd_dc[n];
                    if (nr < 0 || nr >= nrows || nc < 0 || nc >= ncols) continue;
                    const int id = tcomp(nr, nc);
                    if (id < 0) continue;
                    if (std::find(ids, ids + n_ids, id) == ids + n_ids) ids[n_ids++] = id;
                }
                return n_ids;
            };
            lsdtt_array2d<uint8_t> accepted = has_delta;
            if (options.delta_outlier_mads > 0.0)
            {
                // Windowed cut (Simon, 2026-12-06): each rim delta is compared
                // with the median and MAD of the rim deltas of the same void
                // component within window_px (Euclidean, in cells) of it, so a
                // delta that trends along a long void is not cut as a whole.
                const int window_px = delta_outlier_window_pixels(meta, options);
                struct rim_entry { int r, c; double d; };
                std::vector<std::vector<rim_entry>> comp_rim(n_tcomp);
                int ids[8];
                for (int r = 0; r < nrows; ++r)
                    for (int c = 0; c < ncols; ++c)
                    {
                        if (!has_delta(r, c)) continue;
                        const int n_ids = bordering(r, c, ids);
                        for (int j = 0; j < n_ids; ++j)
                            comp_rim[ids[j]].push_back({r, c, delta(r, c)});
                    }
                lsdtt_array2d<uint8_t> reject(nrows, ncols, uint8_t{0});
                const long long w2 = static_cast<long long>(window_px) * window_px;
                const int bucket = std::max(1, window_px);
                std::vector<double> local;
                for (int j = 0; j < n_tcomp; ++j)
                {
                    const std::vector<rim_entry>& e = comp_rim[j];
                    if (e.empty()) continue;
                    // Bucket the component's rim cells on a window_px grid.
                    std::unordered_map<long long, std::vector<int>> grid;
                    auto key = [](int br, int bc) {
                        return (static_cast<long long>(br) << 32) ^ static_cast<unsigned int>(bc);
                    };
                    for (int i = 0; i < static_cast<int>(e.size()); ++i)
                        grid[key(e[i].r / bucket, e[i].c / bucket)].push_back(i);
                    for (const rim_entry& x : e)
                    {
                        local.clear();
                        const int br = x.r / bucket, bc = x.c / bucket;
                        for (int dr = -1; dr <= 1; ++dr)
                            for (int dc = -1; dc <= 1; ++dc)
                            {
                                const auto it = grid.find(key(br + dr, bc + dc));
                                if (it == grid.end()) continue;
                                for (int i : it->second)
                                {
                                    const long long rr = e[i].r - x.r, cc = e[i].c - x.c;
                                    if (rr * rr + cc * cc <= w2) local.push_back(e[i].d);
                                }
                            }
                        const double m   = compute_median(local);
                        const double cut = options.delta_outlier_mads *
                                           std::max(compute_mad(local), k_delta_mad_floor_m);
                        if (std::abs(x.d - m) > cut) reject(x.r, x.c) = 1;
                    }
                }
                for (int r = 0; r < nrows; ++r)
                    for (int c = 0; c < ncols; ++c)
                        if (reject(r, c)) { accepted(r, c) = 0; ++res.n_rim_rejected; }
            }
            {
                std::vector<double> acc;
                for (int r = 0; r < nrows; ++r)
                    for (int c = 0; c < ncols; ++c)
                        if (accepted(r, c)) acc.push_back(delta(r, c));
                if (!acc.empty())
                {
                    res.rim_delta_median = compute_median(acc);
                    res.rim_delta_mad    = compute_mad(acc);
                }
            }

            // ---- node classes of the delta solve
            lsdtt_array2d<uint8_t> node(nrows, ncols, k_node_excluded);
            for (int r = 0; r < nrows; ++r)
                for (int c = 0; c < ncols; ++c)
                {
                    if (target(r, c) && svalid(r, c)) node(r, c) = k_node_unknown;
                    else if (rim(r, c))
                        node(r, c) = accepted(r, c) ? k_node_known : k_node_unknown;
                }
            lsdtt_array2d<uint8_t> unanchored;
            exclude_unanchored(node, unanchored, nrows, ncols);

            // Unanchored components: delta = 0, the secondary pasted in.
            for (int r = 0; r < nrows; ++r)
                for (int c = 0; c < ncols; ++c)
                    if (unanchored(r, c) && target(r, c))
                    {
                        dem(r, c)      = static_cast<float>(sval(r, c));
                        res.code(r, c) = void_fill_code::secondary_direct;
                        ++res.n_secondary_no_anchor;
                    }

            // m0 per unknown component: median of the accepted deltas bordering it.
            lsdtt_array2d<int> ucomp;
            const int n_ucomp = label_components(nrows, ncols,
                [&](int r, int c) { return node(r, c) == k_node_unknown; }, ucomp);
            std::vector<std::vector<double>> anchors(n_ucomp);
            {
                lsdtt_array2d<int> last_comp(nrows, ncols, -1);  // de-duplicate per component
                for (int r = 0; r < nrows; ++r)
                    for (int c = 0; c < ncols; ++c)
                    {
                        const int id = ucomp(r, c);
                        if (id < 0) continue;
                        for (int n = 0; n < 8; ++n)
                        {
                            const int nr = r + k_nd_dr[n];
                            const int nc = c + k_nd_dc[n];
                            if (nr < 0 || nr >= nrows || nc < 0 || nc >= ncols) continue;
                            if (node(nr, nc) != k_node_known || last_comp(nr, nc) == id) continue;
                            last_comp(nr, nc) = id;
                            anchors[id].push_back(delta(nr, nc));
                        }
                    }
            }
            std::vector<double> m0(n_ucomp, 0.0);
            for (int j = 0; j < n_ucomp; ++j) m0[j] = compute_median(anchors[j]);

            lsdtt_array2d<int> void_id(nrows, ncols, -1);
            std::vector<int>   rows, cols;
            const int n_unk = index_void_pixels(node, void_id, rows, cols, nrows, ncols);
            if (n_unk > 0)
            {
                std::vector<double> row_offset(n_unk);
                for (int i = 0; i < n_unk; ++i) row_offset[i] = m0[ucomp(rows[i], cols[i])];
                std::cout << "lsdtt::fill_voids (delta_surface): solving for " << n_unk
                          << " cells (" << (options.solver_detail.use_double ? "double" : "float")
                          << ", restart " << options.solver_detail.restart_interval << ").\n";
                lsdtt_array2d<double> delta_out(nrows, ncols, 0.0);
                const cg_report rep = options.solver_detail.use_double
                    ? solve_delta<double>(delta, node, void_id, rows, cols, row_offset,
                                          nrows, ncols, options, delta_out)
                    : solve_delta<float>(delta, node, void_id, rows, cols, row_offset,
                                         nrows, ncols, options, delta_out);
                res.solver_iterations = rep.iterations;
                res.solver_residual   = rep.relative_residual;
                for (int i = 0; i < n_unk; ++i)
                {
                    const int r = rows[i], c = cols[i];
                    if (!target(r, c)) continue;  // an unknown rim cell: primary kept
                    dem(r, c) = static_cast<float>(sval(r, c) + delta_out(r, c));
                    res.code(r, c) = void_fill_code::secondary_delta;
                }
            }
            if (res.n_secondary_no_anchor > 0)
                note = "; " + std::to_string(res.n_secondary_no_anchor) +
                       " cell(s) in voids with no usable rim delta took the secondary directly";
        }

        // ---- targets the secondary also misses: Laplacian if interior, else left
        lsdtt_array2d<uint8_t> candidate(nrows, ncols, uint8_t{0});
        lsdtt_array2d<uint8_t> has_value(nrows, ncols, uint8_t{0});
        bool any = false;
        for (int r = 0; r < nrows; ++r)
            for (int c = 0; c < ncols; ++c)
            {
                const uint8_t code = res.code(r, c);
                has_value(r, c) = (code == void_fill_code::valid ||
                                   code == void_fill_code::secondary_delta ||
                                   code == void_fill_code::secondary_direct) ? 1 : 0;
                if (code == k_pending)
                {
                    if (interior(r, c) != 0) { candidate(r, c) = 1; any = true; }
                    else res.code(r, c) = void_fill_code::left_nodata;
                }
            }
        if (any)
        {
            lsdtt_array2d<uint8_t> solved;
            const cg_report rep = solve_elevation_laplacian_double(
                dem, candidate, has_value, solved, nrows, ncols,
                options.max_iter, options.tolerance);
            res.elevation_solver_iterations = rep.iterations;
            for (int r = 0; r < nrows; ++r)
                for (int c = 0; c < ncols; ++c)
                    if (candidate(r, c))
                        res.code(r, c) = solved(r, c) ? void_fill_code::algorithmic
                                                      : void_fill_code::left_nodata;
        }
    }

    // ---- output raster and counts
    lsdtt_array2d<uint8_t> out_mask(nrows, ncols, uint8_t{0});
    for (int r = 0; r < nrows; ++r)
        for (int c = 0; c < ncols; ++c)
        {
            const uint8_t code = res.code(r, c);
            switch (code)
            {
            case void_fill_code::valid:
                out_mask(r, c) = pmask(r, c);
                continue;
            case void_fill_code::algorithmic:      ++res.n_filled_algorithmic; break;
            case void_fill_code::secondary_delta:  ++res.n_secondary_delta;    break;
            case void_fill_code::secondary_direct: ++res.n_secondary_direct;   break;
            case void_fill_code::flat_minimum:     ++res.n_flat_minimum;       break;
            case void_fill_code::left_nodata:      ++res.n_left;               break;
            case void_fill_code::sea:              ++res.n_sea;                break;
            default:
                throw std::logic_error("lsdtt::fill_voids: unclassified void cell");
            }
            ++res.n_void;
            if (code == void_fill_code::left_nodata || code == void_fill_code::sea)
                dem(r, c) = nodata_f;
            else
                out_mask(r, c) = 1;
        }
    res.n_filled_secondary = res.n_secondary_delta + res.n_secondary_direct;

    std::ostringstream os;
    os << "Void fill (" << options.method << ", scope " << options.scope << "): "
       << res.n_void << " void cell(s); filled " << res.n_filled_algorithmic
       << " algorithmic, " << res.n_secondary_delta << " secondary+delta, "
       << res.n_secondary_direct << " secondary direct, " << res.n_flat_minimum
       << " flat minimum; " << res.n_sea << " sea; " << res.n_left << " left nodata";
    if (method == void_fill_method::delta_surface)
        os << "; rim " << res.n_rim << " (" << res.n_rim_no_delta << " no delta, "
           << res.n_rim_rejected << " rejected), median delta " << res.rim_delta_median
           << " m, MAD " << res.rim_delta_mad << " m; CG " << res.solver_iterations
           << " iterations, relative residual " << res.solver_residual;
    os << note;
    res.summary = os.str();

    res.filled = lsdtt_raster_cpu(std::move(dem.get_vector()),
                                  std::move(out_mask.get_vector()), meta);
    return res;
}

} // namespace lsdtt
