// lsdtt_nested_extrema.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Nested square-window extremes by 3-point dilation steps.
//
// M_k is the maximum (or minimum, or byte-OR) of a field over the square of
// half-width delta_k, (2 delta_k + 1)^2 cells, centred on each cell. One step
// takes M_k to the field of half-width delta_k + D:
//
//     M_{k+1}(i, j) = max over a, b in {-D, 0, +D} of M_k(i + a, j + b)
//
// done separably (a row pass into a scratch field, then a column pass back).
// It is EXACT when D <= 2 delta_k + 1: the nine shifted squares of side
// 2 delta_k + 1 then tile the square of side 2 (delta_k + D) + 1 with no gap.
// So each step costs two comparisons per axis per cell, whatever the window
// size, and reuses the previous scale. The field itself is M_0 (delta = 0), so
// the first exact step reaches delta = 1; plan_nested_extrema_steps() inserts
// the unrecorded intermediate steps (0 -> 1 -> 4 -> 13 -> ...) a requested
// radius needs. A direct step that is not exact throws.
//
// EDGES, per axis:
//   periodic      indices wrap modulo n. A window wider than the axis covers
//                 the whole axis (with repeats), which is what the brute-force
//                 modulo window gives too.
//   non-periodic  the shifted index is CLAMPED to [0, n - 1]. The result is
//                 then exactly the extreme over the window truncated to the
//                 domain: if i + D >= n then n - 1 - i < D <= 2 delta + 1, so
//                 the window already held at n - 1, [n - 1 - delta, n - 1],
//                 closes the gap between the window at i and the edge.
// Periodicity comes from the NESW boundary_conditions string ('p' periodic;
// o, n, b are non-periodic); a north/south or east/west periodic mismatch is an
// error, as it is for flow routing.
//
// NODATA is not handled here: the caller substitutes -infinity into a max field
// and +infinity into a min field (they then never win), and dilates a uint8
// "is nodata" field with nested_or_step to learn which windows contain nodata.
//
// DETERMINISM. max, min and OR are exact and order-independent, so the result
// is bitwise identical for any thread count. (The only order dependence is
// max(-0, +0), which returns whichever operand comes first; brute-force
// references that compare bits should avoid signed zeros.) NaN is not supported:
// substitute it before calling.
//
// THREADING. Both passes run OpenMP over rows. The column pass combines three
// whole rows (i - D, i, i + D) element by element, so it streams contiguous
// memory and needs no column blocking. Header-only: the pragmas take effect in
// translation units built with OpenMP (lsdtt3_cpu and everything linked to it).
// -----------------------------------------------------------------------------

#pragma once

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "lsdtt_boundary_conditions.hpp"
#include "lsdtt_thread_utils.hpp"

namespace lsdtt
{

// -----------------------------------------------------------------------------
// Which axes wrap. periodic_rows: north and south are periodic, so the ROW index
// wraps; periodic_cols: east and west are periodic, so the COLUMN index wraps.
// -----------------------------------------------------------------------------
struct nested_extrema_wrap
{
    bool periodic_rows = false;
    bool periodic_cols = false;
};

// Parses a four-character NESW boundary_conditions string (o, n, p, b; case
// folded). Throws std::invalid_argument on a wrong length, an unknown code, or a
// north/south or east/west periodic mismatch.
inline nested_extrema_wrap nested_extrema_wrap_from_boundary_conditions(
    const std::string& boundary_conditions)
{
    const lsdtt_boundary_parse p =
        parse_boundary_codes(boundary_conditions, "onpb", true);
    if (p.result == lsdtt_boundary_parse::status::wrong_length)
        throw std::invalid_argument(
            "boundary_conditions must be four characters (north, east, south, "
            "west), got \"" + boundary_conditions + "\"");
    if (p.result == lsdtt_boundary_parse::status::invalid_code)
        throw std::invalid_argument(
            "boundary_conditions \"" + boundary_conditions + "\": code '" +
            std::string(1, boundary_conditions[p.bad_index]) +
            "' is not one of o, n, p, b");
    if (p.periodic_ns_mismatch)
        throw std::invalid_argument(
            "boundary_conditions \"" + boundary_conditions + "\": north and "
            "south must both be periodic (p) or both non-periodic");
    if (p.periodic_ew_mismatch)
        throw std::invalid_argument(
            "boundary_conditions \"" + boundary_conditions + "\": east and "
            "west must both be periodic (p) or both non-periodic");

    nested_extrema_wrap w;
    w.periodic_rows = (p.codes[0] == 'p');
    w.periodic_cols = (p.codes[1] == 'p');
    return w;
}

// True when one step from half-width from_radius to to_radius is exact.
[[nodiscard]] inline bool nested_extrema_step_is_exact(int from_radius, int to_radius)
{
    return from_radius >= 0 && to_radius > from_radius &&
           static_cast<long long>(to_radius) - from_radius
               <= 2LL * from_radius + 1;
}

// -----------------------------------------------------------------------------
// One step of a chain. requested_index is the position of to_radius in the
// requested radii, or -1 for an intermediate step that is not to be recorded.
// -----------------------------------------------------------------------------
struct nested_extrema_step
{
    int from_radius     = 0;
    int to_radius       = 0;
    int requested_index = -1;
};

// Plans a chain of exact steps from the field itself (radius 0) through every
// requested radius. radii must be >= 1 and strictly increasing; throws
// std::invalid_argument otherwise. Where a requested radius is out of reach of
// one exact step, the chain inserts the largest exact steps (delta -> 3 delta + 1)
// until it is within reach: {1, 2, 3, 4, 5, 7, 11, 16} needs none, {13} needs
// 0 -> 1 -> 4 -> 13.
[[nodiscard]] inline std::vector<nested_extrema_step> plan_nested_extrema_steps(
    const std::vector<int>& radii)
{
    if (radii.empty())
        throw std::invalid_argument("plan_nested_extrema_steps: no radii given");

    std::vector<nested_extrema_step> steps;
    long long current = 0;
    for (std::size_t k = 0; k < radii.size(); ++k)
    {
        const long long target = radii[k];
        if (target < 1)
            throw std::invalid_argument(
                "plan_nested_extrema_steps: radii must be >= 1");
        if (target <= current)
            throw std::invalid_argument(
                "plan_nested_extrema_steps: radii must be strictly increasing");

        while (target - current > 2 * current + 1)
        {
            const long long next = 3 * current + 1;
            steps.push_back({static_cast<int>(current), static_cast<int>(next), -1});
            current = next;
        }
        steps.push_back({static_cast<int>(current), static_cast<int>(target),
                         static_cast<int>(k)});
        current = target;
    }
    return steps;
}

namespace nested_extrema_detail
{

// Index i + offset mapped into [0, n): wrapped when periodic, clamped otherwise.
inline int shifted_index(int i, long long offset, int n, bool periodic)
{
    long long j = static_cast<long long>(i) + offset;
    if (periodic)
    {
        j %= n;
        if (j < 0) j += n;
        return static_cast<int>(j);
    }
    if (j < 0)      return 0;
    if (j > n - 1)  return n - 1;
    return static_cast<int>(j);
}

template <typename T, typename Combine>
void dilation_step(std::vector<T>&            field,
                   std::vector<T>&            scratch,
                   int                        n_rows,
                   int                        n_cols,
                   int                        from_radius,
                   int                        to_radius,
                   const nested_extrema_wrap& wrap,
                   int                        n_threads,
                   const char*                caller,
                   Combine                    combine)
{
    if (n_rows < 1 || n_cols < 1)
        throw std::invalid_argument(std::string(caller) +
                                    ": n_rows and n_cols must be >= 1");
    const std::size_t n_cells =
        static_cast<std::size_t>(n_rows) * static_cast<std::size_t>(n_cols);
    if (field.size() != n_cells)
        throw std::invalid_argument(std::string(caller) +
                                    ": field size is not n_rows * n_cols");
    if (!nested_extrema_step_is_exact(from_radius, to_radius))
        throw std::invalid_argument(
            std::string(caller) + ": step from half-width " +
            std::to_string(from_radius) + " to " + std::to_string(to_radius) +
            " is not exact (needs 0 < D <= 2 * from_radius + 1); plan the chain "
            "with plan_nested_extrema_steps");

    const int d = to_radius - from_radius;
    scratch.resize(n_cells);

    // Columns [c_lo, c_hi) have both shifted neighbours inside the row; the
    // rest go through the index tables.
    std::vector<int> col_minus(static_cast<std::size_t>(n_cols));
    std::vector<int> col_plus(static_cast<std::size_t>(n_cols));
    for (int c = 0; c < n_cols; ++c)
    {
        col_minus[c] = shifted_index(c, -d, n_cols, wrap.periodic_cols);
        col_plus[c]  = shifted_index(c,  d, n_cols, wrap.periodic_cols);
    }
    const int c_lo = (d < n_cols) ? d : n_cols;
    const int c_hi = (n_cols - d > c_lo) ? n_cols - d : c_lo;

    std::vector<int> row_minus(static_cast<std::size_t>(n_rows));
    std::vector<int> row_plus(static_cast<std::size_t>(n_rows));
    for (int r = 0; r < n_rows; ++r)
    {
        row_minus[r] = shifted_index(r, -d, n_rows, wrap.periodic_rows);
        row_plus[r]  = shifted_index(r,  d, n_rows, wrap.periodic_rows);
    }

    const int threads = resolve_thread_count(n_threads);
    (void)threads;
    const std::size_t stride = static_cast<std::size_t>(n_cols);

    // Row pass: field -> scratch.
    #pragma omp parallel for schedule(static) num_threads(threads)
    for (int r = 0; r < n_rows; ++r)
    {
        const T* in  = field.data()   + static_cast<std::size_t>(r) * stride;
        T*       out = scratch.data() + static_cast<std::size_t>(r) * stride;
        for (int c = 0; c < c_lo; ++c)
            out[c] = combine(in[c], combine(in[col_minus[c]], in[col_plus[c]]));
        for (int c = c_lo; c < c_hi; ++c)
            out[c] = combine(in[c], combine(in[c - d], in[c + d]));
        for (int c = c_hi; c < n_cols; ++c)
            out[c] = combine(in[c], combine(in[col_minus[c]], in[col_plus[c]]));
    }

    // Column pass: scratch -> field, three whole rows at a time.
    #pragma omp parallel for schedule(static) num_threads(threads)
    for (int r = 0; r < n_rows; ++r)
    {
        const T* mid = scratch.data() + static_cast<std::size_t>(r) * stride;
        const T* up  = scratch.data() + static_cast<std::size_t>(row_minus[r]) * stride;
        const T* dn  = scratch.data() + static_cast<std::size_t>(row_plus[r]) * stride;
        T*       out = field.data()   + static_cast<std::size_t>(r) * stride;
        for (int c = 0; c < n_cols; ++c)
            out[c] = combine(mid[c], combine(up[c], dn[c]));
    }
}

} // namespace nested_extrema_detail

// -----------------------------------------------------------------------------
// One exact step, in place: field holds the half-width from_radius extreme on
// entry and the half-width to_radius extreme on return. scratch is resized to
// the field. n_threads <= 0 uses all threads (resolve_thread_count). Throws
// std::invalid_argument on a size mismatch or a step that is not exact.
// -----------------------------------------------------------------------------
template <typename T>
void nested_max_step(std::vector<T>& field, std::vector<T>& scratch,
                     int n_rows, int n_cols, int from_radius, int to_radius,
                     const nested_extrema_wrap& wrap, int n_threads = 0)
{
    static_assert(std::is_arithmetic<T>::value, "nested_max_step needs an arithmetic type");
    nested_extrema_detail::dilation_step(
        field, scratch, n_rows, n_cols, from_radius, to_radius, wrap, n_threads,
        "nested_max_step", [](T a, T b) { return (b > a) ? b : a; });
}

template <typename T>
void nested_min_step(std::vector<T>& field, std::vector<T>& scratch,
                     int n_rows, int n_cols, int from_radius, int to_radius,
                     const nested_extrema_wrap& wrap, int n_threads = 0)
{
    static_assert(std::is_arithmetic<T>::value, "nested_min_step needs an arithmetic type");
    nested_extrema_detail::dilation_step(
        field, scratch, n_rows, n_cols, from_radius, to_radius, wrap, n_threads,
        "nested_min_step", [](T a, T b) { return (b < a) ? b : a; });
}

// Bitwise OR over the window; with a 0/1 "is nodata" byte field this gives
// "window contains nodata".
template <typename T>
void nested_or_step(std::vector<T>& field, std::vector<T>& scratch,
                    int n_rows, int n_cols, int from_radius, int to_radius,
                    const nested_extrema_wrap& wrap, int n_threads = 0)
{
    static_assert(std::is_integral<T>::value, "nested_or_step needs an integral type");
    nested_extrema_detail::dilation_step(
        field, scratch, n_rows, n_cols, from_radius, to_radius, wrap, n_threads,
        "nested_or_step", [](T a, T b) { return static_cast<T>(a | b); });
}

} // namespace lsdtt
