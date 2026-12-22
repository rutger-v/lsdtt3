// test_fill_closed_edges.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Rutger Vervoordeldonk
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// fill_pits(raster, min_slope, boundary_conditions) seeds the flood only from
// the edges the router lets water leave through.
//
// The bug: without a periodic edge the boundary-conditions overload deferred
// to the plain fill, which seeds the whole border. A hollow against a no-flux
// ('n') edge was then a seed and never raised, while the router, which does
// not let water leave through 'n', found no downhill neighbour for it and
// failed with "could not assign a receiver".
//
// The rule: a border cell is a seed if and only if it lies on an 'o' or 'b'
// edge. A corner between an exit edge and a closed edge is a seed (the router
// lets it drain straight out through the exit edge); a corner between two
// closed edges is not.
//
//   C1  the fixture exercises the case: the plain fill leaves a hollow on the
//       no-flux edge that the router cannot route
//   C2  the boundary-aware fill raises that hollow, the router builds, and
//       every outlet lies on the open edge
//   C3  the same at min_slope 0: the hollow is raised to its spill level
//   C4  a string of only 'o' and 'b' is bitwise the plain fill
//   C5  corner 'o' + 'n': a pit in that corner is a seed (not raised) and is
//       an outlet of the router
//   C6  corner 'n' + 'n': a pit in that corner is raised, and the router
//       drains it to the open edge
//   C7  no exit edge: 'nnnn' and 'npnp' throw; 'nnnn' with interior nodata
//       fills without throwing
//   C8  the barnes2014b options refuse an 'n' edge
//
// Usage: lsdtt-test-fill-closed-edges
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstring>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_flowinfo_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_flat_resolution_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_flow_preprocessing_cpu.hpp"

namespace
{

int g_checks   = 0;
int g_failures = 0;

void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok) { ++g_failures; std::cout << "  FAIL: " << what << "\n"; }
    else     { std::cout << "  ok  : " << what << "\n"; }
}

constexpr int    kRows = 30;
constexpr int    kCols = 20;
constexpr double kCell = 10.0;

std::size_t at(int r, int c) { return static_cast<std::size_t>(r) * kCols + c; }

lsdtt::lsdtt_raster_cpu make_raster(const std::vector<float>&        z,
                                    const std::vector<std::uint8_t>& mask)
{
    lsdtt::lsdtt_raster_meta meta;
    meta.n_rows = kRows; meta.n_cols = kCols; meta.cell_size = kCell;
    meta.x_min = 0.0; meta.y_min = 0.0; meta.no_data_value = -9999.0;
    return lsdtt::lsdtt_raster_cpu(std::vector<float>(z), std::vector<std::uint8_t>(mask), meta);
}

lsdtt::lsdtt_raster_cpu make_raster(const std::vector<float>& z)
{
    return make_raster(z, std::vector<std::uint8_t>(z.size(), 1u));
}

// A plane falling to the south with a gentle bowl towards the east edge, and a
// closed hollow dug into the east edge half way down. Routed 'nnon', water can
// leave only through the south edge, so the hollow must be filled to spill.
constexpr int   kHollowRow = 12;
constexpr float kHollowDepth = 1.0f;

std::vector<float> east_hollow_heights()
{
    std::vector<float> z(static_cast<std::size_t>(kRows) * kCols);
    for (int r = 0; r < kRows; ++r)
        for (int c = 0; c < kCols; ++c)
            z[at(r, c)] = static_cast<float>(100.0 - 0.5 * r - 0.05 * c);
    z[at(kHollowRow, kCols - 1)] -= kHollowDepth;
    return z;
}

// A bowl whose lowest cell is the north-east corner.
std::vector<float> ne_corner_pit_heights()
{
    std::vector<float> z(static_cast<std::size_t>(kRows) * kCols);
    for (int r = 0; r < kRows; ++r)
        for (int c = 0; c < kCols; ++c)
        {
            const double dr = r;
            const double dc = (kCols - 1) - c;
            z[at(r, c)] = static_cast<float>(50.0 + std::sqrt(dr * dr + dc * dc));
        }
    return z;
}

bool router_builds(const lsdtt::lsdtt_raster_cpu& filled, const std::string& bc,
                   std::string* error = nullptr)
{
    try
    {
        lsdtt::lsdtt_flowinfo_options fi;
        fi.boundary_conditions = bc;
        const lsdtt::lsdtt_flowinfo flow(filled.get_data_array(), filled.get_mask_array(),
                                         filled.get_meta(), fi);
        return flow.n_outlets() > 0;
    }
    catch (const std::exception& e)
    {
        if (error != nullptr) *error = e.what();
        return false;
    }
}

// True when the router builds and every outlet satisfies on_edge(row, col).
template <class OnEdge>
bool outlets_only_on(const lsdtt::lsdtt_raster_cpu& filled, const std::string& bc,
                     OnEdge on_edge)
{
    lsdtt::lsdtt_flowinfo_options fi;
    fi.boundary_conditions = bc;
    const lsdtt::lsdtt_flowinfo flow(filled.get_data_array(), filled.get_mask_array(),
                                     filled.get_meta(), fi);
    for (int r = 0; r < kRows; ++r)
        for (int c = 0; c < kCols; ++c)
            if (flow.is_outlet(static_cast<std::int64_t>(at(r, c))) && !on_edge(r, c))
                return false;
    return true;
}

bool same_bits(const lsdtt::lsdtt_raster_cpu& a, const lsdtt::lsdtt_raster_cpu& b)
{
    const std::vector<float>& x = a.get_data_array().get_vector();
    const std::vector<float>& y = b.get_data_array().get_vector();
    if (x.size() != y.size()) return false;
    for (std::size_t i = 0; i < x.size(); ++i)
        if (std::memcmp(&x[i], &y[i], sizeof(float)) != 0) return false;
    return a.get_mask_array().get_vector() == b.get_mask_array().get_vector();
}

template <class Exception, class F>
bool throws_containing(F f, const std::string& needle)
{
    try { f(); }
    catch (const Exception& e) { return std::string(e.what()).find(needle) != std::string::npos; }
    catch (...) { return false; }
    return false;
}

float value(const lsdtt::lsdtt_raster_cpu& r, int row, int col)
{
    return r.get_data_array().get_vector()[at(row, col)];
}

} // namespace

int main()
{
    using namespace lsdtt;
    const float slope = 1.0e-4f;

    // ---- C1 / C2 / C3: hollow on a no-flux edge ----------------------------
    {
        std::cout << "C1-C3 hollow on the no-flux east edge, 'nnon'\n";
        const lsdtt_raster_cpu raw = make_raster(east_hollow_heights());

        std::string err;
        const lsdtt_raster_cpu plain = fill_pits(raw, slope);
        check(!router_builds(plain, "nnon", &err) &&
                  err.find("could not assign a receiver") != std::string::npos,
              "C1 plain fill (whole border seeded) leaves the hollow unroutable: " + err);

        const lsdtt_raster_cpu filled = fill_pits(raw, slope, std::string("nnon"));
        check(value(filled, kHollowRow, kCols - 1) > value(raw, kHollowRow, kCols - 1),
              "C2 the hollow is raised");
        check(router_builds(filled, "nnon", &err), "C2 the router builds " + err);
        check(outlets_only_on(filled, "nnon", [](int r, int) { return r == kRows - 1; }),
              "C2 every outlet is on the open south edge");

        // At min_slope 0 the hollow fills to the level of its lowest rim cell
        // that is not itself raised (the cell up-slope of it on the edge).
        const lsdtt_raster_cpu flat = fill_pits(raw, 0.0f, std::string("nnon"));
        const float spill = value(raw, kHollowRow + 1, kCols - 1);
        check(value(flat, kHollowRow, kCols - 1) >= spill,
              "C3 min_slope 0: the hollow is raised to its spill level");
    }

    // ---- C4: all exits is the plain fill -----------------------------------
    {
        std::cout << "C4 only 'o' and 'b' edges\n";
        const lsdtt_raster_cpu raw = make_raster(east_hollow_heights());
        for (const std::string bc : {"oooo", "bobo", "bbbb"})
        {
            check(same_bits(fill_pits(raw, slope, bc), fill_pits(raw, slope)),
                  "C4 '" + bc + "' is bitwise the plain fill (min_slope 1e-4)");
            check(same_bits(fill_pits(raw, 0.0f, bc), fill_pits(raw, 0.0f)),
                  "C4 '" + bc + "' is bitwise the plain fill (min_slope 0)");
        }
    }

    // ---- C5 / C6: corners ---------------------------------------------------
    {
        std::cout << "C5-C6 a pit in the north-east corner\n";
        const lsdtt_raster_cpu raw = make_raster(ne_corner_pit_heights());
        const float corner_raw = value(raw, 0, kCols - 1);

        // 'onnn': the corner is on the open north edge and the no-flux east edge.
        const lsdtt_raster_cpu on = fill_pits(raw, slope, std::string("onnn"));
        check(value(on, 0, kCols - 1) == corner_raw,
              "C5 corner 'o' + 'n' is a seed and is not raised");
        check(outlets_only_on(on, "onnn", [](int r, int) { return r == 0; }),
              "C5 every outlet is on the open north edge");
        {
            lsdtt_flowinfo_options fi;
            fi.boundary_conditions = "onnn";
            const lsdtt_flowinfo flow(on.get_data_array(), on.get_mask_array(), on.get_meta(), fi);
            check(flow.is_outlet(static_cast<std::int64_t>(at(0, kCols - 1))),
                  "C5 the corner is an outlet of the router");
        }

        // 'nnno': both edges of the corner are closed; only the west edge is open.
        const lsdtt_raster_cpu nn = fill_pits(raw, slope, std::string("nnno"));
        check(value(nn, 0, kCols - 1) > corner_raw, "C6 corner 'n' + 'n' is raised");
        std::string err;
        check(router_builds(nn, "nnno", &err), "C6 the router builds " + err);
        check(outlets_only_on(nn, "nnno", [](int, int c) { return c == 0; }),
              "C6 every outlet is on the open west edge");
    }

    // ---- C7: no exit edge --------------------------------------------------
    {
        std::cout << "C7 no exit edge\n";
        const lsdtt_raster_cpu raw = make_raster(east_hollow_heights());
        for (const std::string bc : {"nnnn", "npnp"})
            check(throws_containing<std::runtime_error>(
                      [&] { (void)fill_pits(raw, slope, bc); }, "no drainage exit"),
                  "C7 '" + bc + "' throws: no drainage exit");

        std::vector<std::uint8_t> mask(static_cast<std::size_t>(kRows) * kCols, 1u);
        std::vector<float> z = east_hollow_heights();
        for (int r = 14; r < 17; ++r)
            for (int c = 8; c < 11; ++c) { mask[at(r, c)] = 0; z[at(r, c)] = -9999.0f; }
        const lsdtt_raster_cpu holed = make_raster(z, mask);
        bool ok = true;
        try { (void)fill_pits(holed, slope, std::string("nnnn")); }
        catch (...) { ok = false; }
        check(ok, "C7 'nnnn' with interior nodata fills (the void is the exit)");
    }

    // ---- C8: barnes2014b refuses 'n' ---------------------------------------
    {
        std::cout << "C8 barnes2014b and a no-flux edge\n";
        const lsdtt_raster_cpu raw = make_raster(east_hollow_heights());
        for (const auto choice : {flat_resolution_choice::barnes2014b_gradient,
                                  flat_resolution_choice::barnes2014b_float_step})
            check(throws_containing<std::invalid_argument>(
                      [&] { (void)fill_pits(raw, slope, std::string("nnon"), choice); },
                      "does not support no-flux boundary_conditions"),
                  std::string("C8 ") + flat_resolution_choice_name(choice) + " with 'nnon' throws");
    }

    std::cout << "\n" << (g_checks - g_failures) << "/" << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}
