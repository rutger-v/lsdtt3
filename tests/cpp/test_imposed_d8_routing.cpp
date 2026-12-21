// test_imposed_d8_routing.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Tests for imposed D8 routing: lsdtt_flowinfo_options::imposed_d8_directions,
// imposed_d8_directions_from_arcmap_raster
// (src/cpu/lsdtt_arcmap_d8_cpu.hpp) and the OCN generator's
// get_arcmap_d8_flowdirection_raster.
//
// The ArcMap code table is written out here as a literal ({64, 128, 1, 2, 4,
// 8, 16, 32} for N, NE, E, SE, S, SW, W, NW), independent of the table in
// src/utils/lsdtt_grid_neighbours.hpp.
//
// Modes (argv[1]):
//   round_trip  steepest-descent routing of filled red-noise DEMs (oooo, with a
//               nodata hole; popo periodic) -> ArcMap codes -> imposed routing:
//               receivers, directions, outlets and s-vector sizes identical;
//               and identical again when the DEM given to the imposed run is
//               replaced by a constant (routing no longer reads elevations).
//   rules       hand grids: 0 = outlet; off-grid through 'o' = outlet, through
//               'n' = error, through 'p' = wrap; into nodata = outlet, or error
//               when interior_nodata_is_outlet is false; 'b' edge cells and
//               forced outlets stay outlets; bad internal code, wrong size and a
//               2-cell cycle throw with their messages.
//               Also: lsdtt_d8_from_arcmap_d8_raster = the flow's own
//               get_d8_flow_direction_raster (bitwise); make_flow_base_from_arcmap_d8
//               with no DEM = steepest descent; and the same through a GeoTIFF
//               written by print_arcmap_d8_flowdirection and read back.
//   converter   lsdtt_d8_from_arcmap_d8_raster on a hand raster;
//               imposed_d8_directions_from_arcmap_raster: grid mismatch,
//               missing direction, non-codes (3, 256, 1.5, -1) refused with the
//               value and cell; DEM nodata cells ignored; counts.
//   ocn_graph   OCN generator receivers written as ArcMap codes and imposed:
//               every land cell's receiver equals the OCN receiver (round-trip
//               fidelity exactly 1, where DEM steepest descent gives < 1);
//               single_south rectangle, island all_coast (sea nodata), and
//               periodic columns (opop).
//
// Prints one line per failed check and "RESULT: PASS|FAIL".
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstring>
#include <filesystem>
#include <cstdint>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/core/lsdtt_data_loader.hpp"
#include "../../src/cpu/lsdtt_flowinfo_cpu.hpp"
#include "../../src/cpu/lsdtt_arcmap_d8_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_flow_preprocessing_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_synthetic_surfaces_cpu.hpp"
#include "../../src/cpu/lsdtt_synthetic_network_cpu.hpp"

using namespace lsdtt;

namespace
{

int g_failures = 0;
int g_checks   = 0;

void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok)
    {
        ++g_failures;
        std::cout << "FAIL: " << what << "\n";
    }
}

template <typename F>
void expect_throw(F f, const std::string& fragment, const std::string& what)
{
    std::string msg;
    bool threw = false;
    try { f(); }
    catch (const std::exception& e) { threw = true; msg = e.what(); }
    const bool ok = threw && msg.find(fragment) != std::string::npos;
    if (!ok) std::cout << "  " << what << ": message was \"" << msg << "\"\n";
    check(ok, what + " throws containing \"" + fragment + "\"");
}

// Independent literal tables: d8_clockwise order N, NE, E, SE, S, SW, W, NW.
constexpr int k_arcmap[8] = {64, 128, 1, 2, 4, 8, 16, 32};
constexpr int k_dr[8]     = {-1, -1, 0, 1, 1, 1, 0, -1};
constexpr int k_dc[8]     = {0, 1, 1, 1, 0, -1, -1, -1};

lsdtt_raster_meta make_meta(int nr, int nc, double dx = 10.0)
{
    lsdtt_raster_meta m;
    m.n_rows = nr;
    m.n_cols = nc;
    m.cell_size = dx;
    m.no_data_value = -9999.0;
    m.set_default_synthetic_georeference();
    return m;
}

lsdtt_flowinfo_options base_opts(const std::string& bc)
{
    lsdtt_flowinfo_options o;
    o.boundary_conditions = bc;
    o.n_threads = 1;
    o.build_topological_order = true;
    o.build_s_vector = true;
    return o;
}

// ArcMap raster of a built flow's receivers (outlets 0, invalid cells nodata).
lsdtt_raster_cpu arcmap_of(const lsdtt_flowinfo& f, const lsdtt_raster_meta& m)
{
    const std::size_t n = static_cast<std::size_t>(m.n_rows) * m.n_cols;
    std::vector<float> d(n, -9999.0f);
    std::vector<std::uint8_t> mk(n, 0);
    for (std::int64_t i = 0; i < static_cast<std::int64_t>(n); ++i)
    {
        if (!f.is_valid_cell(i)) continue;
        mk[static_cast<std::size_t>(i)] = 1;
        d[static_cast<std::size_t>(i)] =
            f.is_outlet(i) ? 0.0f : static_cast<float>(k_arcmap[f.receiver_dir_of(i)]);
    }
    return lsdtt_raster_cpu(std::move(d), std::move(mk), m);
}

// Compare two flows cell by cell; returns the number of differing cells.
std::int64_t n_differences(const lsdtt_flow_base& a, const lsdtt_flow_base& b)
{
    std::int64_t nd = 0;
    for (std::int64_t i = 0; i < static_cast<std::int64_t>(a.full_grid_size()); ++i)
    {
        if (a.is_valid_cell(i) != b.is_valid_cell(i)) { ++nd; continue; }
        if (!a.is_valid_cell(i)) continue;
        if (a.receiver_of(i) != b.receiver_of(i) || a.receiver_dir_of(i) != b.receiver_dir_of(i) ||
            a.is_outlet(i) != b.is_outlet(i) || a.s_vector_size(i) != b.s_vector_size(i))
            ++nd;
    }
    return nd;
}

lsdtt_raster_cpu filled_red_noise(int nr, int nc, unsigned seed, const std::string& bc, bool hole)
{
    lsdtt_raster_cpu noise = generate_red_noise_surface(nr, nc, 10.0, seed, 0.0, 3.0, 6, 1);
    std::vector<float> d = noise.get_data();
    std::vector<std::uint8_t> mk(noise.get_mask());
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
            d[static_cast<std::size_t>(r) * nc + c] += static_cast<float>(50.0 + 0.3 * std::min(r, nr - 1 - r));
    if (hole)
        for (int r = nr / 3; r < nr / 3 + 6; ++r)
            for (int c = nc / 2; c < nc / 2 + 5; ++c) mk[static_cast<std::size_t>(r) * nc + c] = 0;
    lsdtt_raster_meta m = noise.get_meta();
    m.set_default_synthetic_georeference();
    return fill_pits(lsdtt_raster_cpu(std::move(d), std::move(mk), m), 1e-4f, bc, 1);
}

// =============================================================================
void run_round_trip()
{
    struct rt_case { std::string bc; bool hole; unsigned seed; };
    for (const rt_case& rc : {rt_case{"oooo", false, 3}, rt_case{"oooo", true, 5},
                              rt_case{"popo", false, 7}, rt_case{"opop", true, 9}})
    {
        const std::string l = rc.bc + (rc.hole ? " with nodata hole" : "") + " seed " +
                              std::to_string(rc.seed);
        const lsdtt_raster_cpu dem = filled_red_noise(57, 64, rc.seed, rc.bc, rc.hole);
        const lsdtt_flowinfo sd(dem.get_data_array(), dem.get_mask_array(), dem.get_meta(),
                                base_opts(rc.bc));
        const lsdtt_raster_cpu arc = arcmap_of(sd, dem.get_meta());
        const lsdtt_imposed_d8_directions imp = imposed_d8_directions_from_arcmap_raster(arc, dem);
        check(imp.n_outlet_cells == static_cast<std::int64_t>(sd.n_outlets()),
              l + ": outlet codes = steepest-descent outlets (" + std::to_string(sd.n_outlets()) + ")");
        check(imp.n_direction_cells + imp.n_outlet_cells == sd.n_valid_cells(),
              l + ": every valid cell coded");

        lsdtt_flowinfo_options o = base_opts(rc.bc);
        o.imposed_d8_directions = imp.codes;
        const lsdtt_flowinfo im(dem.get_data_array(), dem.get_mask_array(), dem.get_meta(), o);
        const std::int64_t nd = n_differences(sd, im);
        check(nd == 0, l + ": imposed = steepest descent at every cell (" + std::to_string(nd) +
                           " differ)");

        // Constant DEM: steepest descent could not route it, imposed routing must
        // give the same graph.
        const std::size_t n = dem.get_data().size();
        const lsdtt_raster_cpu flat(std::vector<float>(n, 100.0f),
                                    std::vector<std::uint8_t>(dem.get_mask()), dem.get_meta());
        const lsdtt_flowinfo imf(flat.get_data_array(), flat.get_mask_array(), flat.get_meta(), o);
        check(n_differences(sd, imf) == 0, l + ": imposed routing ignores elevations (constant DEM)");

        // Ingest: ArcMap -> lsdtt3 D8 raster = the flow's own D8 raster, bitwise.
        const lsdtt_raster_cpu native = lsdtt_d8_from_arcmap_d8_raster(arc);
        const lsdtt_raster_result own = sd.get_d8_flow_direction_raster();
        check(native.get_mask() == own.mask &&
                  std::memcmp(native.get_data().data(), own.data.data(), own.data.size() * sizeof(float)) == 0,
              l + ": lsdtt_d8_from_arcmap_d8_raster = get_d8_flow_direction_raster, bitwise");

        // A flow object from the ArcMap raster alone (no DEM).
        const std::unique_ptr<lsdtt_flow_base> fa = make_flow_base_from_arcmap_d8(arc, base_opts(rc.bc));
        check(n_differences(sd, *fa) == 0, l + ": make_flow_base_from_arcmap_d8 (no DEM) = steepest descent");

        // Through the file writer: print_arcmap_d8_flowdirection -> GeoTIFF -> read -> ingest.
        const std::filesystem::path tmp = std::filesystem::temp_directory_path() /
            ("lsdtt_test_arcmap_d8_" + std::to_string(rc.seed) + ".tif");
        sd.print_arcmap_d8_flowdirection(tmp.string(), raster_output_format::gtiff);
        lsdtt_data_loader ld;
        ld.open_raster(tmp.string());
        const lsdtt_raster_cpu from_file(ld.read_full());
        std::filesystem::remove(tmp);
        const std::unique_ptr<lsdtt_flow_base> ff = make_flow_base_from_arcmap_d8(from_file, base_opts(rc.bc));
        check(n_differences(sd, *ff) == 0,
              l + ": print_arcmap_d8_flowdirection file read back and ingested = steepest descent");
    }
}

// =============================================================================
// Hand grids. A 3 x 4 grid, codes in d8_clockwise (0 N .. 7 NW), 255 outlet.
void run_rules()
{
    const lsdtt_raster_meta m = make_meta(3, 4);
    const std::size_t n = 12;
    const lsdtt_raster_cpu dem(std::vector<float>(n, 1.0f), std::vector<std::uint8_t>(n, 1), m);
    auto build = [&](const std::vector<std::uint8_t>& codes, const std::string& bc,
                     const std::vector<std::uint8_t>& mask, bool nodata_outlet = true,
                     std::vector<std::int64_t> forced = {}) {
        lsdtt_flowinfo_options o = base_opts(bc);
        o.imposed_d8_directions = codes;
        o.interior_nodata_is_outlet = nodata_outlet;
        o.forced_outlet_flats = forced;
        const lsdtt_raster_cpu r(std::vector<float>(n, 1.0f), std::vector<std::uint8_t>(mask), m);
        return std::make_unique<lsdtt_flowinfo>(r.get_data_array(), r.get_mask_array(), m, o);
    };
    const std::vector<std::uint8_t> all(n, 1);
    // Everything flows east along its row; the east column is coded outlet.
    std::vector<std::uint8_t> east(n, 2);
    for (int r = 0; r < 3; ++r) east[static_cast<std::size_t>(r) * 4 + 3] = 255;
    {
        auto f = build(east, "oooo", all);
        bool ok = true;
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 4; ++c)
            {
                const std::int64_t i = r * 4 + c;
                ok = ok && (c == 3 ? f->is_outlet(i) : f->receiver_of(i) == i + 1);
            }
        check(ok && f->n_outlets() == 3, "east rows: receivers i+1, code 255 = outlet");
        check(f->s_vector_size(3) == 4, "east rows: the outlet drains its row (4 cells)");
    }
    {
        // East column pointing east (off grid): 'o' -> outlet; 'n' -> error; 'p' -> wrap.
        std::vector<std::uint8_t> off(n, 2);
        auto f = build(off, "oooo", all);
        check(f->n_outlets() == 3 && f->is_outlet(3) && f->is_outlet(7) && f->is_outlet(11),
              "off-grid step through an 'o' edge = outlet");
        expect_throw([&] { (void)build(off, "onoo", all); },
                     "row 0, col 3 leaves the grid through a no-flux ('n') boundary",
                     "off-grid step through an 'n' edge");
        expect_throw([&] { (void)build(off, "opop", all); }, "contain a cycle",
                     "all-east on a periodic row (every row a loop)");
        // Periodic wrap without a cycle: row 0 cells 0..2 east, cell 3 east wraps to
        // cell 0? That is a cycle too; instead: col 3 east wraps to col 0, which is
        // coded south, and the south row is coded outlet.
        std::vector<std::uint8_t> wrap(n, 4);   // all south
        wrap[3] = 2;                            // (0,3) east -> wraps to (0,0)
        for (int c = 0; c < 4; ++c) wrap[static_cast<std::size_t>(8 + c)] = 255;
        auto fw = build(wrap, "opop", all);
        check(fw->receiver_of(3) == 0, "east step at the east edge wraps to col 0 under 'p'");
        auto fo = build(wrap, "oooo", all);
        check(fo->is_outlet(3), "the same step under 'o' is an outlet");
    }
    {
        // Into nodata: (1,1) masked; (1,0) points east into it.
        std::vector<std::uint8_t> mk = all;
        mk[5] = 0;
        std::vector<std::uint8_t> codes = east;
        auto f = build(codes, "oooo", mk);
        check(f->is_outlet(4), "step into nodata = outlet (interior_nodata_is_outlet)");
        expect_throw([&] { (void)build(codes, "oooo", mk, false); },
                     "row 1, col 0 points into a nodata cell", "step into nodata, nodata not outlet");
    }
    {
        // 'b' edge and forced outlets win over the code.
        auto fb = build(east, "oooo", all);
        auto fbb = build(east, "ooob", all);   // west edge 'b'
        check(fbb->is_outlet(0) && fbb->is_outlet(4) && fbb->is_outlet(8) && !fb->is_outlet(0),
              "'b' west edge cells are outlets whatever their code");
        auto ff = build(east, "oooo", all, true, {5});
        check(ff->is_outlet(5) && ff->receiver_of(4) == 5 && !fb->is_outlet(5),
              "forced outlet flat is an outlet whatever its code");
    }
    {
        std::vector<std::uint8_t> bad = east;
        bad[6] = 9;
        expect_throw([&] { (void)build(bad, "oooo", all); },
                     "imposed D8 direction code 9 at row 1, col 2", "internal code 9");
        expect_throw([&] { (void)build(std::vector<std::uint8_t>(11, 2), "oooo", all); },
                     "holds 11 codes but the grid has 12 cells", "wrong size");
        std::vector<std::uint8_t> cyc = east;
        cyc[1] = 6;   // (0,1) west -> (0,0), which points east -> (0,1)
        expect_throw([&] { (void)build(cyc, "oooo", all); }, "contain a cycle", "2-cell cycle");
    }
}

// =============================================================================
void run_converter()
{
    const lsdtt_raster_meta m = make_meta(3, 4);
    const std::size_t n = 12;
    std::vector<std::uint8_t> zmask(n, 1);
    zmask[10] = 0;
    const lsdtt_raster_cpu dem(std::vector<float>(n, 5.0f), std::vector<std::uint8_t>(zmask), m);
    auto dirs = [&](std::vector<float> v, std::vector<std::uint8_t> mk = {}) {
        if (mk.empty()) mk.assign(n, 1);
        return lsdtt_raster_cpu(std::move(v), std::move(mk), m);
    };
    std::vector<float> good = {1, 2, 4, 0, 8, 16, 32, 0, 64, 128, -9999, 0};
    const lsdtt_imposed_d8_directions g =
        imposed_d8_directions_from_arcmap_raster(dirs(good, {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1}), dem);
    const std::vector<std::uint8_t> expect = {2, 3, 4, 255, 5, 6, 7, 255, 0, 1, 255, 255};
    check(g.codes == expect, "ArcMap 1,2,4,8,16,32,64,128 -> E,SE,S,SW,W,NW,N,NE; 0 -> 255");
    check(g.n_direction_cells == 8 && g.n_outlet_cells == 3, "8 direction cells, 3 outlets (DEM nodata ignored)");
    {
        const lsdtt_raster_cpu nat =
            lsdtt_d8_from_arcmap_d8_raster(dirs(good, {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1}));
        const std::vector<float> want = {2, 3, 4, 255, 5, 6, 7, 255, 0, 1, -9999, 255};
        std::vector<std::uint8_t> want_mask(n, 1);
        want_mask[10] = 0;
        check(nat.get_data() == want && nat.get_mask() == want_mask,
              "lsdtt_d8_from_arcmap_d8_raster: lsdtt3 codes 0..7, 255 outlet, nodata kept");
        std::vector<float> b = good;
        b[2] = 3.0f;
        expect_throw([&] { (void)lsdtt_d8_from_arcmap_d8_raster(dirs(b)); },
                     "value 3 at row 0, col 2 is not an ArcMap D8 code", "ingest: code 3");
        expect_throw([&] { (void)make_flow_base_from_arcmap_d8(dirs(b)); },
                     "value 3 at row 0, col 2", "flow from ArcMap: code 3");
    }
    for (int d = 0; d < 8; ++d)
    {
        std::vector<float> v(n, 0.0f);
        v[0] = static_cast<float>(k_arcmap[d]);
        check(imposed_d8_directions_from_arcmap_raster(dirs(v), dem).codes[0] == d,
              "ArcMap " + std::to_string(k_arcmap[d]) + " -> direction " + std::to_string(d) +
                  " (dr " + std::to_string(k_dr[d]) + ", dc " + std::to_string(k_dc[d]) + ")");
    }
    // Missing direction at a DEM cell (mask 0, nodata value, NaN).
    std::vector<float> v = good;
    v[10] = 0;
    std::vector<std::uint8_t> mk(n, 1);
    mk[5] = 0;
    expect_throw([&] { (void)imposed_d8_directions_from_arcmap_raster(dirs(v, mk), dem); },
                 "no direction at row 1, col 1, where the DEM has data", "masked direction");
    v[5] = -9999.0f;
    expect_throw([&] { (void)imposed_d8_directions_from_arcmap_raster(dirs(v), dem); },
                 "no direction at row 1, col 1", "nodata-valued direction");
    v[5] = std::numeric_limits<float>::quiet_NaN();
    expect_throw([&] { (void)imposed_d8_directions_from_arcmap_raster(dirs(v), dem); },
                 "no direction at row 1, col 1", "NaN direction");
    for (const float bad : {3.0f, 256.0f, 1.5f, -1.0f})
    {
        std::vector<float> b = good;
        b[10] = 0;
        b[6] = bad;
        std::ostringstream want;
        want << "value " << bad << " at row 1, col 2 is not an ArcMap D8 code";
        expect_throw([&] { (void)imposed_d8_directions_from_arcmap_raster(dirs(b), dem); },
                     want.str(), "code " + want.str());
    }
    const lsdtt_raster_meta m2 = make_meta(3, 5);
    const lsdtt_raster_cpu wrong(std::vector<float>(15, 0.0f), std::vector<std::uint8_t>(15, 1), m2);
    expect_throw([&] { (void)imposed_d8_directions_from_arcmap_raster(wrong, dem); },
                 "not on the DEM's grid", "3 x 5 directions for a 3 x 4 DEM");
    lsdtt_raster_meta m3 = m;
    m3.x_min += 5.0;
    const lsdtt_raster_cpu shifted(std::vector<float>(n, 0.0f), std::vector<std::uint8_t>(n, 1), m3);
    expect_throw([&] { (void)imposed_d8_directions_from_arcmap_raster(shifted, dem); },
                 "not on the DEM's grid", "origin shifted half a cell");
}

// =============================================================================
void run_ocn_graph()
{
    struct oc { std::string name; ocn_outlet_mode mode; bool island; bool periodic; std::string bc; };
    for (const oc& c : {oc{"rectangle single_south", ocn_outlet_mode::single_south, false, false, "oooo"},
                        oc{"rectangle single_south, nnnn", ocn_outlet_mode::single_south, false, false, "nnnn"},
                        oc{"periodic columns north_south", ocn_outlet_mode::north_south, false, true, "opop"},
                        oc{"island all_coast", ocn_outlet_mode::all_coast, true, false, "oooo"}})
    {
        lsdtt_ocn_options o;
        o.n_rows = 40;
        o.n_cols = 44;
        o.cell_size = 30.0;
        o.gamma = 0.5;
        o.seed = 17;
        o.n_iter = 20000;
        o.outlet_mode = c.mode;
        o.periodic_columns = c.periodic;
        if (c.island)
        {
            std::vector<std::uint8_t> land(static_cast<std::size_t>(o.n_rows) * o.n_cols, 0);
            for (int r = 0; r < o.n_rows; ++r)
                for (int cc = 0; cc < o.n_cols; ++cc)
                {
                    const double dr = (r - 19.5) / 17.0, dc = (cc - 21.5) / 19.0;
                    if (dr * dr + dc * dc < 1.0) land[static_cast<std::size_t>(r) * o.n_cols + cc] = 1;
                }
            o.domain_mask = land;
        }
        lsdtt_synthetic_network_cpu eng(o);
        eng.run();
        const lsdtt_raster_result elev = eng.get_elevation_raster();
        const lsdtt_raster_result arc = eng.get_arcmap_d8_flowdirection_raster();
        const lsdtt_raster_cpu dem(std::vector<float>(elev.data), std::vector<std::uint8_t>(elev.mask), elev.meta);
        const lsdtt_raster_cpu dir(std::vector<float>(arc.data), std::vector<std::uint8_t>(arc.mask), arc.meta);
        check(arc.mask == elev.mask, c.name + ": direction raster mask = DEM mask (land)");

        const lsdtt_imposed_d8_directions imp = imposed_d8_directions_from_arcmap_raster(dir, dem);
        lsdtt_flowinfo_options fo = base_opts(c.bc);
        fo.imposed_d8_directions = imp.codes;
        const lsdtt_flowinfo f(dem.get_data_array(), dem.get_mask_array(), dem.get_meta(), fo);

        std::int64_t land = 0, match = 0, outlets_ok = 0, n_outlet = 0;
        const std::vector<std::int64_t>& rec = eng.receivers();
        for (std::int64_t i = 0; i < static_cast<std::int64_t>(rec.size()); ++i)
        {
            if (!eng.is_land(i)) continue;
            ++land;
            if (eng.is_outlet(i))
            {
                ++n_outlet;
                if (f.is_outlet(i)) ++outlets_ok;
                continue;
            }
            if (f.receiver_of(i) == rec[static_cast<std::size_t>(i)]) ++match;
        }
        std::cout << c.name << ": " << land << " land cells, " << n_outlet << " outlets, "
                  << match << " / " << (land - n_outlet) << " receivers match\n";
        check(outlets_ok == n_outlet && n_outlet > 0, c.name + ": every OCN outlet is an outlet");
        check(match == land - n_outlet, c.name + ": every OCN receiver reproduced (fidelity 1)");
        check(static_cast<std::int64_t>(f.n_outlets()) == n_outlet, c.name + ": no extra outlets");
        check(imp.n_outlet_cells == n_outlet, c.name + ": outlet codes = OCN outlets");
    }
}

} // namespace

int main(int argc, char* argv[])
{
    const std::string mode = (argc > 1) ? argv[1] : "";
    try
    {
        if (mode == "round_trip")     run_round_trip();
        else if (mode == "rules")     run_rules();
        else if (mode == "converter") run_converter();
        else if (mode == "ocn_graph") run_ocn_graph();
        else
        {
            std::cerr << "Usage: lsdtt-test-imposed-d8-routing <round_trip|rules|converter|ocn_graph>\n";
            return 2;
        }
    }
    catch (const std::exception& e)
    {
        std::cout << "FAIL: unexpected exception: " << e.what() << "\n";
        ++g_failures;
    }
    std::cout << mode << ": " << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    std::cout << "RESULT: " << (g_failures == 0 ? "PASS" : "FAIL") << "\n";
    return g_failures == 0 ? 0 : 1;
}
