// test_cosmo_inversion_determinism.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// The basin erosion-rate inversion gives the same bits on every call, whatever
// the number of OpenMP threads.
//
// calculate_eff_erate_from_conc sums per-pixel production terms over the
// basin. Those sums used to be OpenMP reductions, which add the thread
// partials in whatever order the threads finish, so identical inversions
// differed in the last bit from call to call (found 2026-12-12 through the
// Python binding). The sums are now taken over fixed pixel blocks added in
// block order (the emulator stores the per-pixel term and sums it serially).
//
// The basin here has more than two 4096-pixel blocks, so the block order is
// exercised. Each case runs the inversion repeatedly at 1, 2, 3, 7 and 16
// threads and requires every erosion rate and predicted concentration to be
// bit-identical to the first.
//
// Usage: lsdtt-test-cosmo-inversion-determinism
// Prints one line per check and a final "RESULT: PASS|FAIL".
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "../../src/core/lsdtt_raster_meta.hpp"
#include "../../src/cpu/lsdtt_cosmo_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_flowinfo_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"

using namespace lsdtt;

namespace
{

int g_failures = 0;

void check(const std::string& what, bool ok, const std::string& detail = "")
{
    std::cout << (ok ? "PASS " : "FAIL ") << what;
    if (!ok && !detail.empty()) std::cout << " -- " << detail;
    std::cout << "\n";
    if (!ok) ++g_failures;
}

bool same_bits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

std::string digits17(double v)
{
    std::ostringstream o;
    o.precision(17);
    o << v;
    return o.str();
}

lsdtt_raster_cpu uniform(const lsdtt_raster_cpu& dem, float value)
{
    const auto& m = dem.get_meta();
    return lsdtt_raster_cpu(lsdtt_array2d<float>(m.n_rows, m.n_cols, value),
                            lsdtt_array2d<std::uint8_t>(dem.get_mask_array()), m);
}

} // namespace

int main()
{
    // A valley: steep sides draining to the centre column, which falls gently
    // to the outlet at row 0. Rough enough that production varies per pixel.
    const int n_rows = 160, n_cols = 81, c_mid = n_cols / 2;
    lsdtt_raster_meta meta;
    meta.n_rows = n_rows;
    meta.n_cols = n_cols;
    meta.cell_size = 30.0;
    meta.set_default_synthetic_georeference();
    lsdtt_array2d<float> z(n_rows, n_cols, 0.0f);
    lsdtt_array2d<std::uint8_t> mask(n_rows, n_cols, 1);
    for (int r = 0; r < n_rows; ++r)
        for (int c = 0; c < n_cols; ++c)
            z(r, c) = static_cast<float>(200.0 + 0.02 * r * 30.0 + 0.3 * std::abs(c - c_mid) * 30.0
                                         + 3.0 * std::sin(0.7 * r) * std::cos(0.9 * c));
    const lsdtt_raster_cpu dem(std::move(z), std::move(mask), meta);
    const lsdtt_flowinfo flow(dem.get_data_array(), dem.get_mask_array(), meta);
    const std::int64_t outlet = c_mid;   // row 0

    const std::size_t basin = flow.upslope_nodes(outlet).size();
    check("basin spans more than two 4096-pixel blocks (" + std::to_string(basin) + " pixels)",
          basin > 2 * 4096);

    const lsdtt_raster_cpu prod = calculate_production_raster(dem);
    const lsdtt_raster_cpu topo = uniform(dem, 0.97f);
    const lsdtt_raster_cpu snow = uniform(dem, 2.0f);
    const lsdtt_raster_cpu self = uniform(dem, 0.0f);
    const lsdtt_raster_cpu pressure = uniform(dem, 980.0f);
    CronusEmulatorInputs emu;
    emu.pressure_raster = &pressure;

    struct inv_case { const char* nuclide; const char* scheme; bool use_emu; };
    const inv_case cases[] = {
        {"Be10", "BraucherBorchers", false},
        {"Al26", "newCRONUS", false},
        {"Be10", "cronusEmulatorSt", true},
    };

#ifdef _OPENMP
    const int thread_counts[] = {1, 2, 3, 7, 16};
#else
    const int thread_counts[] = {1};
#endif

    for (const inv_case& ic : cases)
    {
        bool have_ref = false;
        double ref_e = 0.0, ref_c = 0.0;
        std::string first_diff;
        for (int t : thread_counts)
        {
#ifdef _OPENMP
            omp_set_num_threads(t);
#endif
            for (int rep = 0; rep < 5; ++rep)
            {
                double c_pred = 0.0;
                const double e = ic.use_emu
                    ? calculate_eff_erate_from_conc(2.0e5, ic.nuclide, ic.scheme, prod, topo, snow,
                                                    self, flow, outlet, c_pred, emu)
                    : calculate_eff_erate_from_conc(2.0e5, ic.nuclide, ic.scheme, prod, topo, snow,
                                                    self, flow, outlet, c_pred);
                if (!have_ref) { ref_e = e; ref_c = c_pred; have_ref = true; continue; }
                if (first_diff.empty() && (!same_bits(e, ref_e) || !same_bits(c_pred, ref_c)))
                    first_diff = "threads=" + std::to_string(t) + " rep=" + std::to_string(rep)
                                 + ": erate " + digits17(e) + " vs " + digits17(ref_e)
                                 + ", pred " + digits17(c_pred) + " vs " + digits17(ref_c);
            }
        }
        check(std::string("inversion is bit-identical across calls and thread counts [")
                  + ic.nuclide + "/" + ic.scheme + "]",
              first_diff.empty() && std::isfinite(ref_e) && ref_e > 0.0, first_diff);
    }

    std::cout << "RESULT: " << (g_failures == 0 ? "PASS" : "FAIL") << "\n";
    return g_failures == 0 ? 0 : 1;
}
