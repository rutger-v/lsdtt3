// cosmo_storage_test_network.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
//
// Shared test case for the cosmogenic sand-storage network tests: a tilted
// 129 x 129 diamond-square DEM (30 m cells), filled, D8 routing with base-level
// edges, a channel network from a 40-pixel threshold, and spatially varying
// concentrations (rising with elevation; C-14 less steeply, so the C-14/Be-10
// ratio varies) and erosion rates (0.08-0.6 mm/yr).

#ifndef LSDTT_TEST_COSMO_STORAGE_TEST_NETWORK_HPP
#define LSDTT_TEST_COSMO_STORAGE_TEST_NETWORK_HPP

#include <cmath>
#include <memory>
#include <vector>

#include "../../src/cpu/lsdtt_cosmo_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_network_cpu.hpp"
#include "../../src/cpu/lsdtt_flowinfo_cpu.hpp"
#include "../../src/cpu/lsdtt_junction_network_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_flow_preprocessing_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_synthetic_surfaces_cpu.hpp"

namespace cosmo_storage_test
{

using namespace lsdtt;

inline lsdtt_raster_cpu field(const lsdtt_raster_cpu& like, double (*fn)(int, int, double),
                              bool punch_hole = false)
{
    const lsdtt_raster_meta& m = like.get_meta();
    lsdtt_array2d<float> d(m.n_rows, m.n_cols, static_cast<float>(m.no_data_value));
    lsdtt_array2d<uint8_t> k(m.n_rows, m.n_cols, 0);
    for (int r = 0; r < m.n_rows; ++r)
        for (int c = 0; c < m.n_cols; ++c)
        {
            if (!like.get_mask_array()(r, c)) continue;
            if (punch_hole && r > 20 && r < 26 && c > 40 && c < 47) continue;
            d(r, c) = static_cast<float>(fn(r, c, like.get_data_array()(r, c)));
            k(r, c) = 1;
        }
    return lsdtt_raster_cpu(std::move(d), std::move(k), m);
}

inline double be10(int, int c, double z)  { return 2.0e4 * (1.0 + z / 150.0) * (1.0 + 0.1 * std::sin(c * 0.3)); }
inline double al26(int r, int, double z)  { return 1.4e5 * (1.0 + z / 160.0) * (1.0 + 0.05 * std::cos(r * 0.2)); }
inline double c14(int r, int c, double z) { return 1.1e5 * (1.0 + z / 900.0) * (1.0 + 0.2 * std::sin((r + c) * 0.17)); }
inline double erate(int r, int c, double) { return 0.0265 * (0.3 + 1.5 * (r % 17) / 17.0 + 0.4 * ((c / 9) % 2)); }

struct TestCase
{
    lsdtt_raster_cpu dem;
    std::unique_ptr<lsdtt_flowinfo> flow;
    std::unique_ptr<lsdtt_junction_network_cpu> junctions;
    MultiNuclideRasters conc;
    lsdtt_raster_cpu weight;
    cosmo_storage::NetworkSources sources;
    std::vector<double> drainage_area_m2;
    std::vector<double> flow_length_m;
};

inline TestCase build(bool hole_in_c14 = true)
{
    TestCase tc;
    const int nr = 129, nc = 129;
    lsdtt_raster_cpu ds = generate_diamond_square_surface(nr, nc, 30.0, 7, 0.55, 1.0, 0.0, 25.0);
    auto& z = ds.get_data_array();
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c) z(r, c) += static_cast<float>(0.08 * 30.0 * (nr - r));
    tc.dem = fill_pits(ds, 0.0001f);
    lsdtt_flowinfo_options fo;
    fo.boundary_conditions = "bbbb";
    fo.build_topological_order = true;
    tc.flow = std::make_unique<lsdtt_flowinfo>(tc.dem.get_data_array(), tc.dem.get_mask_array(),
                                               tc.dem.get_meta(), fo);
    tc.junctions = std::make_unique<lsdtt_junction_network_cpu>(
        *tc.flow, tc.flow->get_sources_index_threshold(40));
    tc.conc = {field(tc.dem, be10), field(tc.dem, al26), field(tc.dem, c14, hole_in_c14)};
    tc.weight = field(tc.dem, erate);
    tc.sources = cosmo_storage::build_network_sources(tc.conc, tc.weight,
                                                      cosmo_storage::WeightKind::erosion_eff,
                                                      tc.weight);
    tc.drainage_area_m2 = tc.flow->accumulate();
    const std::int64_t n = static_cast<std::int64_t>(nr) * nc;
    tc.flow_length_m.assign(static_cast<std::size_t>(n), 30.0);
    for (std::int64_t k = 0; k < n; ++k)
    {
        const std::int64_t r = tc.flow->is_valid_cell(k) ? tc.flow->receiver_of_unchecked(k) : -1;
        if (r >= 0 && (r / nc) != (k / nc) && (r % nc) != (k % nc))
            tc.flow_length_m[static_cast<std::size_t>(k)] = 30.0 * std::sqrt(2.0);
    }
    return tc;
}

}  // namespace cosmo_storage_test

#endif  // LSDTT_TEST_COSMO_STORAGE_TEST_NETWORK_HPP
