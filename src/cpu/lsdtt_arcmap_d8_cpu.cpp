// lsdtt_arcmap_d8_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_arcmap_d8_cpu.hpp"

#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>

#include "../core/lsdtt_types.hpp"
#include "../utils/lsdtt_grid_neighbours.hpp"
#include "../utils/lsdtt_raster_geometry.hpp"

namespace lsdtt
{
namespace
{

constexpr int k_no_code = -1;   // the cell has no direction (nodata)

std::string cell_text(std::size_t i, int n_cols)
{
    return "row " + std::to_string(i / static_cast<std::size_t>(n_cols)) + ", col " +
           std::to_string(i % static_cast<std::size_t>(n_cols));
}

// Decodes every cell: 0..7 a direction, k_no_direction (255) an outlet,
// k_no_code no direction. Throws on a value that is not 0 or one of the codes.
std::vector<int> decode_arcmap(const lsdtt_raster_cpu& arcmap)
{
    const lsdtt_raster_meta& m = arcmap.get_meta();
    const std::size_t n = static_cast<std::size_t>(m.n_rows) * static_cast<std::size_t>(m.n_cols);
    const std::vector<float>&        data = arcmap.get_data();
    const std::vector<std::uint8_t>& mask = arcmap.get_mask();
    if (data.size() != n || (!mask.empty() && mask.size() != n))
        throw std::invalid_argument("the flow-direction raster's cell count does not match its size");

    std::vector<int> out(n, k_no_code);
    for (std::size_t i = 0; i < n; ++i)
    {
        const float v = data[i];
        if ((!mask.empty() && mask[i] == 0) || !std::isfinite(v) || m.is_nodata(static_cast<double>(v)))
            continue;
        if (v == 0.0f)
        {
            out[i] = k_no_direction;
            continue;
        }
        const double dv = static_cast<double>(v);
        const int d = (dv == std::floor(dv) && std::fabs(dv) <= 255.0)
                          ? grid::d8_clockwise_from_arcmap_code(static_cast<long long>(dv))
                          : -1;
        if (d < 0)
        {
            std::ostringstream os;
            os << "the flow-direction raster value " << v << " at " << cell_text(i, m.n_cols)
               << " is not an ArcMap D8 code (0 = outlet, or 1, 2, 4, 8, 16, 32, 64, 128)";
            throw std::invalid_argument(os.str());
        }
        out[i] = d;
    }
    return out;
}

} // namespace

lsdtt_raster_cpu lsdtt_d8_from_arcmap_d8_raster(const lsdtt_raster_cpu& arcmap)
{
    const std::vector<int> dec = decode_arcmap(arcmap);
    const lsdtt_raster_meta& m = arcmap.get_meta();
    const float ndv = static_cast<float>(m.no_data_value);
    std::vector<float> data(dec.size(), ndv);
    std::vector<std::uint8_t> mask(dec.size(), 0);
    for (std::size_t i = 0; i < dec.size(); ++i)
    {
        if (dec[i] == k_no_code) continue;
        data[i] = static_cast<float>(dec[i]);
        mask[i] = 1;
    }
    return lsdtt_raster_cpu(std::move(data), std::move(mask), m);
}

std::unique_ptr<lsdtt_flow_base> make_flow_base_from_arcmap_d8(
    const lsdtt_raster_cpu& arcmap,
    lsdtt_flowinfo_options  options)
{
    const std::vector<int> dec = decode_arcmap(arcmap);
    const lsdtt_raster_meta& m = arcmap.get_meta();
    lsdtt_array2d_f  dem(m.n_rows, m.n_cols, 0.0f);
    lsdtt_array2d_u8 mask(m.n_rows, m.n_cols, std::uint8_t{0});
    options.imposed_d8_directions.assign(dec.size(), k_no_direction);
    for (std::size_t i = 0; i < dec.size(); ++i)
    {
        if (dec[i] == k_no_code) continue;
        mask.data()[i] = 1;
        options.imposed_d8_directions[i] = static_cast<std::uint8_t>(dec[i]);
    }
    return make_flow_base(dem, mask, m, options);
}

lsdtt_imposed_d8_directions imposed_d8_directions_from_arcmap_raster(
    const lsdtt_raster_cpu& directions,
    const lsdtt_raster_cpu& dem)
{
    const lsdtt_raster_meta& dm = dem.get_meta();
    const lsdtt_raster_meta& fm = directions.get_meta();
    if (!same_grid(dm, fm))
    {
        std::ostringstream os;
        os << "the flow-direction raster is not on the DEM's grid (DEM " << dm.n_rows << " x "
           << dm.n_cols << ", cell size " << dm.cell_size << ", origin " << dm.x_min << ", "
           << dm.y_min << "; directions " << fm.n_rows << " x " << fm.n_cols << ", cell size "
           << fm.cell_size << ", origin " << fm.x_min << ", " << fm.y_min << ")";
        throw std::invalid_argument(os.str());
    }

    const std::vector<int> dec = decode_arcmap(directions);
    const std::vector<std::uint8_t>& zmask = dem.get_mask();
    if (!zmask.empty() && zmask.size() != dec.size())
        throw std::invalid_argument("the flow-direction raster and the DEM hold different cell counts");

    lsdtt_imposed_d8_directions out;
    out.codes.assign(dec.size(), k_no_direction);
    for (std::size_t i = 0; i < dec.size(); ++i)
    {
        if (!zmask.empty() && zmask[i] == 0) continue;   // DEM nodata: ignored
        if (dec[i] == k_no_code)
            throw std::invalid_argument("the flow-direction raster has no direction at " +
                                        cell_text(i, dm.n_cols) + ", where the DEM has data");
        if (dec[i] == k_no_direction)
        {
            ++out.n_outlet_cells;
            continue;
        }
        out.codes[i] = static_cast<std::uint8_t>(dec[i]);
        ++out.n_direction_cells;
    }
    return out;
}

} // namespace lsdtt
