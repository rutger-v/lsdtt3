// lsdtt_potential_stratigraphy_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Rutger Vervoordeldonk
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Rock units cut from a potential field: see lsdtt_potential_stratigraphy_cpu.hpp.

#include "lsdtt_potential_stratigraphy_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "lsdtt_csv_table.hpp"

namespace lsdtt
{

namespace
{
std::string fmt(double v)
{
    std::ostringstream s;
    s << v;
    return s.str();
}

void check_size(std::size_t got, std::size_t want, const char* what)
{
    if (got != want)
        throw std::invalid_argument(std::string(what) + ": " + std::to_string(got) +
                                    " values for a grid of " + std::to_string(want) + " cells");
}
} // namespace

// =============================================================================
// lsdtt_strat_sequence
// =============================================================================
lsdtt_strat_sequence::lsdtt_strat_sequence(std::vector<std::string> names,
                                           std::vector<double>      levels,
                                           std::vector<double>      K,
                                           std::vector<double>      D)
    : names_(std::move(names)), levels_(std::move(levels)), K_(std::move(K)), D_(std::move(D))
{
    const std::size_t n = names_.size();
    if (n == 0) throw std::invalid_argument("stratigraphy: needs at least one unit");
    if (K_.size() != n)
        throw std::invalid_argument("stratigraphy: " + std::to_string(n) + " units need " +
                                    std::to_string(n) + " K values, got " +
                                    std::to_string(K_.size()));
    if (levels_.size() != n - 1)
        throw std::invalid_argument("stratigraphy: " + std::to_string(n) + " units need " +
                                    std::to_string(n - 1) + " contact levels, got " +
                                    std::to_string(levels_.size()));
    if (!D_.empty() && D_.size() != n)
        throw std::invalid_argument("stratigraphy: " + std::to_string(n) + " units need " +
                                    std::to_string(n) + " D values, got " +
                                    std::to_string(D_.size()));
    for (const auto& name : names_)
        if (name.empty()) throw std::invalid_argument("stratigraphy: a unit name is empty");
    for (std::size_t k = 0; k < levels_.size(); ++k)
    {
        if (!std::isfinite(levels_[k]))
            throw std::invalid_argument("stratigraphy: the top of unit '" + names_[k] +
                                        "' is not finite");
        if (k > 0 && !(levels_[k] > levels_[k - 1]))
            throw std::invalid_argument("stratigraphy: contact levels must increase from "
                                        "oldest to youngest; the top of '" + names_[k] + "' (" +
                                        fmt(levels_[k]) + ") is not above the top of '" +
                                        names_[k - 1] + "' (" + fmt(levels_[k - 1]) + ")");
    }
    for (std::size_t k = 0; k < n; ++k)
    {
        if (!std::isfinite(K_[k]) || K_[k] <= 0.0)
            throw std::invalid_argument("stratigraphy: K of unit '" + names_[k] +
                                        "' must be finite and > 0, got " + fmt(K_[k]));
        if (!D_.empty() && (!std::isfinite(D_[k]) || D_[k] < 0.0))
            throw std::invalid_argument("stratigraphy: D of unit '" + names_[k] +
                                        "' must be finite and >= 0, got " + fmt(D_[k]));
    }
}

std::vector<std::string> lsdtt_strat_sequence::distinct_names() const
{
    std::vector<std::string> out;
    for (const auto& name : names_)
        if (std::find(out.begin(), out.end(), name) == out.end()) out.push_back(name);
    return out;
}

std::vector<int> lsdtt_strat_sequence::name_codes() const
{
    const std::vector<std::string> distinct = distinct_names();
    std::vector<int> codes;
    codes.reserve(names_.size());
    for (const auto& name : names_)
        codes.push_back(static_cast<int>(std::find(distinct.begin(), distinct.end(), name) -
                                         distinct.begin()));
    return codes;
}

int lsdtt_strat_sequence::unit_index(double phi) const
{
    if (std::isnan(phi)) throw std::invalid_argument("stratigraphy: phi is NaN");
    // upper_bound: the first level > phi, so its index counts the levels <= phi.
    return static_cast<int>(std::upper_bound(levels_.begin(), levels_.end(), phi) -
                            levels_.begin());
}

lsdtt_strat_sequence load_strat_sequence_csv(const std::string& path)
{
    const lsdtt_csv_table table = load_csv_table(path);
    static const std::set<std::string> known = {"name", "top_level", "K", "D"};
    for (const auto& h : table.headers)
    {
        if (h.empty()) continue;
        if (!known.count(h))
            throw std::runtime_error(path + ": unknown column '" + h +
                                     "'. Columns are: name, top_level, K and D.");
    }
    for (const char* key : {"name", "top_level", "K", "D"})
        if (!csv_has_column(table, key))
            throw std::runtime_error(path + ": the column '" + std::string(key) +
                                     "' is required.");
    if (table.rows.empty()) throw std::runtime_error(path + ": no units.");

    std::vector<std::string> names;
    std::vector<double> levels, K, D;
    const std::size_t n = table.rows.size();
    for (std::size_t r = 0; r < n; ++r)
    {
        const auto& row = table.rows[r];
        const int row_no = static_cast<int>(r + 1);
        const std::string where = path + ": data row " + std::to_string(row_no);
        names.push_back(csv_row_string(row, "name"));
        if (names.back().empty()) throw std::runtime_error(where + ": name is blank.");
        const bool last = (r + 1 == n);
        const std::string top = csv_row_string(row, "top_level");
        if (last && !top.empty())
            throw std::runtime_error(where + ": the youngest unit ('" + names.back() +
                                     "') is unbounded above; leave its top_level blank.");
        if (!last) levels.push_back(csv_row_double_required(row, "top_level", path, row_no));
        K.push_back(csv_row_double_required(row, "K", path, row_no));
        D.push_back(csv_row_double_required(row, "D", path, row_no));
    }
    try
    {
        return lsdtt_strat_sequence(std::move(names), std::move(levels), std::move(K),
                                    std::move(D));
    }
    catch (const std::invalid_argument& e)
    {
        throw std::runtime_error(path + ": " + e.what());
    }
}

// =============================================================================
// lsdtt_potential_stratigraphy
// =============================================================================
lsdtt_potential_stratigraphy::lsdtt_potential_stratigraphy(lsdtt_potential_field field,
                                                           lsdtt_strat_sequence  sequence)
    : field_(std::move(field)), sequence_(std::move(sequence))
{
}

int lsdtt_potential_stratigraphy::unit_at(double x, double y, double z) const
{
    return sequence_.unit_index(field_.evaluate(x, y, z));
}

double lsdtt_potential_stratigraphy::erodibility_at(double x, double y, double z) const
{
    return sequence_.K()[static_cast<std::size_t>(unit_at(x, y, z))];
}

double lsdtt_potential_stratigraphy::diffusivity_at(double x, double y, double z) const
{
    if (!sequence_.has_diffusivity())
        throw std::logic_error("stratigraphy: the units have no D values");
    return sequence_.D()[static_cast<std::size_t>(unit_at(x, y, z))];
}

std::vector<double> lsdtt_potential_stratigraphy::phi_on_grid(
    const lsdtt_raster_meta& meta, const std::vector<double>& z_rock,
    const std::vector<std::uint8_t>& mask, int n_threads) const
{
    return field_.evaluate_on_grid(meta, z_rock, mask, n_threads);
}

std::vector<int> lsdtt_potential_stratigraphy::unit_on_grid(
    const lsdtt_raster_meta& meta, const std::vector<double>& z_rock,
    const std::vector<std::uint8_t>& mask, int n_threads) const
{
    const std::vector<double> phi = phi_on_grid(meta, z_rock, mask, n_threads);
    std::vector<int> units(phi.size(), -1);
    for (std::size_t i = 0; i < phi.size(); ++i)
    {
        if (!mask.empty() && mask[i] == 0) continue;
        if (std::isnan(phi[i]))
            throw std::invalid_argument("stratigraphy: phi is NaN at cell " + std::to_string(i) +
                                        " (is the rock elevation finite there?)");
        units[i] = sequence_.unit_index(phi[i]);
    }
    return units;
}

std::vector<int> lsdtt_potential_stratigraphy::unit_on_section(
    const lsdtt_raster_meta& meta, const lsdtt_grid_section& section,
    const std::vector<float>& surface, const std::vector<double>& uplift,
    const std::vector<std::uint8_t>& mask, double z_bottom, double dz, int n_levels,
    int n_threads) const
{
    const std::size_t n = static_cast<std::size_t>(meta.n_rows) * static_cast<std::size_t>(meta.n_cols);
    if (surface.size() != n || uplift.size() != n || (!mask.empty() && mask.size() != n))
        throw std::invalid_argument("stratigraphy section: surface, uplift and mask must be on the grid");
    if (!(dz > 0.0) || !std::isfinite(dz) || !std::isfinite(z_bottom))
        throw std::invalid_argument("stratigraphy section: dz must be finite and > 0");
    if (n_levels <= 0)
        throw std::invalid_argument("stratigraphy section: n_levels must be > 0");
    for (std::size_t c : section.cells)
        if (c >= n) throw std::invalid_argument("stratigraphy section: a cell is off the grid");

    const int n_along = static_cast<int>(section.cells.size());
    std::vector<int> out(static_cast<std::size_t>(n_levels) * static_cast<std::size_t>(n_along), -1);
    int threads = 1;
#ifdef _OPENMP
    threads = n_threads > 0 ? n_threads : omp_get_max_threads();
#else
    (void)n_threads;
#endif
    bool bad = false;
#pragma omp parallel for schedule(dynamic, 4) num_threads(threads)
    for (int j = 0; j < n_along; ++j)
    {
        const std::size_t cell = section.cells[static_cast<std::size_t>(j)];
        if (!mask.empty() && mask[cell] == 0) continue;
        const int r = static_cast<int>(cell / static_cast<std::size_t>(meta.n_cols));
        const int c = static_cast<int>(cell % static_cast<std::size_t>(meta.n_cols));
        const double x = lsdtt_cell_centre_x(meta, c);
        const double y = lsdtt_cell_centre_y(meta, r);
        const double top = static_cast<double>(surface[cell]);
        for (int k = 0; k < n_levels; ++k)
        {
            const double z = z_bottom + (static_cast<double>(n_levels - k) - 0.5) * dz;
            if (z > top) continue;
            const double phi = field_.evaluate(x, y, z - uplift[cell]);
            if (std::isnan(phi)) { bad = true; continue; }
            out[static_cast<std::size_t>(k) * static_cast<std::size_t>(n_along) +
                static_cast<std::size_t>(j)] = sequence_.unit_index(phi);
        }
    }
    if (bad) throw std::invalid_argument("stratigraphy section: phi is NaN in the section");
    return out;
}

lsdtt_grid_section lsdtt_section_at_x(const lsdtt_raster_meta& meta, double x)
{
    if (!std::isfinite(x) || x < meta.x_min || x > meta.x_max())
        throw std::invalid_argument("section at x = " + std::to_string(x) + " is outside the grid (x " +
                                    std::to_string(meta.x_min) + " to " + std::to_string(meta.x_max()) + ")");
    lsdtt_grid_section s;
    s.axis = 'x';
    s.index = std::min(meta.n_cols - 1, static_cast<int>(std::floor((x - meta.x_min) / meta.cell_size)));
    s.coordinate = lsdtt_cell_centre_x(meta, s.index);
    // Rows run north to south; the section runs south to north.
    for (int r = meta.n_rows - 1; r >= 0; --r)
    {
        s.cells.push_back(static_cast<std::size_t>(r) * static_cast<std::size_t>(meta.n_cols) +
                          static_cast<std::size_t>(s.index));
        s.along.push_back(lsdtt_cell_centre_y(meta, r));
    }
    return s;
}

lsdtt_grid_section lsdtt_section_at_y(const lsdtt_raster_meta& meta, double y)
{
    if (!std::isfinite(y) || y < meta.y_min || y > meta.y_max())
        throw std::invalid_argument("section at y = " + std::to_string(y) + " is outside the grid (y " +
                                    std::to_string(meta.y_min) + " to " + std::to_string(meta.y_max()) + ")");
    lsdtt_grid_section s;
    s.axis = 'y';
    const int from_south = std::min(meta.n_rows - 1,
                                    static_cast<int>(std::floor((y - meta.y_min) / meta.pixel_height())));
    s.index = meta.n_rows - 1 - from_south;
    s.coordinate = lsdtt_cell_centre_y(meta, s.index);
    for (int c = 0; c < meta.n_cols; ++c)
    {
        s.cells.push_back(static_cast<std::size_t>(s.index) * static_cast<std::size_t>(meta.n_cols) +
                          static_cast<std::size_t>(c));
        s.along.push_back(lsdtt_cell_centre_x(meta, c));
    }
    return s;
}

std::vector<float> lsdtt_potential_stratigraphy::map_units(const std::vector<int>&    units,
                                                           const std::vector<double>& per_unit,
                                                           float nodata_value)
{
    std::vector<float> out(units.size(), nodata_value);
    for (std::size_t i = 0; i < units.size(); ++i)
        if (units[i] >= 0) out[i] = static_cast<float>(per_unit[static_cast<std::size_t>(units[i])]);
    return out;
}

std::vector<float> lsdtt_potential_stratigraphy::erodibility_on_grid(
    const lsdtt_raster_meta& meta, const std::vector<double>& z_rock,
    const std::vector<std::uint8_t>& mask, int n_threads) const
{
    return map_units(unit_on_grid(meta, z_rock, mask, n_threads), sequence_.K());
}

std::vector<float> lsdtt_potential_stratigraphy::diffusivity_on_grid(
    const lsdtt_raster_meta& meta, const std::vector<double>& z_rock,
    const std::vector<std::uint8_t>& mask, int n_threads) const
{
    if (!sequence_.has_diffusivity())
        throw std::logic_error("stratigraphy: the units have no D values");
    return map_units(unit_on_grid(meta, z_rock, mask, n_threads), sequence_.D());
}

// =============================================================================
// lsdtt_rock_frame
// =============================================================================
void lsdtt_rock_frame::add_uplift(double rate, double dt, const std::vector<std::uint8_t>& mask)
{
    if (!mask.empty()) check_size(mask.size(), uplift_.size(), "rock frame mask");
    const double dz = rate * dt;
    for (std::size_t i = 0; i < uplift_.size(); ++i)
        if (mask.empty() || mask[i] != 0) uplift_[i] += dz;
}

void lsdtt_rock_frame::add_uplift(const std::vector<float>& rate, double dt,
                                  const std::vector<std::uint8_t>& mask)
{
    check_size(rate.size(), uplift_.size(), "rock frame uplift field");
    if (!mask.empty()) check_size(mask.size(), uplift_.size(), "rock frame mask");
    for (std::size_t i = 0; i < uplift_.size(); ++i)
        if (mask.empty() || mask[i] != 0) uplift_[i] += static_cast<double>(rate[i]) * dt;
}

std::vector<double> lsdtt_rock_frame::rock_elevation(const lsdtt_raster_cpu& surface) const
{
    const std::vector<float>& z = surface.get_data();
    check_size(z.size(), uplift_.size(), "rock frame surface");
    std::vector<double> out(z.size());
    for (std::size_t i = 0; i < z.size(); ++i)
        out[i] = static_cast<double>(z[i]) - uplift_[i];
    return out;
}

std::vector<float> lsdtt_rock_frame::uplift_as_float(const std::vector<std::uint8_t>& mask,
                                                     float nodata_value) const
{
    if (!mask.empty()) check_size(mask.size(), uplift_.size(), "rock frame mask");
    std::vector<float> out(uplift_.size(), nodata_value);
    for (std::size_t i = 0; i < uplift_.size(); ++i)
        if (mask.empty() || mask[i] != 0) out[i] = static_cast<float>(uplift_[i]);
    return out;
}

} // namespace lsdtt
