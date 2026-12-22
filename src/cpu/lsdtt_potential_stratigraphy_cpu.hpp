// lsdtt_potential_stratigraphy_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Rutger Vervoordeldonk
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Rock units, their contacts and properties, cut from a potential field.
//
// lsdtt_strat_sequence lists the units of one conformable series from oldest to
// youngest, the phi value of each contact between them, and each unit's
// erodibility K and (optionally) hillslope diffusivity D. It knows nothing
// about geometry.
//
// lsdtt_potential_stratigraphy combines a sequence with a potential field
// (lsdtt_potential_lithology_cpu) and answers "which unit, and what K and D,
// at these points?".
//
// lsdtt_rock_frame tracks the cumulative rock uplift of every pixel during a
// run, which turns a surface elevation into the elevation at which that piece
// of rock sat at t = 0, where the geology is defined.
//
// Conventions
//   * Units are ordered oldest (index 0) to youngest (index n - 1).
//   * With n units there are n - 1 contacts, with strictly increasing phi
//     values (levels). Unit k lies between levels[k - 1] and levels[k].
//   * The oldest unit extends without limit below the first contact and the
//     youngest without limit above the last.
//   * A point exactly on a contact belongs to the younger unit (above it).
//   * Points are queried in the frame of the rock at t = 0.
// -----------------------------------------------------------------------------

#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "lsdtt_potential_lithology_cpu.hpp"
#include "lsdtt_raster_cpu.hpp"
#include "lsdtt_raster_meta.hpp"

namespace lsdtt
{

class lsdtt_strat_sequence
{
public:
    // names, K (and D if given): n entries; levels: n - 1 entries, strictly
    // increasing and finite. K finite and > 0; D finite and >= 0. D may be
    // empty (no diffusivity per unit). Names must be non-empty; the same name
    // may be used for several units (e.g. repeated hard and soft beds).
    // Throws std::invalid_argument.
    lsdtt_strat_sequence(std::vector<std::string> names,
                         std::vector<double>      levels,
                         std::vector<double>      K,
                         std::vector<double>      D = {});

    [[nodiscard]] std::size_t n_units() const { return names_.size(); }
    [[nodiscard]] const std::vector<std::string>& names()  const { return names_; }
    [[nodiscard]] const std::vector<double>&      levels() const { return levels_; }
    [[nodiscard]] const std::vector<double>&      K()      const { return K_; }
    [[nodiscard]] const std::vector<double>&      D()      const { return D_; }
    [[nodiscard]] bool has_diffusivity() const { return !D_.empty(); }

    // The distinct unit names, in order of first appearance (oldest first).
    [[nodiscard]] std::vector<std::string> distinct_names() const;

    // For every unit, the index of its name in distinct_names(). Units that
    // share a name share a code, so a map of names can be made from a unit
    // grid: name_code[unit_index].
    [[nodiscard]] std::vector<int> name_codes() const;

    // Index of the unit containing phi, 0 to n_units - 1. The number of levels
    // <= phi, so a point exactly on a contact goes to the younger unit. Throws
    // std::invalid_argument for NaN.
    [[nodiscard]] int unit_index(double phi) const;

private:
    std::vector<std::string> names_;
    std::vector<double>      levels_, K_, D_;
};

// -----------------------------------------------------------------------------
// Units CSV
//
// One unit per row, OLDEST FIRST, with a header row. Columns:
//
//   name        unit name                                         (required)
//   top_level   phi value of the unit's upper contact (required on every row
//               but the last; the youngest unit is unbounded above, so its
//               cell must be blank)
//   K           erodibility                                       (required)
//   D           hillslope diffusivity, m^2/yr, finite and >= 0     (required)
//
// Unknown columns are an error. Throws std::runtime_error naming the file, the
// data row and the problem.
// -----------------------------------------------------------------------------
lsdtt_strat_sequence load_strat_sequence_csv(const std::string& path);

struct lsdtt_grid_section;   // below

class lsdtt_potential_stratigraphy
{
public:
    lsdtt_potential_stratigraphy(lsdtt_potential_field field, lsdtt_strat_sequence sequence);

    [[nodiscard]] const lsdtt_potential_field& field()    const { return field_; }
    [[nodiscard]] const lsdtt_strat_sequence&  sequence() const { return sequence_; }

    [[nodiscard]] int    unit_at(double x, double y, double z) const;
    [[nodiscard]] double erodibility_at(double x, double y, double z) const;
    // Throws std::logic_error if the sequence has no D values.
    [[nodiscard]] double diffusivity_at(double x, double y, double z) const;

    // Grid queries at every cell centre, at elevation z_rock[i] (flat raster
    // order, in the frame of the rock at t = 0). Cells with mask[i] == 0 get
    // -1 (unit), 0 (K, D) or NaN (phi). mask may be empty (all valid).
    [[nodiscard]] std::vector<double> phi_on_grid(
        const lsdtt_raster_meta& meta, const std::vector<double>& z_rock,
        const std::vector<std::uint8_t>& mask, int n_threads = 0) const;
    [[nodiscard]] std::vector<int> unit_on_grid(
        const lsdtt_raster_meta& meta, const std::vector<double>& z_rock,
        const std::vector<std::uint8_t>& mask, int n_threads = 0) const;
    [[nodiscard]] std::vector<float> erodibility_on_grid(
        const lsdtt_raster_meta& meta, const std::vector<double>& z_rock,
        const std::vector<std::uint8_t>& mask, int n_threads = 0) const;
    [[nodiscard]] std::vector<float> diffusivity_on_grid(
        const lsdtt_raster_meta& meta, const std::vector<double>& z_rock,
        const std::vector<std::uint8_t>& mask, int n_threads = 0) const;

    // Units in a vertical section along `section` (see lsdtt_grid_section).
    // Returns n_levels rows by section.cells.size() columns, row-major, TOP row
    // first: row k samples elevation z_k = z_bottom + (n_levels - k - 0.5) dz,
    // the centre of the k-th bin from the top. Cell (k, j) is the unit of the
    // rock at the centre of grid cell section.cells[j] and elevation z_k, i.e.
    // unit_at(x_j, y_j, z_k - uplift[cell]) in the frame of the rock at t = 0,
    // if z_k <= surface[cell] and the cell is valid; otherwise -1 (air, or a
    // nodata column). surface, uplift and mask are full-grid sized (mask may be
    // empty). Throws std::invalid_argument for bad sizes, dz <= 0 or
    // n_levels <= 0.
    [[nodiscard]] std::vector<int> unit_on_section(
        const lsdtt_raster_meta& meta, const lsdtt_grid_section& section,
        const std::vector<float>& surface, const std::vector<double>& uplift,
        const std::vector<std::uint8_t>& mask, double z_bottom, double dz, int n_levels,
        int n_threads = 0) const;

    // A per-unit property mapped through a unit grid from unit_on_grid
    // (-1 -> nodata_value).
    [[nodiscard]] static std::vector<float> map_units(const std::vector<int>&    units,
                                                      const std::vector<double>& per_unit,
                                                      float nodata_value = 0.0f);

private:
    lsdtt_potential_field field_;
    lsdtt_strat_sequence  sequence_;
};

// -----------------------------------------------------------------------------
// lsdtt_grid_section
//
// A vertical section through the grid along one column or one row, snapped to
// the cell centres so that the surface along it is exactly the elevation
// raster's.
//   axis 'x': a north-south section at fixed x (one column). `along` is the
//             y map coordinate, increasing northward.
//   axis 'y': a west-east section at fixed y (one row). `along` is the x map
//             coordinate, increasing eastward.
// cells and along are in order of increasing `along`.
// -----------------------------------------------------------------------------
struct lsdtt_grid_section
{
    char                     axis = 'x';
    int                      index = 0;          // column ('x') or row ('y')
    double                   coordinate = 0.0;   // map x ('x') or y ('y') of that column / row centre
    std::vector<std::size_t> cells;              // flat raster indices
    std::vector<double>      along;              // map coordinate of each cell centre along the section
};

// The section through the column (row) whose cell contains map coordinate x (y).
// A coordinate on the grid's outer edge belongs to the edge cell. Throws
// std::invalid_argument if the coordinate is outside the grid or not finite.
[[nodiscard]] lsdtt_grid_section lsdtt_section_at_x(const lsdtt_raster_meta& meta, double x);
[[nodiscard]] lsdtt_grid_section lsdtt_section_at_y(const lsdtt_raster_meta& meta, double y);

// -----------------------------------------------------------------------------
// lsdtt_rock_frame
//
// Cumulative rock uplift Uc (m) of every pixel since t = 0. The rock that is at
// the surface zeta today sat at elevation zeta - Uc at t = 0, which is where
// the geology is queried. Stored in double precision so that many small
// increments do not lose precision.
//
// Rock uplift is a property of the rock, so it is added on every valid pixel,
// including fixed-elevation (baselevel) pixels whose surface is held.
// -----------------------------------------------------------------------------
class lsdtt_rock_frame
{
public:
    lsdtt_rock_frame() = default;
    explicit lsdtt_rock_frame(std::size_t n_cells) : uplift_(n_cells, 0.0) {}

    // Start from an existing cumulative uplift (e.g. when resuming a run).
    explicit lsdtt_rock_frame(std::vector<double> cumulative_uplift)
        : uplift_(std::move(cumulative_uplift)) {}

    [[nodiscard]] std::size_t size() const { return uplift_.size(); }
    [[nodiscard]] const std::vector<double>& cumulative_uplift() const { return uplift_; }

    // Uc += rate * dt on every pixel with mask != 0 (mask may be empty).
    void add_uplift(double rate, double dt, const std::vector<std::uint8_t>& mask);

    // Uc[i] += rate[i] * dt on every pixel with mask != 0.
    void add_uplift(const std::vector<float>& rate, double dt,
                    const std::vector<std::uint8_t>& mask);

    // zeta - Uc on every cell (masked cells too; they are never read).
    [[nodiscard]] std::vector<double> rock_elevation(const lsdtt_raster_cpu& surface) const;

    // Uc as float32 for writing; masked cells get nodata_value.
    [[nodiscard]] std::vector<float> uplift_as_float(const std::vector<std::uint8_t>& mask,
                                                     float nodata_value) const;

private:
    std::vector<double> uplift_;
};

} // namespace lsdtt
