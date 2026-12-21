// lsdtt_potential_lithology_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Rutger Vervoordeldonk
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Stratigraphic potential field phi(x, y, z).
//
// phi is a scalar field defined everywhere in the rock. Within one conformable
// series it increases from older to younger strata, and every geological contact
// is a level set of it: the surface on which phi equals that contact's value.
// Which unit a point lies in follows from comparing phi with the contact values;
// that is lsdtt_potential_stratigraphy_cpu.
//
// HOW phi IS BUILT: AS A HISTORY OF DEFORMATION
//
// The rock starts as flat-lying layers, where phi is simply elevation, phi = z.
// It is then deformed by an ordered list of steps, oldest first. Each step is a
// map that carries every point of the rock from where it was before the step to
// where it is after it. To evaluate phi at a point today, the steps are undone,
// youngest first, until the point is back in the flat layers; phi is the
// elevation it has there:
//
//     phi(x) = z-component of  restore_1( restore_2( ... restore_N(x) ) )
//
// So phi is "the elevation this piece of rock had before it was deformed", and
// contact levels are elevations in the undeformed column.
//
// Steps are therefore COMPOSED, not added. Summing two phi fields does not give
// a deformed structure: the sum of a tilted plane and a fold is a field whose
// level sets are folds of the wrong amplitude on a sheared reference. Composing
// them does: a fold followed by a tilt is a tilted fold, with its axial surface
// and hinge lines rotated with the beds. The order matters, as it does in the
// rock: a tilt followed by a fold is a fold of beds that were already dipping.
//
// Two kinds of step are provided:
//
//   lsdtt_phi_planar  A rigid rotation about a horizontal strike line. Applied
//                     to flat layers it gives planar beds with the given dip and
//                     dip direction; applied after other steps it tilts the
//                     whole structure.
//   lsdtt_phi_folded  Cylindrical sine folds made by simple shear parallel to
//                     the axial surface (similar folds), upright or inclined.
//
// Conventions: x east, y north, z up, metres. Angles in degrees. Azimuths
// (dip direction, trend) clockwise from north. Coordinates are map coordinates
// (the raster's x and y); see lsdtt_cell_centre_x / _y for the grid. lsdtt3
// rasters are north-up, so row 0 is the NORTHERN edge of the grid.
//
// Periodic boundaries: across a periodic axis the field must repeat, or the
// units jump at the seam. lsdtt_potential_field::check_periodic throws if they
// would.
// -----------------------------------------------------------------------------

#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "lsdtt_raster_meta.hpp"

namespace lsdtt
{

// -----------------------------------------------------------------------------
// lsdtt_phi_planar
//
// A rotation about the horizontal strike line through (x0, y0, z0) that turns a
// horizontal plane into one dipping at `dip` towards `dip_direction`.
//
// On its own (flat layers, then this step):
//
//     phi = z0 + n . (p - p0)
//
// where n is the unit normal to bedding, pointing towards younger strata. phi is
// then the signed distance from the plane through p0, plus z0, so differences in
// phi are true stratigraphic thicknesses and the contact through p0 has
// phi = z0.
//
// overturned = true turns the beds upside down: the rotation is by 180 - dip
// about the strike line, towards dip_direction + 180, so strata young
// downwards.
// -----------------------------------------------------------------------------
struct lsdtt_phi_planar
{
    double dip           = 0.0;    // degrees, 0 (horizontal) to 90 (vertical)
    double dip_direction = 0.0;    // degrees clockwise from north
    bool   overturned    = false;
    double x0 = 0.0, y0 = 0.0, z0 = 0.0;   // a point on the rotation (strike) axis

    // Throws std::invalid_argument naming the bad parameter.
    void validate() const;

    // Unit normal to bedding after this rotation, pointing towards younger
    // strata: (nx, ny, nz).
    [[nodiscard]] std::array<double, 3> normal() const;

    // Undo the rotation: carry a point from after this step to before it.
    void restore(double& x, double& y, double& z) const;

    // Apply the rotation: carry a point from before this step to after it.
    void deform(double& x, double& y, double& z) const;
};

// -----------------------------------------------------------------------------
// lsdtt_phi_folded
//
// Cylindrical sine folds, similar style, made by simple shear parallel to the
// axial surface.
//
// Upright folds (axial_dip = 90). Every horizon is the surface
//
//     z = L + amplitude * cos(2 pi * across / wavelength) - along * tan(plunge)
//
// where L is its phi value, across is the horizontal distance perpendicular to
// the fold axis and along the horizontal distance along it, both from
// (x0, y0). An anticline crest runs through (x0, y0). The steepest limb dip is
// atan(2 pi amplitude / wavelength). Differences in phi are vertical
// thicknesses; on the limbs the true thickness is smaller.
//
// Inclined folds (axial_dip < 90). The axial surface runs parallel to the fold
// axis and dips at axial_dip to the RIGHT of the trend direction (with trend 90
// the axes run east-west and the axial surface dips south; use trend 270 to
// make it dip north). Flat layers are displaced along the down-dip direction of
// the axial surface by amplitude * cos(2 pi u / wavelength), where u is
// constant along that direction. The vertical part of the displacement is
// still amplitude * cos(...), so amplitude and wavelength keep their meaning.
// The axial surface of the horizon phi = z0 passes through its crest at
// (x0, y0, z0 + amplitude); deeper horizons have their crests further in the
// dip direction of the axial surface. For upright folds z0 has no effect.
//
// With a = 2 pi amplitude / wavelength and c = 1 / tan(axial_dip) the limbs dip
// at atan(a / (1 + a c)) (gentle) and atan2(a, 1 - a c) (steep, the forelimb).
// The forelimb is vertical when a c = 1 and overturned when a c > 1.
//
// Plunge: the hinge lines descend at `plunge` degrees in the direction of
// trend (a vertical shear, so horizons stay copies of one another). A negative
// plunge descends the other way.
// -----------------------------------------------------------------------------
struct lsdtt_phi_folded
{
    double amplitude  = 0.0;    // m, >= 0: half the crest-to-trough height
    double wavelength = 1.0;    // m, > 0: crest to crest, horizontal, across the axis
    double trend      = 0.0;    // degrees clockwise from north: azimuth of the axis
    double plunge     = 0.0;    // degrees, in (-90, 90)
    double axial_dip  = 90.0;   // degrees, in (0, 90]; 90 = upright
    double x0 = 0.0, y0 = 0.0;  // a point on an anticline crest line (m)
    double z0 = 0.0;            // see above; only matters for inclined folds

    void validate() const;

    [[nodiscard]] bool upright() const { return axial_dip == 90.0; }

    // (gentle, steep) limb dips in degrees, measured in the profile plane and
    // ignoring plunge. A steep value above 90 means that limb is overturned.
    [[nodiscard]] std::pair<double, double> limb_dips() const;
    [[nodiscard]] bool overturned() const { return limb_dips().second > 90.0; }

    // Horizontal coordinates relative to the axis through (x0, y0):
    // across is positive to the right looking along trend, along is positive
    // in the trend direction.
    void axis_coordinates(double x, double y, double& across, double& along) const;

    void restore(double& x, double& y, double& z) const;
    void deform(double& x, double& y, double& z) const;
};

using lsdtt_phi_step = std::variant<lsdtt_phi_planar, lsdtt_phi_folded>;

// One line describing a step and its parameters, e.g. for a run log.
[[nodiscard]] std::string describe_phi_step(const lsdtt_phi_step& step);

// Map coordinates of the centre of column c / row r of a north-up raster.
// Row 0 is the northern edge: y = y_min + (n_rows - r - 0.5) * cell_size.
[[nodiscard]] double lsdtt_cell_centre_x(const lsdtt_raster_meta& meta, int c);
[[nodiscard]] double lsdtt_cell_centre_y(const lsdtt_raster_meta& meta, int r);

// -----------------------------------------------------------------------------
// lsdtt_potential_field
//
// Flat layers plus an ordered list of deformation steps, oldest first. With no
// steps phi = z (flat-lying strata).
// -----------------------------------------------------------------------------
class lsdtt_potential_field
{
public:
    lsdtt_potential_field() = default;

    // Validates every step; throws std::invalid_argument naming the step.
    explicit lsdtt_potential_field(std::vector<lsdtt_phi_step> steps);

    // Appends a step as the youngest. Validates it.
    void add_step(const lsdtt_phi_step& step);

    [[nodiscard]] const std::vector<lsdtt_phi_step>& steps() const { return steps_; }
    [[nodiscard]] std::size_t n_steps() const { return steps_.size(); }

    // Undo every step, youngest first: where the point (x, y, z) was in the
    // flat layers.
    void restore(double& x, double& y, double& z) const;

    // Apply every step, oldest first: where a point of the flat layers is now.
    void deform(double& x, double& y, double& z) const;

    // phi at one point.
    [[nodiscard]] double evaluate(double x, double y, double z) const;

    // phi at every cell centre of a grid, at elevation z[i] (flat raster
    // order). Cells with mask[i] == 0 get NaN. mask may be empty (all valid).
    // Throws std::invalid_argument if the sizes do not match the grid.
    [[nodiscard]] std::vector<double> evaluate_on_grid(
        const lsdtt_raster_meta&         meta,
        const std::vector<double>&       z,
        const std::vector<std::uint8_t>& mask,
        int                              n_threads = 0) const;

    // Throws std::invalid_argument if phi does not repeat across a periodic
    // axis of the grid. boundary_conditions is the usual N, E, S, W string:
    // 'p' in E or W makes x periodic, in N or S makes y periodic. On a periodic
    // axis the period is n * cell_size. phi is compared at sample points one
    // period apart, between elevations z_low and z_high; the message names the
    // boundary pair and, where a step on its own would fail too, why.
    void check_periodic(const std::string&       boundary_conditions,
                        const lsdtt_raster_meta& meta,
                        double                   z_low,
                        double                   z_high) const;

private:
    std::vector<lsdtt_phi_step> steps_;
};

// -----------------------------------------------------------------------------
// Structure CSV
//
// One deformation step per row, oldest first, with a header row. Columns:
//
//   type           planar | folded                                  (required)
//   step           optional integer; if present it must increase down the file
//   name           optional free text, for the log
//   dip, dip_direction, overturned                                  (planar)
//   amplitude, wavelength, trend, plunge, axial_dip                 (folded)
//   x0, y0, z0                                                      (both)
//
// Blank cells take the defaults above; dip (planar) and amplitude and
// wavelength (folded) are required. A non-blank cell that the row's type does
// not use, or an unknown column, is an error, so a misspelt header cannot
// silently fall back to a default. overturned accepts true/false/yes/no/1/0.
//
// x_offset and y_offset are added to every x0 and y0 (pass the grid's x_min
// and y_min to give them relative to the lower-left corner of the grid).
//
// Throws std::runtime_error naming the file, the data row and the problem. A
// file with a header and no rows gives flat-lying layers.
// -----------------------------------------------------------------------------
lsdtt_potential_field load_potential_field_csv(const std::string& path,
                                               double x_offset = 0.0,
                                               double y_offset = 0.0);

} // namespace lsdtt
