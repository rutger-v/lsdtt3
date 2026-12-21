// lsdtt_hillslope_explicit_fv_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

// =============================================================================
// lsdtt_hillslope_explicit_fv_cpu.hpp
//
// Conservative face-transfer hillslope solver for hillslope_model:
// roering_explicit_fv in lsdtt-lem and LandscapeModel. It advances the fluxes with
// forward Euler (ftcs) or Runge-Kutta-Legendre super-time-stepping (rkl2), and can
// add bounded nonlocal transport and sparse Lagrangian particle tracing.
// =============================================================================

#ifndef LSDTT_HILLSLOPE_EXPLICIT_FV_CPU_HPP
#define LSDTT_HILLSLOPE_EXPLICIT_FV_CPU_HPP

#include <cstdint>
#include <string>
#include <vector>

#include "lsdtt_raster_cpu.hpp"

namespace lsdtt
{

enum class lsdtt_hillslope_particle_status : std::uint8_t
{
    active = 0,
    exported = 1
};

// Sparse Lagrangian superparticles. Structure-of-arrays storage keeps the hot
// particle loop contiguous and permits independent parallel updates.
struct lsdtt_hillslope_particle_tracker
{
    std::vector<std::uint64_t> id;
    std::vector<std::int64_t> cell;
    std::vector<double> weight;
    std::vector<std::uint32_t> source_id;
    std::vector<double> age;
    std::vector<double> distance_cells;
    std::vector<std::uint8_t> status;

    double mixing_depth = 1.0;
    std::uint64_t seed = 1;
    std::uint64_t substep_index = 0;

    [[nodiscard]] std::size_t size() const noexcept { return id.size(); }
};

// Deterministic volume-weighted systematic seeding. inverse_density=100 means
// approximately one particle per 100 valid cells. Every particle receives equal
// weight and the weights sum to valid_area * mixing_depth.
lsdtt_hillslope_particle_tracker seed_sparse_hillslope_particles(
    const lsdtt_raster_cpu& dem,
    std::size_t inverse_density,
    double mixing_depth,
    std::uint64_t seed = 1,
    const std::vector<std::uint8_t>& exclude = {});

// How the explicit solver advances in time. Both use the same fluxes and the same
// soft-critical law.
//
//   ftcs       forward Euler, subcycled at its stability limit. First order.
//   rkl2       Runge-Kutta-Legendre super-time-stepping (Meyer, Balsara & Aslam
//              2014). Second order; the stable step grows as the square of the
//              number of stages. Not available with nonlocal transport or particles.
//   automatic  ftcs if it needs at most three substeps, otherwise rkl2.
enum class explicit_fv_integrator { ftcs, rkl2, automatic };
[[nodiscard]] const char* name_of(explicit_fv_integrator i) noexcept;
[[nodiscard]] explicit_fv_integrator parse_explicit_fv_integrator(const std::string& name);

struct lsdtt_hillslope_explicit_fv_options
{
    double D = 1e-3;
    double U = 0.0;
    double Sc = 0.8;
    double r_match = 0.99;
    double cfl_safety = 0.9;

    // Optional deterministic nonlocal split of near-critical excess flux.
    // Zero fraction preserves the local solver bit-for-bit.
    double nonlocal_fraction = 0.0;
    double nonlocal_activation_ratio = 0.8;
    double nonlocal_deposition_probability = 0.5;
    int nonlocal_max_hops = 4;
    std::string boundary_conditions = "oooo";
    long max_substeps = 1000000;
    int max_multirate_level = 20;
    int n_threads = 0;

    explicit_fv_integrator integrator = explicit_fv_integrator::ftcs;
    // Most stages in one RKL2 superstep (an even number is lowered by one).
    int rkl2_max_stages = 81;
    // Largest estimated error of one RKL2 superstep, at any cell (m). Stability alone
    // does not bound the error. 0 switches the control off.
    double rkl2_error_tol = 1e-3;

    // Optional rate of elevation change (m/yr) from other processes, one value per
    // cell: uplift less river incision, for example. Empty = none. It acts in every
    // substep. A solved cell receives it as a source, on top of U; a fixed cell
    // (channel or 'o' edge) MOVES at it and ignores the hillslope flux. Every valid
    // cell's value must be finite. Not available in the multirate form.
    std::vector<double> source_rate;
};

struct lsdtt_hillslope_explicit_fv_workspace
{
    std::vector<double> elevation;
    std::vector<double> elevation_new;
    std::vector<double> q_east;
    std::vector<double> q_south;
    std::vector<double> q_nonlocal_east;
    std::vector<double> q_nonlocal_south;

    // RKL2 only.
    std::vector<double> rate_start;
    std::vector<double> rate_stage;
    std::vector<double> stage_old;

    // Multirate edge schedule, retained to avoid repeated allocations.
    std::vector<std::size_t> edge_a;
    std::vector<std::size_t> edge_b;
    std::vector<int> edge_row;
    std::vector<int> edge_col;
    std::vector<std::uint8_t> edge_direction; // 0 east, 1 south
    std::vector<std::uint8_t> edge_colour;
    std::vector<std::uint8_t> edge_level;
    std::vector<double> edge_transfer;
};

struct lsdtt_hillslope_explicit_fv_result
{
    lsdtt_raster_cpu elevation;

    long n_substeps = 0;                      // FTCS substeps, or accepted RKL2 supersteps
    long long n_rate_evaluations = 0;         // evaluations of the fluxes of the whole grid
    bool used_rkl2 = false;
    long n_rejected_supersteps = 0;           // RKL2: unstable, or over the error tolerance
    long n_rejected_for_error = 0;            // RKL2: of those, over the error tolerance
    double max_error_estimate = 0.0;          // RKL2: largest estimate accepted (m)
    int max_stages = 0;                       // RKL2: most stages in an accepted superstep
    long long n_face_evaluations = 0;
    long long n_face_events = 0;
    int max_multirate_level = 0;
    long stability_bin_violations = 0;
    double min_substep = 0.0;
    double max_substep = 0.0;

    long initial_active_faces = 0;
    long initial_faces_r70 = 0;
    long initial_faces_r80 = 0;
    long initial_faces_r85 = 0;
    long initial_faces_r100 = 0;
    double initial_max_slope_ratio = 0.0;
    double final_max_slope_ratio = 0.0;

    // Positive means net volume left solved cells through a channel or 'o' cell.
    // On a closed domain this should be zero to round-off.
    double net_dirichlet_export_volume = 0.0;
    long long nonlocal_face_events = 0;
    double nonlocal_routed_volume = 0.0;
    double nonlocal_export_volume = 0.0;
    double nonlocal_mean_hops = 0.0;
    long long tracker_moves = 0;
    long long tracker_exports = 0;
    long long tracker_active = 0;

    bool completed = false;
    std::string message;
};

// Advance the soft-critical flux law over dt_total. Channel cells and 'o' edge
// cells are fixed. is_channel may be empty (no channel Dirichlet set) or have
// one byte per raster cell.
lsdtt_hillslope_explicit_fv_result compute_hillslope_explicit_fv_transport(
    const lsdtt_raster_cpu& dem,
    const std::vector<std::uint8_t>& is_channel,
    double dt_total,
    const lsdtt_hillslope_explicit_fv_options& options,
    lsdtt_hillslope_explicit_fv_workspace* workspace = nullptr,
    lsdtt_hillslope_particle_tracker* tracker = nullptr);

// Experimental local-time-step form. Each face is assigned a power-of-two
// update level from its local tangent modulus. Transfers due at one fine tick
// are computed from the same frozen field, then applied in deterministic,
// conflict-free edge colours. U must be zero: uplift remains the separate LEM
// process and is not locally subcycled.
lsdtt_hillslope_explicit_fv_result compute_hillslope_explicit_fv_transport_multirate(
    const lsdtt_raster_cpu& dem,
    const std::vector<std::uint8_t>& is_channel,
    double dt_total,
    const lsdtt_hillslope_explicit_fv_options& options,
    lsdtt_hillslope_explicit_fv_workspace* workspace = nullptr);

} // namespace lsdtt

#endif // LSDTT_HILLSLOPE_EXPLICIT_FV_CPU_HPP
