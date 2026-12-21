// lsdtt_lem_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Landscape Evolution Model (LEM) orchestrator.
//
// Thin wrapper around stream-power incision and Cidre hillslope transport.
// Each call to run_lem_step() executes one timestep:
//
//   1. Build the flow graph from the start-of-step DEM
//   2. Uplift (uniform or per pixel) and base-level fall
//   3. Fluvial incision (stream power, implicit solver)
//   4. Hillslope transport (Cidre / linear / roering / roering_implicit / adi)
//   5. Put fixed pixels at their pre-step elevation less any base-level fall
//
// Uplift comes before the implicit incision so that the incision solve is
// (z_new - z_old)/dt = U - K A^m S^n, with uplift acting during the erosion.
//
// All algorithms are in lsdtt_stream_power_cpu, lsdtt_hillslope_transport_cpu and
// lsdtt_hillslope_implicit_cpu.  This module only handles the step sequence and
// statistics.
// -----------------------------------------------------------------------------

#pragma once

#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "lsdtt_raster_cpu.hpp"
#include "lsdtt_hillslope_implicit_cpu.hpp"
#include "lsdtt_hillslope_newton_cpu.hpp"
#include "lsdtt_hillslope_explicit_fv_cpu.hpp"
#include "lsdtt_flowgraph_cpu.hpp"
#include "lsdtt_stream_power_tvd_cpu.hpp"
#include "lsdtt_flowinfo_cpu.hpp"
#include "lsdtt_steady_state_cpu.hpp"

namespace lsdtt
{

// Per-step tuning knobs
// =============================================================================
// Which coupling model is running
//
// lsdtt3 contains BOTH of the two standard couplings between channels and
// hillslopes, and until now which one you got was an unreported side effect of
// `incision_threshold_area`:
//
//   > 0   channels become FIXED (Dirichlet) nodes for the hillslope solve, and
//         drainage density is an INPUT -- the MuddPILE lineage, D8 routing
//   = 0   no Dirichlet set; both processes act everywhere and valley spacing,
//         hillslope length and drainage density EMERGE -- the DonkModel
//         lineage, D-infinity routing
//
// These are different experiments, not different settings, and a run that did
// not report which one it performed could not be interpreted afterwards. This
// enum names the choice; `automatic` preserves the historical inference exactly
// and only reports it.
// =============================================================================
enum class hillslope_coupling_regime
{
    // Infer from incision_threshold_area, as the code has always done. THE
    // DEFAULT, and it must stay the default: parameter files across this
    // project already depend on the implicit behaviour, and a default that
    // silently reinterpreted them would invalidate recorded measurements.
    automatic,

    // Drainage density emerges. The hillslope Dirichlet set is empty whatever
    // incision_threshold_area says.
    coupled,

    // Drainage density is imposed by the channel threshold.
    channels_as_boundaries
};

// =============================================================================
// How the hillslope step receives the step's uplift and river incision.
//
//   split   the rivers cut first, all at once; the hillslopes then respond to the
//           incised surface (and channels) held for the whole step.
//   source  the hillslopes start from the surface BEFORE the step, and uplift and
//           incision reach them as a steady rate per cell through the step.
//           Fixed pixels (channels as boundaries, base level) move at their rate.
//
// Splitting removes K A^m S^n dt from the channels in one go, which can leave
// their banks beyond Sc, where the nonlinear flux law has no solution (Perron
// 2011). `source` needs a model that accepts a rate: `roering_explicit_fv` (without
// nonlocal transport or particle tracking), or `roering_implicit` with Newton.
//
// `automatic` (the default) is source for a configuration that can take a rate and
// split for one that cannot; see resolve_hillslope_coupling_scheme.
// =============================================================================
enum class hillslope_coupling_scheme { automatic, split, source };

[[nodiscard]] const char* name_of(hillslope_coupling_scheme s) noexcept;
[[nodiscard]] hillslope_coupling_scheme parse_hillslope_coupling_scheme(const std::string& name);

struct lsdtt_lem_options;

// What opts.coupling_scheme resolves to: split or source, never automatic. An
// explicit request is returned unchanged, even where run_lem_step will refuse it.
// The hillslope model `auto` names: linear_implicit for the linear flux law, and
// roering_explicit_fv (whose integrator defaults to rkl2 where it is available) for
// the nonlinear one. Any other name is returned unchanged.
std::string resolve_hillslope_transport_model(const std::string& model,
                                              bool enable_nonlinear_hillslopes);

// True for the models that run the backward-Euler (Newton, Picard fallback) solver.
inline bool is_backward_euler_hillslope_model(const std::string& model)
{
    return model == "roering_implicit" || model == "linear_implicit";
}

[[nodiscard]] hillslope_coupling_scheme resolve_hillslope_coupling_scheme(
    const lsdtt_lem_options& opts, bool has_particle_tracker = false);

[[nodiscard]] const char* name_of(hillslope_coupling_regime r) noexcept;

// Fatal on an unrecognised name rather than defaulting: the two regimes are
// different experiments, so a typo that quietly selected one would produce a
// result the user did not ask for and could not tell apart from the one they
// did.
[[nodiscard]] hillslope_coupling_regime parse_hillslope_coupling_regime(
    const std::string& name);

// What `automatic` resolves to for a given configuration. Never returns
// `automatic`.
[[nodiscard]] hillslope_coupling_regime resolve_hillslope_coupling_regime(
    hillslope_coupling_regime requested,
    float                     incision_threshold_area,
    bool                      has_explicit_channel_mask) noexcept;

struct lsdtt_lem_options
{
    float timestep                        = 100.0f;

    // Fluvial
    float erodibility                     = 1e-3f;
    // Optional per-pixel erodibility, flat raster order on the model grid. Empty
    // (default) = use the scalar `erodibility` everywhere. Values are ABSOLUTE K
    // in the run's convention (see describe_erodibility_units), finite and > 0
    // on every valid pixel. run_lem_step checks it and reads it on every call
    // and caches nothing derived from it, so a caller may rewrite it between
    // steps. Values at DEM-nodata pixels are never read.
    std::vector<float> erodibility_field;
    float m_exponent                      = 0.45f;
    float n_exponent                      = 1.0f;
    float incision_threshold_area         = 0.0f;
    int   drainage_area_moving_average_kernel_size_pixels = 1;
    bool  divide_area_by_dx               = true;
    bool  multiply_stream_power_term_by_w_over_dx = false;
    float channel_width_w                 = 1.0f;

    // Which of the two couplings to run. `automatic` infers it from
    // incision_threshold_area, which is what the code has always done.
    hillslope_coupling_regime coupling_regime =
        hillslope_coupling_regime::automatic;
    float slope_clamp                     = 1e-5f;

    // Hillslope
    // run_lem_step throws std::invalid_argument if `source` is asked of a model
    // that cannot take a rate. A Newton failure under an explicit `source` throws
    // std::runtime_error: there is no Picard fallback, which would be split. Under
    // `automatic` that one step is taken split, with Picard, and a message on stderr.
    hillslope_coupling_scheme coupling_scheme = hillslope_coupling_scheme::automatic;
    float hillslope_diffusivity           = 1e-3f;
    // Optional per-pixel hillslope diffusivity (m^2/yr), flat raster order on the
    // model grid. Empty (default) = the scalar hillslope_diffusivity everywhere.
    // Only the "adi" hillslope model accepts it (faces take the harmonic mean of
    // the two cells; see compute_adi_hillslope_transport); run_lem_step throws
    // std::invalid_argument for any other model. Finite and >= 0 on every valid
    // pixel. Checked and read on every call, never cached, so a caller may
    // rewrite it between steps. Values at DEM-nodata pixels are never read.
    std::vector<float> hillslope_diffusivity_field;
    bool  enable_nonlinear_hillslopes     = false;
    float critical_hillslope_slope        = 0.6f;
    bool  deposit_on_hillslope_baselevels = true;
    // "linear_implicit" = backward-Euler LINEAR diffusion, D*grad^2z (the default)
    // "roering_implicit" = backward-Euler Roering (1999) NONLINEAR law; always
    //            nonlinear, whatever enable_nonlinear_hillslopes says
    // "roering_explicit_fv" = Roering law by conservative soft-critical face
    //            transfers (see explicit_fv_integrator for its time integration);
    //            always nonlinear
    // "adi" = alternating directions implicit for linear hillslope diffusion only
    // "cidre" = Carretier 2016 finite-volume forward sweep on D-infinity routing;
    //            linear or nonlinear by enable_nonlinear_hillslopes
    // "linear" = explicit FD D*grad^2z,  "roering" = explicit FD Roering 1999 (both
    //            retained for testing; not in the lsdtt-lem hillslope_model help list)
    // "auto" is NOT accepted here: resolve it with resolve_hillslope_transport_model.
    std::string hillslope_transport_model = "linear_implicit";

    // Knobs for the "roering_implicit" model (Picard / adaptive / linear-solver
    // settings).  D, U (forced to 0 - uplift is applied separately below), Sc,
    // nonlinear, boundary_conditions and n_threads are overridden from the LEM
    // options at call time; the remaining fields are taken from here.
    lsdtt_roering_implicit_options roering_implicit_opts;

    // Force the legacy Picard path for transient roering_implicit steps. The
    // default is Newton, which converges near Sc where Picard limit-cycles.
    // Picard remains the automatic fallback when Newton fails or Eigen is absent.
    bool hillslope_force_picard = false;

    // Explicit finite-volume path (hillslope_model roering_explicit_fv). Ignored by every other model.
    double explicit_fv_r_match = 0.99;
    double explicit_fv_cfl_safety = 0.9;
    double explicit_fv_nonlocal_fraction = 0.0;
    double explicit_fv_nonlocal_activation_ratio = 0.8;
    double explicit_fv_nonlocal_deposition_probability = 0.5;
    int explicit_fv_nonlocal_max_hops = 4;
    explicit_fv_integrator explicit_fv_time_integrator = explicit_fv_integrator::automatic;
    int explicit_fv_rkl2_max_stages = 81;
    double explicit_fv_rkl2_error_tolerance_metres = 1e-3;

    // Optional explicit channel (Dirichlet) mask for the hillslope step: cell != 0
    // marks a fixed-elevation channel pixel.  Empty (default) = derive is_channel
    // from the drainage-area threshold.  Overrides the area-derived set for all
    // hillslope models that use channels (roering, roering_implicit, cidre).
    std::vector<std::uint8_t> explicit_channel_mask;

    // Uplift
    float uplift_rate                     = 1e-4f;
    // Optional per-pixel uplift rate (m/yr), flat raster order on the model grid.
    // Empty (default) = the scalar uplift_rate everywhere. ABSOLUTE rates, finite
    // on every valid pixel; zero and negative (subsidence) are allowed. Checked
    // and read on every call, never cached. Never applied to the fixed pixels in
    // boundary_flats; values at DEM-nodata pixels are never read.
    std::vector<float> uplift_field;

    // Rate (m/yr, positive = down) at which the fixed-elevation pixels supplied in
    // boundary_flats are lowered over the step, instead of being restored to their
    // pre-step elevation.  This is the base-level fall that drives a transient pulse
    // of incision up the channel network.  0 (default) = static base level.
    float baselevel_fall_rate             = 0.0f;

    // Fill lsdtt_lem_step_stats::erosion_rate with the per-pixel erosion rate.
    // Off by default: it allocates a grid-sized vector every step.
    bool  compute_erosion_rate_field      = false;

    // Process switches
    bool  enable_d8_fluvial_erosion       = true;
    // D8 fluvial scheme: implicit (Braun & Willett) or tvd (explicit, flux-limited,
    // substepped; lsdtt_stream_power_tvd_cpu.hpp). tvd needs D8 routing.
    fluvial_incision_algorithm fluvial_incision_algorithm_choice = fluvial_incision_algorithm::implicit;
    double       fluvial_cfl_safety      = 0.9;
    flux_limiter fluvial_flux_limiter    = flux_limiter::van_leer;
    bool  enable_dinf_fluvial_erosion     = false;
    bool  enable_hillslope_transport      = false;
    bool  enable_uplift                   = true;

    // Boundary conditions for D-inf routing (north/east/south/west)
    std::string boundary_conditions       = "oooo";

    int   n_threads                       = 0;
};

// Per-step diagnostics returned alongside the updated DEM
struct lsdtt_lem_step_stats
{
    float delta_max_elevation;        // |max(z_new) - max(z_old)|
    float delta_mean_elevation;       // |mean(z_new) - mean(z_old)|
    float max_local_elevation_change; // max|z_new[i] - z_old[i]|

    // 99.9th percentile of |z_new - z_old|.
    //
    // Reported alongside the maximum because the maximum is not a usable
    // convergence measure on its own: it is a max over the whole grid, so a
    // handful of cells anywhere can hold it up indefinitely while the landscape
    // is otherwise steady. Measured on a coupled run held at 6 Myr, forty cells
    // (0.1% of the domain) in one four-column-wide channel reach sat at 0.15-0.37
    // m per step while the median cell moved 0.004 m -- the same failure mode as
    // the SOR max-norm criterion, where a measure-zero set vetoed convergence for
    // everything. Use this for steady-state tests and the maximum for diagnosis.
    float p999_local_elevation_change;
    float mean_erosion_rate;          // mean erosion (m/yr), before uplift, valid pixels only
    float max_erosion_rate;           // max erosion (m/yr), before uplift, valid pixels only

    // Per-pixel erosion rate over the step (m/yr, positive = erosion, uplift backed
    // out), in flat raster order.  Empty unless opts.compute_erosion_rate_field is
    // set -- it costs a full-grid allocation per step.  This is the field in which a
    // transient pulse of incision is visible: knickpoints show up as a band of high
    // erosion rate migrating up the channel network.
    std::vector<float> erosion_rate;

    // Courant number of the D8 fluvial step, C = c dt / L with c = n K w a^m S^(n-1)
    // (see lsdtt_stream_power_tvd_cpu.hpp), on the surface the fluvial step saw.
    // It measures how much the implicit step smears knickpoints: a slope break
    // spreads to sqrt(dx (1 + C) X) after travelling X. Zero when no D8 fluvial
    // step ran (D-infinity is not reported yet).
    double       fluvial_max_courant_number  = 0.0;
    std::int64_t fluvial_incising_cells      = 0;
    std::int64_t fluvial_courant_above_one   = 0;
    // Substeps the tvd fluvial scheme took (0 for the implicit scheme).
    int          fluvial_n_substeps          = 0;
};

// Run one LEM timestep.
//
// boundary_flats: flat indices of pixels held at fixed elevation throughout
//   the step.  Typically the outer-edge pixels on open boundaries.
//   They are never uplifted: their elevations stay at the pre-step values.
//
// Returns the updated DEM and step statistics.
std::pair<lsdtt_raster_cpu, lsdtt_lem_step_stats>
run_lem_step(
    const lsdtt_raster_cpu&           dem,
    const lsdtt_lem_options&          opts,
    const std::vector<std::int64_t>&  boundary_flats,
    // Optional cached linear algebra, held by the caller across timesteps. For a
    // linear hillslope run with a fixed dt the matrix is identical every step, so
    // passing one turns per-step assemble/analyse/factorise/solve into a solve.
    // Passing nullptr disables caching and changes nothing else.
    lsdtt_hillslope_newton_workspace* hillslope_ws = nullptr,
    lsdtt_hillslope_explicit_fv_workspace* explicit_fv_ws = nullptr,
    lsdtt_hillslope_particle_tracker* particle_tracker = nullptr
);

// ---------------------------------------------------------------------------
// Time-varying forcing
//
// A forcing history makes the tectonic/base-level drivers functions of model
// time, so a run can impose e.g. a pulse of incision: a window of rapid
// base-level fall that sends a wave of incision up the channel network, which
// the hillslopes then respond to.
//
// The history is read from a CSV with a header row and the columns
//
//     time_yr, uplift_rate, baselevel_fall_rate
//
// and is applied as a PIECEWISE-CONSTANT (step) function of time: the forcing
// in force at time t is that of the last row with time_yr <= t.  Steps, not
// interpolation, so that a pulse has sharp on/off edges (interpolating would
// smear them across the surrounding rows).  Before the first row's time_yr, the
// first row's values apply.
// ---------------------------------------------------------------------------
struct lsdtt_lem_forcing_point
{
    float time_yr             = 0.0f;
    float uplift_rate         = 0.0f;   // m/yr
    float baselevel_fall_rate = 0.0f;   // m/yr, positive = base level falls

    // Optional process parameters. NEGATIVE means "not given in this row": the
    // run keeps the value from its parameter file. Stepping either one through
    // time is how a run walks the channelization index CI = K l^(m+n) / D^n
    // (Bonetti et al. 2020) and so drives a network from simple to branched.
    float erodibility           = -1.0f;   // K
    float hillslope_diffusivity = -1.0f;   // D, m^2/yr
};

struct lsdtt_lem_forcing_history
{
    std::vector<lsdtt_lem_forcing_point> points;   // sorted by time_yr

    bool empty() const { return points.empty(); }

    // The forcing in force at model time t (piecewise constant, see above).
    lsdtt_lem_forcing_point at(float time_yr) const;
};

// Read a forcing history from a CSV.  Throws std::runtime_error if the file
// cannot be opened, the required columns are missing, or an erodibility cell
// holds a value <= 0 (leave it empty to keep the previous value).  Column order is taken
// from the header, so the columns may appear in any order; uplift_rate and
// baselevel_fall_rate are each optional and default to 0.  erodibility and
// hillslope_diffusivity are optional too, but an absent column or an empty cell
// means "keep the parameter-file value" (stored as a negative number), not 0.
lsdtt_lem_forcing_history
load_lem_forcing_history(const std::string& csv_path);

// Build the Dirichlet channel mask (1 = channel) that the hillslope step of
// run_lem_step() would use for this DEM: opts.explicit_channel_mask when it is
// supplied, otherwise the pixels whose D-infinity drainage area reaches
// opts.incision_threshold_area.  Exposed so a caller can write the frozen
// channel network of a completed run to a raster and feed it back in as
// channel_mask_fname for a hillslopes-only run.
std::vector<std::uint8_t>
compute_lem_channel_mask(
    const lsdtt_raster_cpu&  dem,
    const lsdtt_lem_options& opts
);

// -----------------------------------------------------------------------------
// build_boundary_flats
//
// The fixed-elevation boundary pixels for a domain, as consumed by the LEM
// solvers' `boundary_flats` argument.
//
// A valid pixel is a boundary pixel when any of its eight neighbours is either
// outside the grid across a FIXED edge, or a masked-out pixel lying in a fixed
// direction. `boundary_conditions` is the usual four characters (N, E, S, W);
// 'o' (open) and 'b' (baselevel) are fixed, 'n' (no flux) and 'p' (periodic)
// are not.
//
// Testing the mask as well as the rectangle is what makes this work on a
// non-rectangular domain -- see apply_sinuous_domain_mask -- where the real
// boundary follows the mask edge and steps in and out of the grid interior.
// -----------------------------------------------------------------------------
[[nodiscard]] std::vector<std::int64_t> build_boundary_flats(
    const lsdtt_raster_cpu& dem,
    const std::string&      boundary_conditions
);

// -----------------------------------------------------------------------------
// snap_lem_surface_to_fluvial_steady_state
//
// One analytical steady-state snap of a surface: fill_pits (fill_min_slope,
// boundary_conditions), build the flow object with the CALLER's options (D8 or
// D-infinity), then compute_d8_ / compute_dinf_fluvial_steady_state. Used by
// the lsdtt-lem initial snap and by each cycle of its steady-state branch, so
// the two cannot drift apart.
//
// before_solve, if given, is called with the filled surface and a mutable copy
// of ss_opts just before the solve: it is where a per-step erodibility source
// (e.g. lithology) rewrites ss_opts.erodibility_field from the surface.
//
// Returns the steady-state result and the drainage area of the flow object it
// was solved on. Throws whatever the fill, flow build or solve throws.
// -----------------------------------------------------------------------------
struct lsdtt_lem_snap_result
{
    lsdtt_fluvial_steady_state_result steady;
    std::vector<double>               drainage_area;
};

lsdtt_lem_snap_result snap_lem_surface_to_fluvial_steady_state(
    const lsdtt_raster_cpu&                   dem,
    lsdtt_fluvial_steady_state_options        ss_opts,
    bool                                      use_dinf,
    const lsdtt_flowinfo_options&             fi_opts,
    const lsdtt_flowgraph_options&            fg_opts,
    float                                     fill_min_slope,
    const std::string&                        boundary_conditions,
    int                                       n_threads,
    const std::function<void(const lsdtt_raster_cpu&,
                             lsdtt_fluvial_steady_state_options&)>& before_solve = {});

} // namespace lsdtt
