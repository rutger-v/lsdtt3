// lsdtt_cosmo_storage_detectability_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Stage 0 of the cosmogenic sand-storage tracer: the detectability analysis.
//
// Idealised single-site histories, no landscape:
//   * a grain inherits the steady-state concentration of a source eroding at
//     epsilon, is stored at depth z for time t_s at a store site (which may be
//     lower and topographically shielded), then is exhumed and mixed with
//     unstored grains in quartz-mass fraction f_s;
//   * a step change in erosion rate (the existing transient, for comparison);
//   * landslide material: the depth-averaged steady profile 0..D mixed in
//     fraction f_ls.
// Each mixture is formed in atoms per unit quartz mass and only then turned
// into a ratio or an apparent (steady-state) erosion rate.
//
// PRODUCTION. One scaling scheme and one muon scheme per run, with
// the same names and meanings as lsdtt-cosmo-prediction:
//   scaling_scheme  stone | lsdn
//   muon_scheme     Braucher | BraucherBorchers | Granger | Schaller |
//                   newCRONUS | cronusEmulatorSt | cronusEmulatorLSDn
// A site's production is reduced to four pathways (spallation + three muon
// terms), each with a surface rate P_i (atoms g^-1 yr^-1) and an attenuation
// length Gamma_i (g cm^-2):
//   * non-emulator schemes: P_i = P0 * F_i after reset_scaling() and
//     scale_F_values(S * topo_shielding), exactly as the particle and the
//     raster kernels see them;
//   * emulator schemes: spallation P = p0_spallation * S * topo_shielding, the
//     muon P_k and Gamma_k from cronus_emulator_terms() at the site pressure,
//     exactly as the steady-state emulator path in lsdtt_cosmo_raster_cpu.
//
// CLOSED FORMS. Every quantity below is the analytic solution the particle
// (lsdtt_crn_particle) uses, written against the four pathways. For the
// non-emulator schemes the unit tests prove the two agree. lsdtt3 supports the
// emulator schemes in steady state only (the particle and the transient
// kernels refuse them), so for those schemes the burial and step-change
// results here are a NEW use of the emulator production, not a check of an
// existing path. Nothing in the locked cosmogenic code is changed.
//
// Units: concentration atoms g^-1; erosion rate g cm^-2 yr^-1 (effective);
// depth g cm^-2 (mass depth); time yr.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_DETECTABILITY_CPU_HPP
#define LSDTT_COSMO_STORAGE_DETECTABILITY_CPU_HPP

#include <string>
#include <vector>

#include "lsdtt_crn_parameters.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

// Surface production of one nuclide at one site, by pathway.
struct PathwayProduction
{
    double lambda   = 0.0;                    // yr^-1
    double P[4]     = {0.0, 0.0, 0.0, 0.0};   // atoms g^-1 yr^-1, surface
    double Gamma[4] = {160.0, 1.0, 1.0, 1.0}; // g cm^-2

    double total() const { return P[0] + P[1] + P[2] + P[3]; }
};

enum class Nuclide { Be10 = 0, Al26 = 1, C14 = 2 };
const char* nuclide_name(Nuclide n);

struct ProductionChoice
{
    std::string scaling_scheme = "stone";            // stone | lsdn
    std::string muon_scheme    = "BraucherBorchers";
    std::string atmosphere     = "ERA40";            // ERA40 | NCEP | standard
};

struct SiteSpec
{
    double latitude_deg   = 0.0;
    double longitude_deg  = 0.0;
    double elevation_m    = 0.0;
    double topo_shielding = 1.0;   // multiplies the spallation (and, for
                                   // non-emulator schemes, total) scaling
};

struct SiteProduction
{
    SiteSpec    site;
    std::string atmosphere_used;   // what the pressure actually came from
    double      pressure_hpa = 0.0;
    double      scaling[3]   = {0.0, 0.0, 0.0};   // S per nuclide (before topo)
    PathwayProduction nuclide[3];

    const PathwayProduction& of(Nuclide n) const
    { return nuclide[static_cast<int>(n)]; }
};

bool is_emulator_muon_scheme(const std::string& muon_scheme);

// Throws std::invalid_argument for an unknown scheme, for an emulator scheme
// paired with the other scaling scheme (cronusEmulatorSt needs stone,
// cronusEmulatorLSDn needs lsdn), or for lsdn without the LSDn grids.
void validate_production_choice(const ProductionChoice& choice,
                                const CrnNcData& nc);

SiteProduction build_site_production(const SiteSpec& site,
                                     const ProductionChoice& choice,
                                     const CrnNcData& nc);

// ---- closed forms ----------------------------------------------------------

// Steady-state concentration at mass depth d below an eroding surface.
double steady_state_conc(const PathwayProduction& p, double eff_erate,
                         double depth_g_cm2 = 0.0);

// Steady-state concentration averaged over [d_top, d_bot] (a landslide that
// removes that slab, or a depth-integrated sample).
double steady_state_conc_depth_average(const PathwayProduction& p,
                                       double eff_erate,
                                       double d_top_g_cm2, double d_bot_g_cm2);

// A grain at fixed mass depth d for time t (no erosion above it).
double buried_conc(const PathwayProduction& p, double conc_start,
                   double depth_g_cm2, double t_yr);

// Surface concentration t yr after an instantaneous change from eff_erate_old
// to eff_erate_new (the material now at the surface was at depth
// eff_erate_new * t at the change).
double step_change_conc(const PathwayProduction& p, double eff_erate_old,
                        double eff_erate_new, double t_yr);

// Constant exposure at the surface, no erosion, from zero.
double exposure_conc(const PathwayProduction& p, double t_yr);

// Effective integration time tau_eff = steady_state_conc / total production.
double tau_eff(const PathwayProduction& p, double eff_erate);

// Fraction of the inherited surface concentration produced by the muon
// pathways (1..3).
double muon_share_of_inherited(const PathwayProduction& p, double eff_erate);

// Invert a surface concentration to the steady-state erosion rate that
// produces it (bisection in log erosion rate). Returns NaN when the
// concentration is not reachable by any erosion rate in
// [min_eff_erate, max_eff_erate].
double apparent_eff_erate(const PathwayProduction& p, double conc,
                          double min_eff_erate = 1.0e-7,
                          double max_eff_erate = 100.0);

// Erosion rate at which tau_eff of two nuclides are equal (NaN if they do not
// cross within the bracket).
double tau_crossover_eff_erate(const PathwayProduction& a,
                               const PathwayProduction& b,
                               double min_eff_erate = 1.0e-5,
                               double max_eff_erate = 10.0);

// ---- the Stage 0 sweep -----------------------------------------------------

struct DetectabilitySettings
{
    double rock_density_kg_m3 = 2650.0;
    double fill_density_kg_m3 = 1800.0;

    std::vector<double> erosion_rates_mm_kyr;      // true source erosion rates
    std::vector<double> storage_depths_m;
    std::vector<double> storage_times_yr;
    std::vector<double> stored_fractions;          // f_s, quartz mass
    std::vector<double> store_elevation_drops_m;   // store below source
    std::vector<double> store_topo_shielding;      // store's topographic shielding

    std::vector<double> step_change_factors;       // eps_new / eps_old
    std::vector<double> step_change_times_yr;

    std::vector<double> landslide_depths_m;
    std::vector<double> landslide_fractions;       // f_ls, quartz mass

    // Detection limit = analytical relative uncertainty + buffer. A negative
    // uncertainty means "not set": the matching flags are not computed.
    // Be-10 and C-14 default to the same value; a ratio's limit is
    // the two combined in quadrature, plus the buffer.
    double be10_relative_uncertainty = 0.03;
    double c14_relative_uncertainty  = 0.03;
    double al26_relative_uncertainty = -1.0;
    double detection_buffer          = 0.0;
};

struct NamedSite
{
    std::string name;
    SiteSpec    spec;
};

struct DetectabilityFiles
{
    std::string summary_csv;
    std::string storage_csv;
    std::string step_change_csv;
    std::string landslide_csv;
    std::string island_csv;
};

struct DetectabilityCounts
{
    long n_storage = 0, n_step = 0, n_landslide = 0, n_island = 0;
    long n_inversion_failures = 0;
    long n_skipped_store_below_sea_level = 0;   // (site, drop, shielding) combinations
};

// Runs the sweep for every site under one production choice and writes the
// five CSVs (appending when append is true, so several production choices can
// share files). Returns the row counts.
DetectabilityCounts run_detectability_sweep(const std::vector<NamedSite>& sites,
                                            const ProductionChoice& choice,
                                            const CrnNcData& nc,
                                            const DetectabilitySettings& settings,
                                            const DetectabilityFiles& files,
                                            bool append);

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif  // LSDTT_COSMO_STORAGE_DETECTABILITY_CPU_HPP
