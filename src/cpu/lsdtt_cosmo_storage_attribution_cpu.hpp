// lsdtt_cosmo_storage_attribution_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Attribution for the sand-storage tracer: given an observed Be-10 / C-14
// signal at a sample point, how likely is it that a given process (sediment
// storage, a step change in erosion rate, landslide supply, ...) caused it?
//
// The answer is taken from ENSEMBLES OF DISTRIBUTED RUNS, one per process:
// each member is one realisation of a network model at the sample point. It
// is never taken from idealised random histories, whose answer is set by the
// ranges chosen for them.
//
// Each member is a point (a, b) in one of two views of the same numbers:
//   * apparent-rate view: a = eps_app,Be10 / eps_true - 1 (the Be-10
//     erosion-rate bias), b = eps_app,C14 / eps_app,Be10 - 1 (observable from
//     the pair alone);
//   * two-isotope view: a = N10 / N10_baseline - 1,
//     b = R / R_baseline - 1 with R = C14 / Be10. With the reference run as
//     the baseline this is the storage signal (full run minus reference run).
//
// Detection limit. Be-10 and C-14 take the same relative analytical
// uncertainty by default (sigma = 0.03, the routine Be-10 precision quoted by
// Lauer, J. W. and Willenbring, J. (2010) Steady state reach-scale theory for
// radioactive tracer concentration in a simple channel/floodplain system. JGR
// Earth Surface 115, F04018, doi:10.1029/2009JF001480). Both are user inputs.
// The detection limit is this analytical error plus a user buffer; changes
// smaller than it are undetectable. The ratio combines the two in quadrature. A
// user buffer is added to both, so
//     L_a = sigma_be10 + buffer,
//     L_b = sqrt(sigma_be10^2 + sigma_c14^2) + buffer.
// A member "can produce" an observation o when it lies inside the detection
// region around o:
//   pair reading:       ((a - o_a) / L_a)^2 + ((b - o_b) / L_b)^2 <= 1
//   Be-10-only reading: ((a - o_a) / L_a)^2 <= 1     (b is ignored)
//   ratio-only reading: ((b - o_b) / L_b)^2 <= 1     (a is ignored; "given a
//                                                     ratio difference")
// All three are evaluated in the same normalised-squared form, so with b
// equal for every member and the observation, the pair and Be-10-only readings
// are identical to the last bit. The boundary counts as inside.
//
// PLACEHOLDER (apparent-rate view). The same relative limits L_a and L_b are
// used for the rate axes. This rests on the approximation that a relative
// concentration error maps to about the same relative rate error near steady
// erosion (N ~ P / (eps / Lambda) when decay is slow); it is not exact for
// C-14, where decay is not negligible, nor far from steady state.
//
// Per process p: f_p(o) = (members that can produce o) / (finite members).
// Posterior P(p | o) = pi_p f_p / sum_q pi_q f_q with user priors pi_p
// (relative weights; default equal). The priors are inputs, not results, and
// are always reported next to the posterior. When sum_q pi_q f_q = 0 no
// process produces o: every posterior is NaN and the flag is set.
//
// Members with a non-finite a or b are excluded from every reading (so the
// member count is the same for all three readings) and counted.
//
// The detectable fraction of a process is the fraction of its finite members
// whose own signal lies OUTSIDE the detection region around the no-process
// point (0, 0), in the given reading.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_ATTRIBUTION_CPU_HPP
#define LSDTT_COSMO_STORAGE_ATTRIBUTION_CPU_HPP

#include <cstddef>
#include <string>
#include <vector>

namespace lsdtt
{
namespace cosmo_storage
{

// Relative analytical uncertainties and the user buffer (all >= 0, both
// limits > 0).
struct AttributionLimits
{
    double sigma_be10 = 0.03;
    double sigma_c14 = 0.03;
    double buffer = 0.0;

    // L_a = sigma_be10 + buffer.
    double be10_limit() const;
    // L_b = sqrt(sigma_be10^2 + sigma_c14^2) + buffer.
    double ratio_limit() const;
    // Throws std::invalid_argument on a negative or non-finite value, or a
    // zero limit.
    void validate() const;
};

// One process: its name, prior weight (>= 0) and members. a and b are the
// first and second axes of the chosen view and must have equal sizes.
struct ProcessEnsemble
{
    std::string name;
    double prior = 1.0;
    std::vector<double> a;
    std::vector<double> b;
};

enum class AttributionReading
{
    pair,         // ellipse in (a, b)
    be10_only,    // a alone
    ratio_only    // b alone
};

// "pair", "be10_only", "ratio_only".
const char* attribution_reading_name(AttributionReading reading);

// True when the member (a, b) lies inside the detection region around the
// observation (o_a, o_b), boundary included. Non-finite member -> false.
bool cosmo_storage_member_within(double a, double b, double o_a, double o_b, double L_a, double L_b,
                                 AttributionReading reading);

struct ProcessAttribution
{
    std::string name;
    double prior = 0.0;              // as given
    double prior_normalised = 0.0;   // prior / sum of priors
    std::size_t n_members = 0;       // finite members used
    std::size_t n_excluded = 0;      // members with a non-finite a or b
    std::size_t n_within = 0;        // members that can produce o
    double f = 0.0;                  // n_within / n_members
    double posterior = 0.0;          // NaN when no process produces o
};

struct AttributionResult
{
    double o_a = 0.0, o_b = 0.0;
    AttributionReading reading = AttributionReading::pair;
    double L_a = 0.0, L_b = 0.0;
    bool no_process_produces = false;   // sum_q pi_q f_q == 0
    std::vector<ProcessAttribution> processes;
};

// Attribution of the observation (o_a, o_b). The observation coordinates used
// by the reading must be finite (o_b is ignored by be10_only, o_a by
// ratio_only).
// Throws std::invalid_argument: no ensembles; an empty ensemble; a/b size
// mismatch; an ensemble with no finite member; a negative or non-finite
// prior; all priors zero; invalid limits; a non-finite used coordinate.
AttributionResult cosmo_storage_attribute(double o_a, double o_b, const std::vector<ProcessEnsemble>& ensembles,
                                          const AttributionLimits& limits, AttributionReading reading);

struct DetectableFraction
{
    std::size_t n_members = 0;      // finite members
    std::size_t n_excluded = 0;     // non-finite members
    std::size_t n_detectable = 0;   // outside the region around (0, 0)
    double fraction = 0.0;          // n_detectable / n_members
};

// Fraction of the ensemble's finite members whose signal is itself detectable.
// Throws std::invalid_argument on an empty ensemble, a/b size mismatch, no
// finite member, or invalid limits.
DetectableFraction cosmo_storage_detectable_fraction(const ProcessEnsemble& ensemble,
                                                     const AttributionLimits& limits,
                                                     AttributionReading reading);

// A regular grid of observations: o_a = a_min + i (a_max - a_min) / (n_a - 1),
// i = 0..n_a-1 (o_a = a_min when n_a = 1); likewise o_b.
struct AttributionGrid
{
    double a_min = -0.5, a_max = 0.5;
    int n_a = 101;
    double b_min = -0.5, b_max = 0.5;
    int n_b = 101;
};

struct AttributionGridRow
{
    int i_a = 0, i_b = 0;
    AttributionResult result;
};

// Attribution at every grid node, rows ordered with i_a varying fastest.
// Throws std::invalid_argument on n_a or n_b < 1, a non-finite bound, a
// maximum below its minimum, or anything cosmo_storage_attribute refuses.
std::vector<AttributionGridRow> cosmo_storage_attribute_grid(const AttributionGrid& grid,
                                                             const std::vector<ProcessEnsemble>& ensembles,
                                                             const AttributionLimits& limits,
                                                             AttributionReading reading);

} // namespace cosmo_storage
} // namespace lsdtt

#endif
