// lsdtt_cosmo_storage_grain_history_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// grain_history: the Be-10 / Al-26 history of single sand grains carried
// through a large river as a sequence of burial episodes, each at a random
// depth for a random duration. No network and no DEM: every grain is
// independent.
//
// Two modes.
//
// SEDRES MODE (faithful). Ben-Israel, M., Armon, M., ASTER Team and Matmon, A.
// (2022) Sediment residence times in large rivers quantified using a
// cosmogenic nuclides based transport model and implications for buffering of
// continental erosion signals. JGR Earth Surface 127, e2021JF006417,
// doi:10.1029/2021JF006417; code SedRes (BeAlResTime.m, Stone2000.m,
// BeAlResTime_father.m). For each grain:
//   * inherited Be-10 N0 ~ U(0, max_inherited_be10), Al-26 = 6.75 N0;
//   * episode i has depth h_i (uniform on [0, 2 h_bar], or exponential with
//     mean h_bar) and duration t_i (exponential with mean t_bar, rounded to
//     whole years as SedRes does, or uniform on [0, t_max]);
//   * N_i = N_{i-1} exp(-lambda t_i)
//           + [P_sp exp(-rho h_i / L_sp) + P_mu exp(-rho h_i / L_mu)] / lambda
//             x (1 - exp(-lambda t_i))                                   (exact
//     solution of dN/dt = P(h_i) - lambda N over the episode);
//   * the grain is followed until Be-10 passes the measured value plus its
//     uncertainty, the run time passes max_time_yr, or max_steps is reached;
//   * a "match" is an episode at which BOTH nuclides lie within their
//     measured uncertainty. A grain with matches is successful. Its residence
//     time is, by choice (SedResResidence): the FIRST matching time (default),
//     or the midpoint of the first and last (the paper's Section 2.3.2 text).
//   DEFAULTS REPRODUCE BEN-ISRAEL ET AL. (2022) TABLE 1, not the settings in
//   BeAlResTime_father.m and the text (Simon, 2026-12-09): with exponential
//   depths and the first matching time, the published success rates and
//   median residence times are reproduced (Po, Colorado, Amazon within about
//   10 %, Branco about 20 % longer); with father.m's uniform depths and the
//   midpoint, medians are 1.2-2x the published ones.
//   SedRes details kept as they are in BeAlResTime.m: the clock time of
//   episode i is the cumulative sum of t_1..t_i, but the first draw t_1 adds
//   time with no production or decay (the history starts at N0 with i = 2);
//   the initial state (time t_1, N0) is itself checked for a match.
//   Production: Stone (2000) scaling as SedRes's Stone2000.m does it
//   (standard-atmosphere pressure, latitude rounded to the nearest 10 deg and
//   the coefficient row picked from it, no interpolation), sea-level
//   high-latitude rates Be-10 4.96 (F_sp 0.978) and Al-26 30.26 (F_sp 0.974)
//   atoms/g/yr, L_sp 1600 and L_mu 15000 kg/m^2, rho 2200 kg/m^3, lambda
//   4.997e-7 (Be-10) and 9.79e-7 (Al-26) /yr.
//
// FORWARD MODE. A grain with given starting concentrations goes through n
// episodes and its transit time and concentrations are recorded. Durations
// may be the SedRes distributions or the Torres et al. (2017) tempered
// Pareto. TORRES-DURATION MODE IS A HYBRID (D16): Torres et al. give the
// storage durations and the number of storage events; depths come from
// SedRes because Torres et al. have none.
//   Torres, M. A., Limaye, A. B., Ganti, V., Lamb, M. P., West, A. J. and
//   Fischer, W. W. (2017) Model predictions of long-lived storage of organic
//   carbon in river deposits. Earth Surface Dynamics 5, 711-730,
//   doi:10.5194/esurf-5-711-2017:
//   * Eq. 14: p(x) = gamma x^(-alpha-1) exp(-x/beta) (alpha + x/beta), with
//     x = t / T_cut and gamma 1.2, alpha 0.8, beta 120 (their Fig. 3a fit).
//     Its survival function is S(x) = gamma x^(-alpha) exp(-x/beta).
//     INTERPRETATION (not stated by Torres et al.): S(x) > 1 for small x, so
//     the support starts at x_min where S(x_min) = 1; this makes p a
//     normalised density.
//   * Eq. 3: T_cut = c1 w / E_L,max, c1 = 13.6.
//   * Eq. 4: x_tran = Q_s / (E_L h); n_x = nearest integer of L / x_tran.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_GRAIN_HISTORY_CPU_HPP
#define LSDTT_COSMO_STORAGE_GRAIN_HISTORY_CPU_HPP

#include <array>
#include <cstdint>
#include <random>
#include <vector>

namespace lsdtt
{
namespace cosmo_storage
{

// Nuclides carried by a grain: [0] Be-10, [1] Al-26.
inline constexpr int kGrainNuclides = 2;

// Production at the surface of one nuclide, split by pathway, and its decay.
struct GrainNuclideProduction
{
    double P_sp = 0.0;     // atoms g^-1 yr^-1, spallation
    double P_mu = 0.0;     // atoms g^-1 yr^-1, muons
    double lambda = 0.0;   // yr^-1
};

struct GrainProduction
{
    std::array<GrainNuclideProduction, kGrainNuclides> nuclide{};
    double rho_kg_m3 = 2200.0;        // SedRes
    double att_sp_kg_m2 = 1600.0;     // SedRes gamma_sp
    double att_mu_kg_m2 = 15000.0;    // SedRes gamma_mu
};

// SedRes constants (BeAlResTime_father.m).
struct SedResConstants
{
    double P_slhl_be10 = 4.96, F_sp_be10 = 0.978;
    double P_slhl_al26 = 30.26, F_sp_al26 = 0.974;
    double lambda_be10 = 4.997e-7, lambda_al26 = 9.79e-7;
    double al26_be10_inherited_ratio = 6.75;
};

// Pressure (hPa) of the standard atmosphere at elevation elev_m, as Stone2000.m.
double sedres_pressure_hpa(double elev_m);
// Stone (2000) spallation and muon scaling factors, as Stone2000.m: the
// coefficient row is picked from latitude rounded to the nearest 10 degrees.
// Returns {S_sp, S_mu}.
std::array<double, 2> sedres_stone2000_scaling(double elev_m, double lat_deg);
// Production of all grain nuclides at a site with the SedRes constants.
GrainProduction sedres_production(double elev_m, double lat_deg, const SedResConstants& c = {});

// P(h) = P_sp exp(-rho h / L_sp) + P_mu exp(-rho h / L_mu), h in m.
double grain_production_at_depth(const GrainProduction& p, int nuclide, double depth_m);
// Exact solution of dN/dt = P - lambda N over dt years from N.
double grain_episode_update(double N, double P, double lambda, double dt_yr);

// ---- Torres et al. (2017) tempered Pareto, in x = t / T_cut ----------------
struct TemperedPareto
{
    double gamma = 1.2;
    double alpha = 0.8;
    double beta = 120.0;

    // Lower end of the support: S(x_min) = 1 (see the header note).
    double x_min() const;
    double survival(double x) const;   // 1 below x_min
    double pdf(double x) const;        // 0 below x_min
    // x with S(x) = s, s in (0, 1].
    double quantile_from_survival(double s) const;
    // E[x] and E[exp(-k x)] by quadrature over the survival function.
    double mean() const;
    double laplace(double k) const;
    void validate() const;
};
// Eq. 3: T_cut (yr) = c1 w / E_L,max.
double torres_t_cut_yr(double c1, double channel_width_m, double max_lateral_migration_m_yr);
// Eq. 4: x_tran (m) = Q_s / (E_L h).
double torres_x_tran_m(double sediment_flux_m3_yr, double mean_lateral_migration_m_yr,
                       double channel_depth_m);
// n_x: nearest integer of L / x_tran, at least 1.
int torres_n_events(double channel_length_m, double x_tran_m);

// ---- Episode draws -------------------------------------------------------------
enum class GrainDepthDistribution { uniform, exponential };
enum class GrainDurationDistribution { exponential, uniform, tempered_pareto };

struct GrainHistoryParams
{
    // Exponential: the setting that reproduces Ben-Israel et al. Table 1.
    GrainDepthDistribution depth_distribution = GrainDepthDistribution::exponential;
    double depth_m = 10.0;   // uniform: mean (draws on [0, 2 depth_m]); exponential: mean
    GrainDurationDistribution duration_distribution = GrainDurationDistribution::exponential;
    double duration_yr = 20.0;   // exponential: mean; uniform: maximum
    bool round_durations = true; // SedRes rounds exponential durations to whole years
    TemperedPareto tempered_pareto;
    double t_cut_yr = 350.0;     // tempered_pareto: t = x T_cut
    GrainProduction production;
    void validate() const;
};

// Draws episodes from one stream. Uniform deviates are built from the raw
// 64-bit output (top 53 bits), so draws do not depend on the standard
// library's distribution classes.
class GrainEpisodeSampler
{
public:
    GrainEpisodeSampler(const GrainHistoryParams& p, std::uint64_t seed);
    double uniform01();   // [0, 1)
    double depth_m();
    double duration_yr();
    const GrainHistoryParams& params() const { return p_; }
private:
    GrainHistoryParams p_;
    std::mt19937_64 rng_;
    double x_min_ = 0.0;   // tempered Pareto lower end, cached
};

// ---- SedRes mode ------------------------------------------------------------------
struct GrainObservation
{
    std::array<double, kGrainNuclides> conc{};   // atoms/g
    std::array<double, kGrainNuclides> unc{};    // atoms/g (1 sigma)
};

enum class SedResResidence { first_match, midpoint };

struct SedResMatchParams
{
    SedResResidence residence = SedResResidence::first_match;   // reproduces Table 1
    double max_inherited_be10 = 0.0;     // SedRes: min over samples of (Be - unc)
    double al26_be10_inherited_ratio = 6.75;
    long max_steps = 1000000;
    double max_time_yr = 1.0e6;
};

struct GrainMatch
{
    bool success = false;
    double t_first_yr = 0.0, t_last_yr = 0.0;
    double residence_yr = 0.0;            // t_first, or (t_first + t_last) / 2
    double inherited_be10 = 0.0;
    double first_duration_yr = 0.0;       // t_1: counted in the clock, no production
    long episodes = 0;                    // episodes computed (including the start)
};

GrainMatch sedres_match_grain(const GrainObservation& obs, const SedResMatchParams& mp,
                              GrainEpisodeSampler& s);

// ---- Forward mode -----------------------------------------------------------------
struct ForwardGrain
{
    double transit_yr = 0.0;
    std::array<double, kGrainNuclides> conc{};
};
// n_episodes burial episodes from start concentrations N0.
ForwardGrain forward_grain(const std::array<double, kGrainNuclides>& N0, int n_episodes,
                           GrainEpisodeSampler& s);

} // namespace cosmo_storage
} // namespace lsdtt

#endif
