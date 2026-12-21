// lsdtt_cosmo_storage_grain_history_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header for the models and their sources.

#include "lsdtt_cosmo_storage_grain_history_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace lsdtt
{
namespace cosmo_storage
{

namespace
{

// ln S(x) - ln s for the tempered Pareto; decreasing in x.
double tp_log_excess(const TemperedPareto& tp, double x, double ln_s)
{
    return std::log(tp.gamma) - tp.alpha * std::log(x) - x / tp.beta - ln_s;
}

// x >= lo with ln S(x) = ln s, given an upper bound `hi` (S(hi) <= s). In
// u = ln x, f(u) = ln gamma - alpha u - e^u / beta - ln s is decreasing and
// concave, so Newton started right of the root stays right of it and
// converges monotonically.
double tp_solve(const TemperedPareto& tp, double ln_s, double lo, double hi)
{
    if (tp_log_excess(tp, lo, ln_s) <= 0.0) return lo;
    double u = std::log(hi);
    while (tp_log_excess(tp, std::exp(u), ln_s) > 0.0) u += 1.0;   // safety only
    for (int it = 0; it < 200; ++it)
    {
        const double x = std::exp(u);
        const double f = tp_log_excess(tp, x, ln_s);
        const double un = u + f / (tp.alpha + x / tp.beta);   // f / -f' <= 0
        if (!(un < u)) break;
        u = un;
    }
    return std::exp(u);
}

// Upper bounds on the root of S(x) = s: the untempered power law gives
// x <= (gamma / s)^(1/alpha); x^(-alpha) <= x_min^(-alpha) on the support
// gives x <= x_min - beta ln s.
double tp_quantile(const TemperedPareto& tp, double ln_s, double x_min)
{
    const double hi = std::min(std::exp((std::log(tp.gamma) - ln_s) / tp.alpha), x_min - tp.beta * ln_s);
    return tp_solve(tp, ln_s, x_min, std::max(hi, x_min));
}

// Integral of g(x) S(x) over [x_min, x_min + 60 beta] (S is below e^-60 of
// its scale beyond), by composite Simpson in u = ln x, where the integrand
// g(x) S(x) x is smooth.
template <class G>
double tp_integral(const TemperedPareto& tp, double x_min, G g)
{
    const int n = 20000;   // even
    const double u0 = std::log(x_min), u1 = std::log(x_min + 60.0 * tp.beta);
    const double h = (u1 - u0) / n;
    double sum = 0.0;
    for (int i = 0; i <= n; ++i)
    {
        const double x = std::exp(u0 + i * h);
        const double f = g(x) * tp.survival(x) * x;
        sum += f * ((i == 0 || i == n) ? 1.0 : (i % 2 ? 4.0 : 2.0));
    }
    return sum * h / 3.0;
}

} // namespace

// ---- Production -------------------------------------------------------------------

double sedres_pressure_hpa(double elev_m)
{
    const double Ps = 1013.25, Ts = 288.15, zeta = 0.0065, gMR = 0.0341;
    return Ps * std::exp((-gMR / zeta) * (std::log(Ts) - std::log(Ts - zeta * elev_m)));
}

std::array<double, 2> sedres_stone2000_scaling(double elev_m, double lat_deg)
{
    static const double a[7] = {31.8518, 34.3699, 40.3153, 42.0983, 56.7733, 69.0720, 71.8733};
    static const double b[7] = {250.3193, 258.4759, 308.9894, 512.6857, 649.1343, 832.4566, 863.1927};
    static const double c[7] = {-0.083393, -0.089807, -0.106248, -0.120551, -0.160859, -0.199252, -0.207069};
    static const double d[7] = {7.4260e-5, 7.9457e-5, 9.4508e-5, 1.1752e-4, 1.5463e-4, 1.9391e-4, 2.0127e-4};
    static const double e[7] = {-2.2397e-8, -2.3697e-8, -2.8234e-8, -3.8809e-8, -5.0330e-8, -6.3653e-8, -6.6043e-8};
    static const double M[7] = {0.587, 0.600, 0.678, 0.833, 0.933, 1.000, 1.000};
    // Stone2000.m: i = round(lat, -1) (MATLAB rounds halves away from zero),
    // then rows 0..6 for i < 10, < 20, ..., else. DEVIATION: |lat| is used, so
    // a southern latitude picks the row of the same distance from the equator
    // (Stone2000.m would put every southern latitude in the equatorial row).
    const double i = std::round(std::fabs(lat_deg) / 10.0) * 10.0;
    int n = 6;
    for (int k = 0; k < 6; ++k)
        if (i < 10.0 * (k + 1)) { n = k; break; }
    const double P = sedres_pressure_hpa(elev_m);
    const double S_sp = a[n] + b[n] * std::exp(-P / 150.0) + c[n] * P + d[n] * P * P + e[n] * P * P * P;
    const double S_mu = M[n] * std::exp((1013.25 - P) / 242.0);
    return {S_sp, S_mu};
}

GrainProduction sedres_production(double elev_m, double lat_deg, const SedResConstants& k)
{
    const auto S = sedres_stone2000_scaling(elev_m, lat_deg);
    GrainProduction p;
    p.nuclide[0] = {k.P_slhl_be10 * S[0] * k.F_sp_be10, k.P_slhl_be10 * S[1] * (1.0 - k.F_sp_be10), k.lambda_be10};
    p.nuclide[1] = {k.P_slhl_al26 * S[0] * k.F_sp_al26, k.P_slhl_al26 * S[1] * (1.0 - k.F_sp_al26), k.lambda_al26};
    return p;
}

double grain_production_at_depth(const GrainProduction& p, int nuclide, double depth_m)
{
    const GrainNuclideProduction& q = p.nuclide[static_cast<std::size_t>(nuclide)];
    const double z = p.rho_kg_m3 * depth_m;   // kg/m^2
    return q.P_sp * std::exp(-z / p.att_sp_kg_m2) + q.P_mu * std::exp(-z / p.att_mu_kg_m2);
}

double grain_episode_update(double N, double P, double lambda, double dt_yr)
{
    if (lambda <= 0.0) return N + P * dt_yr;
    // 1 - exp(-lambda t) through expm1, so small lambda t keeps its digits.
    return N * std::exp(-lambda * dt_yr) - (P / lambda) * std::expm1(-lambda * dt_yr);
}

// ---- Tempered Pareto --------------------------------------------------------------

void TemperedPareto::validate() const
{
    if (!(gamma > 0.0) || !(alpha > 0.0) || !(beta > 0.0))
        throw std::invalid_argument("tempered Pareto: gamma, alpha and beta must be > 0");
}

double TemperedPareto::x_min() const
{
    validate();
    // S(x) = 1: ln gamma - alpha ln x - x / beta = 0. Start the bracket well
    // below any root (S -> infinity as x -> 0).
    return tp_solve(*this, 0.0, 1.0e-300, std::pow(gamma, 1.0 / alpha));
}

double TemperedPareto::survival(double x) const
{
    const double S = gamma * std::pow(x, -alpha) * std::exp(-x / beta);
    return S > 1.0 ? 1.0 : S;
}

double TemperedPareto::pdf(double x) const
{
    if (gamma * std::pow(x, -alpha) * std::exp(-x / beta) > 1.0) return 0.0;
    return gamma * std::pow(x, -alpha - 1.0) * std::exp(-x / beta) * (alpha + x / beta);
}

double TemperedPareto::quantile_from_survival(double s) const
{
    if (!(s > 0.0) || s > 1.0) throw std::invalid_argument("tempered Pareto: survival must be in (0, 1]");
    return tp_quantile(*this, std::log(s), x_min());
}

double TemperedPareto::mean() const
{
    const double x0 = x_min();
    // E[X] = x_min + integral over [x_min, inf) of S.
    return x0 + tp_integral(*this, x0, [](double) { return 1.0; });
}

double TemperedPareto::laplace(double k) const
{
    const double x0 = x_min();
    // E[g(X)] = g(x_min) + integral of g'(x) S(x); g = exp(-k x).
    return std::exp(-k * x0) - k * tp_integral(*this, x0, [k](double x) { return std::exp(-k * x); });
}

double torres_t_cut_yr(double c1, double w, double e_lmax)
{
    if (!(c1 > 0.0) || !(w > 0.0) || !(e_lmax > 0.0))
        throw std::invalid_argument("torres_t_cut_yr: c1, channel width and lateral migration rate must be > 0");
    return c1 * w / e_lmax;
}

double torres_x_tran_m(double qs, double e_l, double h)
{
    if (!(qs > 0.0) || !(e_l > 0.0) || !(h > 0.0))
        throw std::invalid_argument("torres_x_tran_m: sediment flux, lateral migration rate and depth must be > 0");
    return qs / (e_l * h);
}

int torres_n_events(double L, double x_tran)
{
    if (!(L > 0.0) || !(x_tran > 0.0))
        throw std::invalid_argument("torres_n_events: channel length and x_tran must be > 0");
    // Torres et al. (2017) Sect. 2.3: nearest integer of L / x_tran. Rivers
    // shorter than x_tran get one event here (they treat those as a mixture of
    // unaged and once-aged sediment, not modelled).
    const double n = std::round(L / x_tran);
    return n < 1.0 ? 1 : static_cast<int>(n);
}

// ---- Draws --------------------------------------------------------------------------

void GrainHistoryParams::validate() const
{
    if (!(depth_m >= 0.0)) throw std::invalid_argument("grain_history: depth must be >= 0");
    if (duration_distribution != GrainDurationDistribution::tempered_pareto && !(duration_yr > 0.0))
        throw std::invalid_argument("grain_history: duration must be > 0");
    if (duration_distribution == GrainDurationDistribution::tempered_pareto)
    {
        tempered_pareto.validate();
        if (!(t_cut_yr > 0.0)) throw std::invalid_argument("grain_history: T_cut must be > 0");
    }
    for (const auto& q : production.nuclide)
        if (!(q.P_sp >= 0.0) || !(q.P_mu >= 0.0) || !(q.lambda >= 0.0))
            throw std::invalid_argument("grain_history: production and decay must be >= 0");
    if (!(production.rho_kg_m3 > 0.0) || !(production.att_sp_kg_m2 > 0.0) || !(production.att_mu_kg_m2 > 0.0))
        throw std::invalid_argument("grain_history: density and attenuation lengths must be > 0");
}

GrainEpisodeSampler::GrainEpisodeSampler(const GrainHistoryParams& p, std::uint64_t seed)
    : p_(p), rng_(seed)
{
    p_.validate();
    if (p_.duration_distribution == GrainDurationDistribution::tempered_pareto)
        x_min_ = p_.tempered_pareto.x_min();
}

double GrainEpisodeSampler::uniform01()
{
    return static_cast<double>(rng_() >> 11) * 0x1.0p-53;
}

double GrainEpisodeSampler::depth_m()
{
    const double u = uniform01();
    return p_.depth_distribution == GrainDepthDistribution::uniform ? u * 2.0 * p_.depth_m
                                                                    : -p_.depth_m * std::log1p(-u);
}

double GrainEpisodeSampler::duration_yr()
{
    const double u = uniform01();
    switch (p_.duration_distribution)
    {
    case GrainDurationDistribution::exponential:
    {
        const double t = -p_.duration_yr * std::log1p(-u);
        return p_.round_durations ? std::round(t) : t;
    }
    case GrainDurationDistribution::uniform:
        return u * p_.duration_yr;
    case GrainDurationDistribution::tempered_pareto:
    default:
        // Survival s = 1 - u in (0, 1].
        return tp_quantile(p_.tempered_pareto, std::log1p(-u), x_min_) * p_.t_cut_yr;
    }
}

// ---- SedRes match ----------------------------------------------------------------

GrainMatch sedres_match_grain(const GrainObservation& obs, const SedResMatchParams& mp,
                              GrainEpisodeSampler& s)
{
    if (!(mp.max_inherited_be10 >= 0.0) || mp.max_steps < 2 || !(mp.max_time_yr > 0.0))
        throw std::invalid_argument("sedres_match_grain: bad limits");
    const GrainProduction& prod = s.params().production;
    GrainMatch g;
    // BeAlResTime.m order: inherited Be-10, then the episodes.
    g.inherited_be10 = s.uniform01() * mp.max_inherited_be10;
    double nb = g.inherited_be10;
    double na = mp.al26_be10_inherited_ratio * g.inherited_be10;
    const double be_stop = obs.conc[0] + obs.unc[0];
    auto check = [&](double t) {
        if (std::fabs(nb - obs.conc[0]) <= obs.unc[0] && std::fabs(na - obs.conc[1]) <= obs.unc[1])
        {
            if (!g.success) g.t_first_yr = t;
            g.t_last_yr = t;
            g.success = true;
        }
    };
    // Episode 1: drawn, its time counted, no production (SedRes starts the
    // history at i = 2).
    (void)s.depth_m();
    double tsum = s.duration_yr();
    g.first_duration_yr = tsum;
    long i = 1;
    if (tsum > mp.max_time_yr) { g.episodes = 0; return g; }   // nothing computed in SedRes
    check(tsum);
    while (nb < be_stop && i + 1 < mp.max_steps)
    {
        const double h = s.depth_m();
        const double t = s.duration_yr();
        if (tsum + t > mp.max_time_yr) break;
        tsum += t;
        nb = grain_episode_update(nb, grain_production_at_depth(prod, 0, h), prod.nuclide[0].lambda, t);
        na = grain_episode_update(na, grain_production_at_depth(prod, 1, h), prod.nuclide[1].lambda, t);
        ++i;
        check(tsum);
    }
    g.episodes = i;
    if (g.success)
        g.residence_yr = mp.residence == SedResResidence::first_match ? g.t_first_yr
                                                                      : 0.5 * (g.t_first_yr + g.t_last_yr);
    return g;
}

ForwardGrain forward_grain(const std::array<double, kGrainNuclides>& N0, int n_episodes,
                           GrainEpisodeSampler& s)
{
    if (n_episodes < 0) throw std::invalid_argument("forward_grain: n_episodes must be >= 0");
    const GrainProduction& prod = s.params().production;
    ForwardGrain f;
    f.conc = N0;
    for (int k = 0; k < n_episodes; ++k)
    {
        const double h = s.depth_m();
        const double t = s.duration_yr();
        for (int c = 0; c < kGrainNuclides; ++c)
            f.conc[static_cast<std::size_t>(c)] = grain_episode_update(
                f.conc[static_cast<std::size_t>(c)], grain_production_at_depth(prod, c, h),
                prod.nuclide[static_cast<std::size_t>(c)].lambda, t);
        f.transit_yr += t;
    }
    return f;
}

} // namespace cosmo_storage
} // namespace lsdtt
