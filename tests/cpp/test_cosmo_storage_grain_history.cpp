// test_cosmo_storage_grain_history.cpp
//
// grain_history (Phase 4): the equations, tested internally.
//   G1  episode update: exact solution of dN/dt = P - lambda N (semigroup,
//       saturation, decay only, lambda -> 0, RK4 reference)
//   G2  production with depth (two pathways)
//   G3  SedRes Stone (2000) scaling: sea-level high-latitude factors, and the
//       production rates of Ben-Israel et al. (2022) Table 1
//   G4  episode draws: exponential (rounded and not), uniform depth,
//       Torres tempered Pareto (support, density, quantile, sample survival,
//       sample mean)
//   G5  T-R8: transit time of n storage events; E[exp(-k T_n)] =
//       E[exp(-k t)]^n, mean of the sum
//   G6  SedRes match window against the closed form (depth 0)
//   G7  forward grain at depth 0 against the closed form
//   G8  Torres Eq. 3 / 4 helpers and parameter validation
//
// SPDX-License-Identifier: AGPL-3.0-or-later

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_cosmo_storage_grain_history_cpu.hpp"

using namespace lsdtt::cosmo_storage;

namespace
{
int g_fail = 0, g_checks = 0;

void check(const std::string& name, bool ok, const std::string& detail = "")
{
    ++g_checks;
    std::cout << (ok ? "PASS  " : "FAIL  ") << name;
    if (!detail.empty()) std::cout << "  [" << detail << "]";
    std::cout << "\n";
    if (!ok) ++g_fail;
}

std::string num(double x)
{
    std::ostringstream o;
    o << std::setprecision(6) << x;
    return o.str();
}

double rel(double a, double b) { return std::fabs(a - b) / std::max(std::fabs(b), 1e-300); }

template <class F>
bool throws(F f)
{
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}

// ---- G1 ------------------------------------------------------------------------
void g1()
{
    const double P = 3.7, lam = 4.997e-7;
    double worst = 0.0;
    for (double N0 : {0.0, 1.0e4, 2.0e6, 1.0e7})
        for (double t1 : {0.0, 1.0, 37.5, 1.0e4, 3.3e5})
            for (double t2 : {1.0, 250.0, 8.0e5})
            {
                const double a = grain_episode_update(grain_episode_update(N0, P, lam, t1), P, lam, t2);
                const double b = grain_episode_update(N0, P, lam, t1 + t2);
                worst = std::max(worst, rel(a, b));
            }
    check("G1a semigroup: two episodes at one rate = one episode of the summed time", worst < 1e-12,
          "worst rel " + num(worst));
    const double sat = grain_episode_update(123.0, P, lam, 1.0e9);
    check("G1b saturation P / lambda after 500 half-lives", rel(sat, P / lam) < 1e-12, "rel " + num(rel(sat, P / lam)));
    const double dec = grain_episode_update(5.0e5, 0.0, lam, 1.0e6);
    check("G1c decay only: N exp(-lambda t)", rel(dec, 5.0e5 * std::exp(-lam * 1.0e6)) < 1e-14);
    const double l0 = grain_episode_update(5.0e5, P, 0.0, 1.0e4);
    const double lsmall = grain_episode_update(5.0e5, P, 1.0e-15, 1.0e4);
    check("G1d lambda = 0 is N + P t and the limit of small lambda", l0 == 5.0e5 + P * 1.0e4 && rel(lsmall, l0) < 1e-9,
          "rel " + num(rel(lsmall, l0)));
    // RK4 reference for dN/dt = P - lambda N, lambda large enough to matter.
    const double L = 1.0e-4, T = 3.0e4;
    const int n = 300000;
    const double h = T / n;
    double N = 2.0e4;
    auto f = [&](double y) { return P - L * y; };
    for (int i = 0; i < n; ++i)
    {
        const double k1 = f(N), k2 = f(N + 0.5 * h * k1), k3 = f(N + 0.5 * h * k2), k4 = f(N + h * k3);
        N += h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4);
    }
    const double ex = grain_episode_update(2.0e4, P, L, T);
    check("G1e RK4 integration of dN/dt = P - lambda N agrees", rel(ex, N) < 1e-10, "rel " + num(rel(ex, N)));
}

// ---- G2 ------------------------------------------------------------------------
void g2()
{
    GrainProduction p;
    p.nuclide[0] = {3.0, 0.1, 5e-7};
    p.nuclide[1] = {20.0, 0.6, 1e-6};
    check("G2a surface production = P_sp + P_mu", grain_production_at_depth(p, 0, 0.0) == 3.1 &&
          grain_production_at_depth(p, 1, 0.0) == 20.6);
    const double h = p.att_sp_kg_m2 / p.rho_kg_m3;
    const double want = 3.0 * std::exp(-1.0) + 0.1 * std::exp(-p.att_sp_kg_m2 / p.att_mu_kg_m2);
    check("G2b one spallation e-folding depth: P_sp e^-1 + P_mu e^(-L_sp/L_mu)",
          rel(grain_production_at_depth(p, 0, h), want) < 1e-14);
    double prev = 1e300;
    bool mono = true;
    for (double z = 0.0; z < 100.0; z += 0.5)
    {
        const double v = grain_production_at_depth(p, 0, z);
        mono = mono && v < prev && v > 0.0;
        prev = v;
    }
    check("G2c production falls with depth and stays positive", mono);
}

// ---- G3 ------------------------------------------------------------------------
void g3()
{
    check("G3a standard pressure at sea level is 1013.25 hPa", rel(sedres_pressure_hpa(0.0), 1013.25) < 1e-15);
    check("G3b pressure falls with elevation", sedres_pressure_hpa(1000.0) < sedres_pressure_hpa(0.0) &&
          sedres_pressure_hpa(3000.0) < sedres_pressure_hpa(1000.0));
    const auto S = sedres_stone2000_scaling(0.0, 75.0);
    check("G3c sea level, high latitude: S_sp = 1 (Stone 2000 normalisation) and S_mu = 1",
          std::fabs(S[0] - 1.0) < 0.01 && S[1] == 1.0, "S_sp " + num(S[0]));
    check("G3d southern latitude uses |lat| (deviation from Stone2000.m)",
          sedres_stone2000_scaling(50.0, -45.0) == sedres_stone2000_scaling(50.0, 45.0));
    // Ben-Israel et al. (2022) Table 1: "averaged scaled production rate"
    // (Al-26, Be-10), atoms/g/yr, for the latitude and elevation of each river.
    struct Row { const char* river; double lat, elev, al, be; };
    const Row rows[] = {{"Amazon", 1, 5, 17.84, 2.92}, {"Branco", 1, 50, 18.47, 3.03},
                        {"Po", 45, 50, 32.32, 5.30}, {"Colorado", 33, 100, 27.29, 4.47}};
    double worst = 0.0;
    std::string detail;
    for (const Row& r : rows)
    {
        const GrainProduction p = sedres_production(r.elev, r.lat);
        const double be = p.nuclide[0].P_sp + p.nuclide[0].P_mu;
        const double al = p.nuclide[1].P_sp + p.nuclide[1].P_mu;
        // Table values have 2 decimals: allow one unit in the last place (Po
        // Al-26 is 32.3148 here against 32.32 printed).
        const double e = std::max(std::fabs(be - r.be) / 0.01, std::fabs(al - r.al) / 0.01);
        worst = std::max(worst, e);
        detail += std::string(r.river) + " Be " + num(be) + " Al " + num(al) + "; ";
    }
    check("G3e Table 1 production rates reproduced to one unit in their 2nd decimal", worst <= 1.0, detail);
}

// ---- G4 ------------------------------------------------------------------------
void g4()
{
    const int n = 400000;
    {
        GrainHistoryParams p;
        p.duration_distribution = GrainDurationDistribution::exponential;
        p.duration_yr = 20.0;
        p.round_durations = false;
        p.depth_distribution = GrainDepthDistribution::uniform;
        p.depth_m = 6.0;
        GrainEpisodeSampler s(p, 11);
        double st = 0.0, sd = 0.0, dmax = 0.0, dmin = 1e300;
        for (int i = 0; i < n; ++i)
        {
            st += s.duration_yr();
            const double d = s.depth_m();
            sd += d;
            dmax = std::max(dmax, d);
            dmin = std::min(dmin, d);
        }
        const double se = 20.0 / std::sqrt(n);
        check("G4a exponential duration: sample mean within 4 SE of 20 yr", std::fabs(st / n - 20.0) < 4 * se,
              "mean " + num(st / n));
        const double se_d = 12.0 / std::sqrt(12.0 * n);
        check("G4b uniform depth on [0, 12]: mean within 4 SE of 6 m, range inside [0, 12)",
              std::fabs(sd / n - 6.0) < 4 * se_d && dmin >= 0.0 && dmax < 12.0, "mean " + num(sd / n));
    }
    {
        GrainHistoryParams p;
        p.duration_yr = 20.0;   // rounded (SedRes)
        p.depth_distribution = GrainDepthDistribution::exponential;
        p.depth_m = 4.0;
        GrainEpisodeSampler s(p, 12);
        bool integer = true;
        double st = 0.0, sd = 0.0;
        for (int i = 0; i < n; ++i)
        {
            const double t = s.duration_yr();
            integer = integer && t == std::round(t);
            st += t;
            sd += s.depth_m();
        }
        // Rounding an exponential to whole years keeps its mean to O(1e-3) yr.
        check("G4c SedRes rounded durations are whole years with mean ~ 20 yr", integer &&
              std::fabs(st / n - 20.0) < 4 * 20.0 / std::sqrt(n) + 0.01, "mean " + num(st / n));
        check("G4d exponential depth: mean within 4 SE of 4 m", std::fabs(sd / n - 4.0) < 4 * 4.0 / std::sqrt(n),
              "mean " + num(sd / n));
    }
    // Tempered Pareto.
    const TemperedPareto tp;
    const double x0 = tp.x_min();
    check("G4e S(x_min) = 1 for gamma 1.2, alpha 0.8, beta 120",
          std::fabs(tp.gamma * std::pow(x0, -tp.alpha) * std::exp(-x0 / tp.beta) - 1.0) < 1e-13,
          "x_min " + num(x0));
    double worst_q = 0.0;
    for (double s : {1.0, 0.9, 0.5, 0.1, 1e-3, 1e-8, 1e-15})
        worst_q = std::max(worst_q, std::fabs(tp.survival(tp.quantile_from_survival(s)) - s) / s);
    check("G4f quantile inverts the survival function", worst_q < 1e-12, "worst rel " + num(worst_q));
    double worst_d = 0.0;
    for (double x : {x0 * 1.01, 2.0, 10.0, 100.0, 500.0})
    {
        const double h = x * 1e-6;
        const double num_pdf = -(tp.survival(x + h) - tp.survival(x - h)) / (2 * h);
        worst_d = std::max(worst_d, rel(tp.pdf(x), num_pdf));
    }
    check("G4g Eq. 14 density is -dS/dx", worst_d < 1e-7, "worst rel " + num(worst_d));
    // Normalisation: integral of the pdf = 1 - S(inf) = 1; by quadrature of
    // E[1] through laplace(0).
    check("G4h normalised: E[exp(-0 x)] = 1", std::fabs(tp.laplace(0.0) - 1.0) < 1e-14);
    {
        GrainHistoryParams p;
        p.duration_distribution = GrainDurationDistribution::tempered_pareto;
        p.t_cut_yr = 1.0;
        GrainEpisodeSampler s(p, 13);
        std::vector<double> x(n);
        double sum = 0.0, sum2 = 0.0;
        for (int i = 0; i < n; ++i)
        {
            x[i] = s.duration_yr();
            sum += x[i];
            sum2 += x[i] * x[i];
        }
        std::sort(x.begin(), x.end());
        double D = 0.0;
        for (int i = 0; i < n; ++i)
        {
            const double F = 1.0 - tp.survival(x[i]);
            D = std::max(D, std::max(std::fabs((i + 1.0) / n - F), std::fabs(static_cast<double>(i) / n - F)));
        }
        // Kolmogorov-Smirnov at the 0.1 % level: 1.95 / sqrt(n).
        check("G4i tempered Pareto draws follow S(x) (KS D below the 0.1 % critical value)",
              D < 1.95 / std::sqrt(n), "D " + num(D) + " crit " + num(1.95 / std::sqrt(n)));
        const double m = sum / n, se = std::sqrt((sum2 / n - m * m) / n);
        check("G4j sample mean within 4 SE of the quadrature mean", std::fabs(m - tp.mean()) < 4 * se,
              "sample " + num(m) + " quadrature " + num(tp.mean()));
    }
}

// ---- G5 (T-R8) -----------------------------------------------------------------------
void g5()
{
    GrainHistoryParams p;
    p.duration_distribution = GrainDurationDistribution::tempered_pareto;
    p.t_cut_yr = 350.0;   // Torres et al.'s meandering-model T_cut
    const double k_yr = std::log(2.0) / 5700.0;   // C-14 decay, as Torres et al.'s use
    const double k = k_yr * p.t_cut_yr;            // in x = t / T_cut
    const TemperedPareto& tp = p.tempered_pareto;
    const double L1 = tp.laplace(k), m1 = tp.mean() * p.t_cut_yr;
    for (int nx : {1, 5, 20})
    {
        GrainEpisodeSampler s(p, 100 + nx);
        const int n = 200000;
        double se = 0.0, se2 = 0.0, st = 0.0, st2 = 0.0;
        for (int i = 0; i < n; ++i)
        {
            double T = 0.0;
            for (int j = 0; j < nx; ++j) T += s.duration_yr();
            const double e = std::exp(-k_yr * T);
            se += e; se2 += e * e; st += T; st2 += T * T;
        }
        const double me = se / n, sde = std::sqrt((se2 / n - me * me) / n);
        const double mt = st / n, sdt = std::sqrt((st2 / n - mt * mt) / n);
        const double want = std::pow(L1, nx);
        check("G5 T-R8 n=" + std::to_string(nx) + ": E[exp(-lambda T_n)] = E[exp(-lambda t)]^n within 4 SE",
              std::fabs(me - want) < 4 * sde, "MC " + num(me) + " closed " + num(want));
        check("G5 T-R8 n=" + std::to_string(nx) + ": mean transit = n x mean duration within 4 SE",
              std::fabs(mt - nx * m1) < 4 * sdt, "MC " + num(mt) + " closed " + num(nx * m1));
    }
}

// ---- G6 ------------------------------------------------------------------------
void g6()
{
    // Depth 0 and continuous durations: the concentration after clock time t
    // is the closed form at production time t - t_1, whatever the episode
    // draws, so the matching window is known exactly.
    GrainHistoryParams p;
    p.depth_m = 0.0;
    p.duration_distribution = GrainDurationDistribution::uniform;
    p.duration_yr = 2.0;   // episodes on [0, 2) yr
    p.production = sedres_production(50.0, 45.0);   // Po
    const auto& pb = p.production.nuclide[0];
    const auto& pa = p.production.nuclide[1];
    const double Pb = pb.P_sp + pb.P_mu, Pa = pa.P_sp + pa.P_mu;
    SedResMatchParams mp;
    mp.residence = SedResResidence::midpoint;
    mp.max_inherited_be10 = 1.0e4;
    GrainObservation obs;
    obs.conc = {3.30e4, 20.2e4};
    obs.unc = {0.16e4, 2.1e4};
    auto Nb = [&](double N0, double t) { return grain_episode_update(N0, Pb, pb.lambda, t); };
    auto Na = [&](double N0, double t) { return grain_episode_update(6.75 * N0, Pa, pa.lambda, t); };
    GrainEpisodeSampler s(p, 21);
    int n_ok = 0, n_bad = 0, n_success = 0;
    double worst = 0.0;
    for (int g = 0; g < 2000; ++g)
    {
        const GrainMatch m = sedres_match_grain(obs, mp, s);
        // Closed-form window of production time tau where both nuclides match.
        // Both rise monotonically towards P / lambda here, so N(tau) = v at
        // tau = -ln((P/lambda - v) / (P/lambda - N0)) / lambda (0 if N0 >= v).
        auto tau_at = [](double N0, double P, double lam, double v) {
            const double s = P / lam;
            return N0 >= v ? 0.0 : -std::log((s - v) / (s - N0)) / lam;
        };
        const double N0b = m.inherited_be10, N0a = 6.75 * m.inherited_be10;
        double a = std::max(tau_at(N0b, Pb, pb.lambda, obs.conc[0] - obs.unc[0]),
                            tau_at(N0a, Pa, pa.lambda, obs.conc[1] - obs.unc[1]));
        double b = std::min(tau_at(N0b, Pb, pb.lambda, obs.conc[0] + obs.unc[0]),
                            tau_at(N0a, Pa, pa.lambda, obs.conc[1] + obs.unc[1]));
        if (b < a) a = b = -1.0;
        (void)Nb; (void)Na;
        if (!m.success)
        {
            // Only possible if the window is shorter than an episode.
            (a < 0 || b - a < 2.0) ? ++n_ok : ++n_bad;
            continue;
        }
        ++n_success;
        const double f = m.t_first_yr - m.first_duration_yr, l = m.t_last_yr - m.first_duration_yr;
        const double e = 1e-6;   // the inversion's rounding, yr
        const bool ok = f >= a - e && f <= a + 2.0 + e && l <= b + e && l >= b - 2.0 - e &&
                        m.residence_yr == 0.5 * (m.t_first_yr + m.t_last_yr);
        ok ? ++n_ok : ++n_bad;
        worst = std::max(worst, std::max(std::fabs(f - a), std::fabs(b - l)));
    }
    check("G6 SedRes match window: first / last matching times within one episode of the closed-form window",
          n_bad == 0, std::to_string(n_success) + " of 2000 successful, " + std::to_string(n_bad) +
                      " inconsistent, worst edge offset " + num(worst) + " yr");
    // Stop rules: Be-10 above value + uncertainty, or the time limit.
    SedResMatchParams lim = mp;
    lim.max_time_yr = 500.0;
    GrainEpisodeSampler s2(p, 22);
    bool within = true;
    for (int g = 0; g < 500; ++g)
    {
        const GrainMatch m = sedres_match_grain(obs, lim, s2);
        within = within && (!m.success || m.t_last_yr <= 500.0);
    }
    check("G6b no match is reported after max_time_yr", within);
    // Residence definitions on the same draws (same seed): first_match gives
    // t_first, midpoint gives (t_first + t_last) / 2.
    SedResMatchParams fm = mp, mid = mp;
    fm.residence = SedResResidence::first_match;
    GrainEpisodeSampler sa(p, 23), sb(p, 23);
    bool defs = true;
    for (int g = 0; g < 200; ++g)
    {
        const GrainMatch a = sedres_match_grain(obs, fm, sa), b = sedres_match_grain(obs, mid, sb);
        defs = defs && a.success == b.success && a.t_first_yr == b.t_first_yr && a.t_last_yr == b.t_last_yr &&
               (!a.success || (a.residence_yr == a.t_first_yr &&
                               b.residence_yr == 0.5 * (b.t_first_yr + b.t_last_yr)));
    }
    check("G6c residence: first_match = t_first, midpoint = (t_first + t_last) / 2, same draws", defs);
    check("G6d defaults reproduce Table 1: exponential depth, first match",
          GrainHistoryParams{}.depth_distribution == GrainDepthDistribution::exponential &&
          SedResMatchParams{}.residence == SedResResidence::first_match);
}

// ---- G7 ------------------------------------------------------------------------
void g7()
{
    GrainHistoryParams p;
    p.depth_m = 0.0;
    p.duration_distribution = GrainDurationDistribution::tempered_pareto;
    p.t_cut_yr = 350.0;
    p.production = sedres_production(100.0, 33.0);
    GrainEpisodeSampler s(p, 31);
    double worst = 0.0;
    const std::array<double, 2> N0{{1.0e5, 6.0e5}};
    for (int g = 0; g < 500; ++g)
    {
        const ForwardGrain f = forward_grain(N0, 7, s);
        for (int c = 0; c < 2; ++c)
        {
            const auto& q = p.production.nuclide[static_cast<std::size_t>(c)];
            worst = std::max(worst, rel(f.conc[static_cast<std::size_t>(c)],
                                        grain_episode_update(N0[static_cast<std::size_t>(c)], q.P_sp + q.P_mu,
                                                             q.lambda, f.transit_yr)));
        }
    }
    check("G7 forward grain at depth 0 = closed form over the summed transit time", worst < 1e-12,
          "worst rel " + num(worst));
    GrainEpisodeSampler s0(p, 32);
    const ForwardGrain z = forward_grain(N0, 0, s0);
    check("G7b zero episodes leaves the grain unchanged", z.conc == N0 && z.transit_yr == 0.0);
}

// ---- G8 ------------------------------------------------------------------------
void g8()
{
    check("G8a Eq. 3: T_cut = 13.6 w / E_L,max", torres_t_cut_yr(13.6, 100.0, 2.0) == 680.0);
    check("G8b Eq. 4: x_tran = Q_s / (E_L h)", torres_x_tran_m(1.0e7, 5.0, 20.0) == 1.0e5);
    check("G8c n_x = nearest integer of L / x_tran, at least 1",
          torres_n_events(1.0e6, 1.0e5) == 10 && torres_n_events(1.24e5, 1.0e5) == 1 &&
          torres_n_events(1.6e5, 1.0e5) == 2 && torres_n_events(1.0e4, 1.0e5) == 1);
    GrainHistoryParams bad;
    bad.depth_m = -1.0;
    check("G8d negative depth refused", throws([&] { GrainEpisodeSampler s(bad, 1); }));
    GrainHistoryParams bad2;
    bad2.duration_distribution = GrainDurationDistribution::tempered_pareto;
    bad2.tempered_pareto.alpha = 0.0;
    check("G8e alpha = 0 refused", throws([&] { GrainEpisodeSampler s(bad2, 1); }));
    check("G8f survival outside (0, 1] refused", throws([] { (void)TemperedPareto{}.quantile_from_survival(0.0); }));
    GrainHistoryParams ok;
    GrainEpisodeSampler s(ok, 1);
    SedResMatchParams mp;
    mp.max_steps = 1;
    check("G8g max_steps < 2 refused", throws([&] { (void)sedres_match_grain(GrainObservation{}, mp, s); }));
    check("G8h negative episode count refused", throws([&] { (void)forward_grain({{0.0, 0.0}}, -1, s); }));
}
} // namespace

int main()
{
    g1(); g2(); g3(); g4(); g5(); g6(); g7(); g8();
    std::cout << g_checks << " checks, " << g_fail << " failures\n";
    return g_fail == 0 ? 0 : 1;
}
