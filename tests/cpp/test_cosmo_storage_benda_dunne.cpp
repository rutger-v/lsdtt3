// test_cosmo_storage_benda_dunne.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// The Benda & Dunne (1997a) stochastic supply model (oregon_coast_range).
//
//   B1  Eq. 2: depth from cross-section area and back (1e-12); a hollow
//       filling from empty at 31 cm^2/yr reaches the printed depth at 2500 yr
//                                                          (exact_solution)
//   B2  Root reinforcement (eqs. 4-5): 1 at r = 0 and under mature forest;
//       the minimum of D + R lies between 4 and 8 years after fire and is
//       0.30 +- 0.01 (their stated minimum of 0.3)        (exact_solution)
//   B3  Eq. 1 and eqs. 7-10 against hand calculation for one hollow (1e-12);
//       saturated thickness continuous at x = x_s; FS falls as M rises; every
//       one of the 100 hollows is stable when dry under mature forest
//                                                (exact_solution, property)
//   B4  Table 1: the 100 slots give the transfer probabilities 0.30, 0.18,
//       0.12, 0.08, 0.08, 0.24 exactly                      (exact_solution)
//   B5  A 215 km^2 basin (15 x 15 grid less 10 corner cells), 1000 yr
//       spin-up then 8000 yr: channel stores = creep + landslide inputs -
//       scour delivered (1e-9); the point fire recurrence is 250 yr within
//       30 % (about 4 standard deviations for ~330 fires)          (property)
//   B6  Their results, printed beside ours (measurements, not asserted):
//       hollow failure intervals (500-4000, mean ~2500 yr), colluvium depth at
//       failure (0.4-2.2 m; field 0.6-1.6 and 0.4-2.0 m), share of failures
//       within 20 yr of fire (90 %), failures per 100 hollows per fire
//       episode (mean 15), annual failures per 100 hollows in cells with
//       landsliding (1-50, mean 6), first-order debris-flow intervals between
//       years with debris flows (100-1300,
//       mean 600 yr) and scour (300-3000 m^3), second-order intervals (200-1600,
//       mean 300 yr), mean debris-flow volume at first- and second-order
//       mouths (2200 and 6000 m^3)                            (differential)
//   B7  min_failure_depth_m (not in the papers): with 1.3 m on a 5 x 5 grid
//       over 3000 yr, every failure is at least 1.3 m deep and some occur;
//       with no limit, some failures are shallower (so the check
//       discriminates); the limit lengthens the mean failure interval
//                                                    (property, negative)
// argv[1] (optional): years after spin-up (default 8000).
// -----------------------------------------------------------------------------

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_cosmo_storage_benda_dunne_cpu.hpp"

using namespace lsdtt::cosmo_storage;

namespace
{

int g_checks = 0, g_failures = 0;

void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok) { ++g_failures; std::cerr << "FAIL: " << what << "\n"; }
}

double rel(double a, double b) { return std::fabs(a - b) / std::max(std::fabs(b), 1e-300); }

struct Stats
{
    std::vector<double> v;
    void add(double x) { v.push_back(x); }
    double mean() const { double s = 0; for (double x : v) s += x; return v.empty() ? NAN : s / v.size(); }
    double q(double f) const
    {
        if (v.empty()) return NAN;
        std::vector<double> w = v;
        std::sort(w.begin(), w.end());
        return w[static_cast<std::size_t>(f * (w.size() - 1))];
    }
    std::string str() const
    {
        std::ostringstream o;
        o << std::setprecision(4) << "n " << v.size() << ", mean " << mean() << ", 5-95 % " << q(0.05) << " - "
          << q(0.95) << ", min " << q(0.0) << ", max " << q(1.0);
        return o.str();
    }
};

}  // namespace

int main(int argc, char* argv[])
{
    const int years = argc > 1 ? std::stoi(argv[1]) : 8000;
    const int spin = 1000;
    BendaDunneSupplyParams p;
    p.cell_mask.assign(225, 1);
    for (int k : {0, 1, 13, 14, 15, 29, 195, 209, 210, 224}) p.cell_mask[k] = 0;
    p.seed = 11;
    BendaDunneSupply m(p);

    // ---- B1 ----
    double worst = 0.0;
    for (double z = 0.0; z <= 3.0; z += 0.01) worst = std::max(worst, std::fabs(m.depth_from_area(m.area_from_depth(z)) - z));
    const double z2500 = m.depth_from_area(2500.0 * p.hollow_fill_rate_m2_yr);
    const double wb = p.scar_bottom_width_m, cpsi = 1.0 / std::tan(p.scar_side_angle_deg * M_PI / 180.0);
    std::cout << "B1: depth after 2500 yr from empty " << z2500 << " m; round trip worst " << worst << "\n";
    check(worst < 1e-12 && rel(z2500 * (wb + z2500 * cpsi), 2500.0 * p.hollow_fill_rate_m2_yr) < 1e-12,
          "B1 eq. 2 and its inverse");

    // ---- B2 ----
    double rmin = 1.0, rat = -1.0;
    for (double r = 0.0; r <= 50.0; r += 0.01)
        if (m.root_fraction(r) < rmin) { rmin = m.root_fraction(r); rat = r; }
    std::cout << "B2: min(D + R) " << rmin << " at " << rat << " yr after fire\n";
    check(m.root_fraction(0.0) == 1.0 && m.root_fraction(1000.0) == 1.0, "B2 full strength at r = 0 and mature");
    check(rat >= 4.0 && rat <= 8.0 && std::fabs(rmin - 0.30) < 0.01, "B2 minimum 0.30 between 4 and 8 yr");

    // ---- B3 ----
    {
        BendaDunneSupply::HollowProps h;
        const double th = 40.0 * M_PI / 180.0;
        h.tan_theta = std::tan(th); h.sin_theta = std::sin(th); h.cos_theta = std::cos(th);
        h.tan_phi = std::tan(36.0 * M_PI / 180.0); h.cohesion_kpa = 0.5; h.gamma_d = 11.5; h.initial_depth_m = 1.0;
        const double z = 1.4, M = 0.6, root = 2.0;
        const double gw = 9.81, gm = 11.5 + 0.2 * gw, gs = 11.5 + 0.4 * gw, T = 2.0;
        const double want = (0.5 + root + ((M * gs + (1 - M) * gm - M * gw) * z * std::cos(th) * std::cos(th)
                                           + T * std::cos(th)) * std::tan(36.0 * M_PI / 180.0))
                            / ((M * gs + (1 - M) * gm) * z * std::sin(th) * std::cos(th) + T * std::sin(th));
        const double fs = m.factor_of_safety(h, z, M, root);
        // Eqs. 7-10 by hand: I = 5 mm/hr, T = 40 hr.
        const double K = 0.4, R = 150.0, x = 50.0, I = 0.005, Td = 40.0;
        const double xs = K * std::sin(th) * std::cos(th) * Td / 0.4;
        const double xe = std::min(x, xs);
        const double H = I * xe * (R - 0.5 * xe) / (K * std::sin(th) * (R - x));
        const double Mh = std::min(H / std::cos(th) / z, 1.0);
        const double Mm = m.saturated_ratio(h, z, I, Td);
        // continuity at x_s: duration making x_s = x exactly.
        const double Tx = x * 0.4 / (K * std::sin(th) * std::cos(th));
        const double a = m.saturated_ratio(h, 10.0, I, Tx * (1 - 1e-9)), b = m.saturated_ratio(h, 10.0, I, Tx * (1 + 1e-9));
        bool falls = true;
        for (double mm = 0.0; mm < 1.0; mm += 0.1) falls = falls && m.factor_of_safety(h, z, mm + 0.1, root) < m.factor_of_safety(h, z, mm, root);
        bool dry = true;
        for (int s = 0; s < 100; ++s)
        {
            const auto& hp = m.hollow(s);
            dry = dry && m.factor_of_safety(hp, hp.initial_depth_m, 0.0, m.root_cohesion_kpa(1.0e6, hp.initial_depth_m)) > 1.0;
        }
        std::cout << "B3: FS " << fs << " (hand " << want << "), M " << Mm << " (hand " << Mh << ")\n";
        check(rel(fs, want) < 1e-12 && rel(Mm, Mh) < 1e-12, "B3 eq. 1 and eqs. 7-10 = hand calculation");
        check(rel(a, b) < 1e-6 && falls && dry, "B3 continuous at x_s; FS falls with M; dry hollows stable");
    }

    // ---- B4 ----
    {
        std::map<HollowPathway, int> n;
        for (int s = 0; s < 100; ++s) ++n[m.pathway(s)];
        const bool ok = n[HollowPathway::landslide_to_first] == 30 && n[HollowPathway::landslide_to_second] == 18
                        && n[HollowPathway::landslide_to_third] == 12 && n[HollowPathway::debris_flow_first_to_second] == 8
                        && n[HollowPathway::debris_flow_first_to_third] == 8
                        && n[HollowPathway::debris_flow_first_second_to_third] == 24;
        check(ok, "B4 Table 1 transfer probabilities");
    }

    // ---- B5 / B6: the basin run ----
    const auto t0 = std::chrono::steady_clock::now();
    for (int y = 0; y < spin; ++y) m.step();
    m.clear_logs();
    std::vector<std::vector<int>> burned_years(m.n_cells());
    long burned = 0;
    std::vector<double> cell_failures_this_year(m.n_cells());
    Stats annual_rate;
    std::vector<int> last_fire(m.n_cells(), -100000);
    for (int y = 0; y < years; ++y)
    {
        const std::size_t nf = m.fires().size(), nfl = m.failures().size();
        m.step();
        for (int c = 0; c < m.n_cells(); ++c)
            if (m.forest_age(c) == 1.0) { ++burned; burned_years[c].push_back(m.year() - 1); }
        std::fill(cell_failures_this_year.begin(), cell_failures_this_year.end(), 0.0);
        for (std::size_t i = nfl; i < m.failures().size(); ++i) cell_failures_this_year[m.failures()[i].cell] += 1.0;
        for (double f : cell_failures_this_year)
            if (f > 0.0) annual_rate.add(f);
        (void)nf;
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const int N = m.n_cells();
    const double recurrence = static_cast<double>(N) * years / std::max(burned, 1L);
    const double bal = rel(m.total_channel_store_m3(),
                           m.total_creep_to_channels_m3() + m.total_landslide_to_channels_m3() - m.total_scoured_m3());
    std::cout << "B5: " << N << " cells, " << spin << " + " << years << " yr in " << secs << " s; ignition rate "
              << m.ignition_rate_per_yr() << " /yr, " << m.fires().size() << " fires; point fire recurrence "
              << recurrence << " yr; store balance " << bal << "\n";
    check(bal < 1e-9, "B5 channel stores = creep + landslides - scour");
    check(std::fabs(recurrence / p.fire_point_recurrence_yr - 1.0) < 0.3, "B5 point fire recurrence 250 yr");

    // ---- B6 ----
    std::map<std::pair<int, int>, int> last_fail;
    Stats interval, depth;
    long within20 = 0;
    for (const auto& f : m.failures())
    {
        const auto key = std::make_pair(f.cell, f.slot);
        const auto it = last_fail.find(key);
        if (it != last_fail.end()) interval.add(f.year - it->second);
        last_fail[key] = f.year;
        depth.add(f.depth_m);
        within20 += f.years_since_fire < 20.0;
    }
    // Failures per 100 hollows in the 20 yr after each fire in a cell (episodes wholly inside the run).
    Stats episode;
    std::vector<std::vector<int>> fail_years(N);
    for (const auto& f : m.failures()) fail_years[f.cell].push_back(f.year);   // already in year order
    for (int c = 0; c < N; ++c)
        for (int fy : burned_years[c])
        {
            if (fy + 20 > spin + years) continue;
            const auto lo = std::lower_bound(fail_years[c].begin(), fail_years[c].end(), fy);
            const auto hi = std::lower_bound(fail_years[c].begin(), fail_years[c].end(), fy + 20);
            episode.add(static_cast<double>(hi - lo));
        }
    std::map<std::pair<int, int>, int> last_df1, last_df2;
    Stats df1_int, df1_scour, df2_int, mouth1, mouth2;
    for (const auto& d : m.debris_flows())
    {
        // Intervals between years with debris flows (several in one year count once).
        const auto k1 = std::make_pair(d.cell, d.first_order);
        if (last_df1.count(k1) && d.year > last_df1[k1]) df1_int.add(d.year - last_df1[k1]);
        last_df1[k1] = d.year;
        if (d.second_order >= 0 && d.to_third)
        {
            const auto k2 = std::make_pair(d.cell, d.second_order);
            if (last_df2.count(k2) && d.year > last_df2[k2]) df2_int.add(d.year - last_df2[k2]);
            last_df2[k2] = d.year;
            mouth2.add(d.volume_m3);
        }
        else mouth1.add(d.volume_m3);
        df1_scour.add(d.scour_m3);
    }
    std::cout << std::setprecision(4)
              << "B6 (ours | Benda & Dunne 1997a):\n"
              << "  hollow failure interval yr: " << interval.str() << " | 500-4000, mean ~2500\n"
              << "  depth at failure m: " << depth.str() << " | 0.4-2.2 (field 0.6-1.6, 0.4-2.0)\n"
              << "  failures within 20 yr of fire: " << 100.0 * within20 / std::max<std::size_t>(m.failures().size(), 1)
              << " % of " << m.failures().size() << " | 90 %\n"
              << "  failures per 100 hollows per fire episode: " << episode.str() << " | mean 15, right-skewed\n"
              << "  annual failures per 100 hollows, cells with landsliding: " << annual_rate.str() << " | 1-50, mean 6\n"
              << "  first-order debris-flow interval yr: " << df1_int.str() << " | 100-1300, mean 600\n"
              << "  debris-flow scour m^3: " << df1_scour.str() << " | first-order 300-3000\n"
              << "  second-order debris-flow interval yr: " << df2_int.str() << " | 200-1600, mean 300\n"
              << "  volume at first-order mouths m^3: " << mouth1.str() << " | mean 2200\n"
              << "  volume at second-order mouths m^3: " << mouth2.str() << " | mean 6000\n";

    // ---- B7 ----
    {
        auto run = [](double dmin, double& shallowest, long& n) {
            BendaDunneSupplyParams q;
            q.grid_rows = q.grid_cols = 5;
            q.seed = 11;
            q.min_failure_depth_m = dmin;
            BendaDunneSupply s(q);
            shallowest = 1.0e9;
            n = 0;
            for (int y = 0; y < 3000; ++y)
            {
                s.clear_logs();
                s.step();
                for (const auto& f : s.failures()) { shallowest = std::min(shallowest, f.depth_m); ++n; }
            }
        };
        double z0 = 0.0, z1 = 0.0;
        long n0 = 0, n1 = 0;
        run(0.0, z0, n0);
        run(1.3, z1, n1);
        std::cout << "B7: no limit " << n0 << " failures, shallowest " << z0 << " m; limit 1.3 m " << n1
                  << " failures, shallowest " << z1 << " m\n";
        check(n1 > 0 && z1 >= 1.3 && z0 < 1.3 && n1 < n0, "B7 minimum failure depth");
        BendaDunneSupplyParams bad = p;
        bad.min_failure_depth_m = -1.0;
        bool threw = false;
        try { BendaDunneSupply s(bad); } catch (const std::invalid_argument&) { threw = true; }
        check(threw, "B7 negative minimum failure depth refused");
    }

    std::cout << g_checks << " checks, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}
