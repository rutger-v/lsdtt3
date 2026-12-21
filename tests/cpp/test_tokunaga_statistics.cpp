// test_tokunaga_statistics.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Tests for the Tokunaga statistics (src/cpu/lsdtt_strahler_tokunaga_analysis_cpu)
// and the Poisson log-linear regression (src/utils/lsdtt_regression).
//
// Definitions under test (Tokunaga 1978; Peckham 1995): a channel of order i
// ending on a channel of order j > i is a side tributary unless it ends at the
// receiver's upstream junction with i = j - 1 (a creator); T_ij = N_ij / N_j;
// mean_t = mean over j of T_{j-k,j} (zeros included); pooled_t = sum N / sum
// N_j; ols = least squares of log mean_t on k - 1; poisson = ML Poisson GLM on
// the (i, j) cells with log N_j as offset.
//
// Modes (argv[1]):
//   perfect_tree  hand-built perfect Tokunaga trees (a = 1, c = 2, order 5;
//                 a = 1, c = 3, order 4; a = 2, c = 2, order 4), with lower-order
//                 side tributaries entering at receivers' upstream junctions:
//                 side / creator flags, N_j from the recursion, every T_ij =
//                 a c^(k-1), mean_t = pooled_t, both fits recover a and c, and
//                 the counts under a consistent incomplete subtree; an
//                 incomplete donor of a complete receiver throws.
//   dem_network   real D8 networks (filled red-noise DEMs, oooo, with and
//                 without a nodata hole, 3 seeds): every flag and count against
//                 an independent recount in the driver (creator rule from
//                 junction ids; completeness by lsdtt_basin_cpu on each
//                 channel's last own pixel; T_ij, mean_t, pooled_t in long
//                 double; ols and Poisson fits re-derived in long double),
//                 rejection on and off; Strahler invariants (>= 2 creators per
//                 channel of order >= 2, offsets >= 1).
//   poisson_glm   compute_poisson_log_linear_regression: two x values (closed
//                 form b0 = log(Y0/E0), b1 = log(Y1/E1) - b0, var b1 = 1/Y0 +
//                 1/Y1); exact data recovered; zeros included; invalid cases
//                 (one x, all zero, all mass at the largest x); throws.
//   offsets       calculate_tokunaga_offset_statistics and fit_tokunaga_law on
//                 hand pair tables: mean_t vs pooled_t worked by hand; a zero
//                 cell lowers mean_t; a single offset gives no fit.
//
// Prints one line per failed check and "RESULT: PASS|FAIL".
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_basin_cpu.hpp"
#include "../../src/cpu/lsdtt_flowinfo_cpu.hpp"
#include "../../src/cpu/lsdtt_junction_network_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_flow_preprocessing_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_synthetic_surfaces_cpu.hpp"
#include "../../src/cpu/lsdtt_strahler_tokunaga_analysis_cpu.hpp"
#include "../../src/utils/lsdtt_regression.hpp"

using namespace lsdtt;

namespace
{

int g_failures = 0;
int g_checks   = 0;

void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok)
    {
        ++g_failures;
        std::cout << "FAIL: " << what << "\n";
    }
}

bool rel_near(double got, double want, double tol)
{
    return std::fabs(got - want) <= tol * std::max(1.0, std::fabs(want));
}

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(15) << v;
    return os.str();
}

template <typename F>
void expect_throw(F f, const std::string& fragment, const std::string& what)
{
    std::string msg;
    bool threw = false;
    try { f(); }
    catch (const std::exception& e) { threw = true; msg = e.what(); }
    const bool ok = threw && msg.find(fragment) != std::string::npos;
    if (!ok) std::cout << "  " << what << ": message was \"" << msg << "\"\n";
    check(ok, what + " throws containing \"" + fragment + "\"");
}

// =============================================================================
// Independent recount from channel fields (the definitions, written out).
// =============================================================================
struct recount
{
    std::map<int, long long> Nj;                      // counted receivers
    std::map<std::pair<int, int>, long long> Nij;     // (i, j) side tributaries
    long long creators = 0;
    int omega = 0;
};

recount recount_network(const lsdtt_strahler_channel_network& net, bool reject)
{
    recount rc;
    auto counts = [&](const lsdtt_strahler_channel& c) { return !reject || c.basin_complete; };
    for (const auto& c : net.channels)
    {
        rc.omega = std::max(rc.omega, static_cast<int>(c.strahler_order));
        if (counts(c)) ++rc.Nj[c.strahler_order];
    }
    for (const auto& c : net.channels)
    {
        if (c.flows_to_outlet) continue;
        const int rid = net.channel_id_of_upstream_junction[static_cast<std::size_t>(c.downstream_junction)];
        const auto& r = net.channels[static_cast<std::size_t>(rid)];
        if (!counts(r)) continue;
        const bool creator = (c.downstream_junction == r.upstream_junction) &&
                             (r.strahler_order - c.strahler_order == 1);
        if (creator) ++rc.creators;
        else ++rc.Nij[{c.strahler_order, r.strahler_order}];
    }
    return rc;
}

// Compare analyse_tokunaga_self_similarity against the recount, incl. fits.
void compare_with_recount(const lsdtt_strahler_channel_network& net, bool reject,
                          const std::string& l)
{
    lsdtt_tokunaga_options o;
    o.reject_incomplete_channels = reject;
    const lsdtt_tokunaga_self_similarity_test t = analyse_tokunaga_self_similarity(net, o);
    const recount rc = recount_network(net, reject);

    bool orders_ok = static_cast<int>(t.order_counts.size()) == rc.omega;
    for (const auto& oc : t.order_counts)
    {
        const auto it = rc.Nj.find(oc.order);
        orders_ok = orders_ok && oc.n_used == (it == rc.Nj.end() ? 0 : it->second);
    }
    check(orders_ok, l + ": N_j per order = recount");
    check(t.n_creator_channels == rc.creators, l + ": creators = recount (" +
                                                   std::to_string(rc.creators) + ")");

    // Pair cells: every (i, j), i < j, N_j > 0, zeros included.
    std::size_t n_cells = 0;
    bool cells_ok = true;
    std::map<int, long double> sum_t, sum_n, sum_N;
    std::map<int, int> n_j;
    std::size_t idx = 0;
    for (int j = 2; j <= rc.omega; ++j)
    {
        const auto itN = rc.Nj.find(j);
        if (itN == rc.Nj.end() || itN->second == 0) continue;
        for (int i = 1; i < j; ++i)
        {
            const auto itn = rc.Nij.find({i, j});
            const long long nij = itn == rc.Nij.end() ? 0 : itn->second;
            ++n_cells;
            if (idx < t.pair_counts.size())
            {
                const auto& p = t.pair_counts[idx];
                cells_ok = cells_ok && p.donor_order == i && p.receiver_order == j &&
                           p.n_side_tributaries == nij && p.n_receiving_channels == itN->second &&
                           p.t_ij == static_cast<double>(nij) / static_cast<double>(itN->second);
            }
            ++idx;
            const int k = j - i;
            sum_t[k] += static_cast<long double>(nij) / static_cast<long double>(itN->second);
            sum_n[k] += nij;
            sum_N[k] += itN->second;
            ++n_j[k];
        }
    }
    check(cells_ok && t.pair_counts.size() == n_cells,
          l + ": pair cells (incl. zeros) = recount (" + std::to_string(n_cells) + " cells)");

    bool off_ok = t.offset_stats.size() == sum_t.size();
    std::vector<long double> xs, ys;
    for (const auto& st : t.offset_stats)
    {
        const int k = st.offset;
        const double mt = static_cast<double>(sum_t[k] / n_j[k]);
        const double pt = static_cast<double>(sum_n[k] / sum_N[k]);
        off_ok = off_ok && st.n_receiver_orders == n_j[k] && rel_near(st.mean_t, mt, 1e-14) &&
                 rel_near(st.pooled_t, pt, 1e-14);
        if (mt > 0.0)
        {
            xs.push_back(k - 1);
            ys.push_back(std::log(sum_t[k] / n_j[k]));
        }
    }
    check(off_ok, l + ": mean_t and pooled_t = recount (long double)");

    // OLS in long double.
    if (xs.size() >= 2)
    {
        long double mx = 0, my = 0;
        for (std::size_t i = 0; i < xs.size(); ++i) { mx += xs[i]; my += ys[i]; }
        mx /= xs.size();
        my /= xs.size();
        long double sxx = 0, sxy = 0;
        for (std::size_t i = 0; i < xs.size(); ++i)
        {
            sxx += (xs[i] - mx) * (xs[i] - mx);
            sxy += (xs[i] - mx) * (ys[i] - my);
        }
        const double b = static_cast<double>(sxy / sxx);
        const double a = static_cast<double>(my - (sxy / sxx) * mx);
        check(t.fit.valid && rel_near(t.fit.exponent, b, 1e-12) && rel_near(t.fit.intercept, a, 1e-12),
              l + ": ols log c = " + num(t.fit.exponent) + " vs recount " + num(b));
    }
    else
    {
        check(!t.fit.valid, l + ": ols invalid with < 2 positive offsets");
    }

    // Poisson GLM by Newton in long double on the recount cells.
    std::vector<long double> px, py, pe;
    for (int j = 2; j <= rc.omega; ++j)
    {
        const auto itN = rc.Nj.find(j);
        if (itN == rc.Nj.end() || itN->second == 0) continue;
        for (int i = 1; i < j; ++i)
        {
            const auto itn = rc.Nij.find({i, j});
            px.push_back(j - i - 1);
            py.push_back(itn == rc.Nij.end() ? 0 : itn->second);
            pe.push_back(itN->second);
        }
    }
    long double sy = 0, se = 0;
    for (std::size_t i = 0; i < px.size(); ++i) { sy += py[i]; se += pe[i]; }
    if (sy > 0 && sum_t.size() >= 2)
    {
        long double b0 = std::log(sy / se), b1 = 0, S0 = 0, S1 = 0, S2 = 0;
        for (int it = 0; it < 500; ++it)
        {
            S0 = S1 = S2 = 0;
            long double G0 = 0, G1 = 0;
            for (std::size_t i = 0; i < px.size(); ++i)
            {
                const long double mu = pe[i] * std::exp(b0 + b1 * px[i]);
                S0 += mu; S1 += mu * px[i]; S2 += mu * px[i] * px[i];
                G0 += py[i] - mu; G1 += (py[i] - mu) * px[i];
            }
            const long double D = S0 * S2 - S1 * S1;
            const long double d0 = (S2 * G0 - S1 * G1) / D, d1 = (S0 * G1 - S1 * G0) / D;
            b0 += d0;
            b1 += d1;
            if (std::fabs(d0) + std::fabs(d1) < 1e-16L) break;
        }
        const double se_b1 = static_cast<double>(std::sqrt(S0 / (S0 * S2 - S1 * S1)));
        check(t.fit_poisson.valid && rel_near(t.fit_poisson.exponent, static_cast<double>(b1), 1e-9) &&
                  rel_near(t.fit_poisson.intercept, static_cast<double>(b0), 1e-9) &&
                  rel_near(t.fit_poisson.exponent_se, se_b1, 1e-6),
              l + ": poisson log c = " + num(t.fit_poisson.exponent) + " (se " +
                  num(t.fit_poisson.exponent_se) + ") vs recount " + num(static_cast<double>(b1)) +
                  " (se " + num(se_b1) + ")");
        check(t.fit_poisson.n_pairs_used == px.size(), l + ": poisson uses every cell");
    }
}

// =============================================================================
// perfect_tree
// =============================================================================
// A channel network built directly as structs. Each channel gets a head
// junction; each side tributary gets its own junction on the receiver, except
// that in every channel of order >= 3 the first side tributary of offset 2
// enters at the receiver's head junction (a lower order at the head is a side
// tributary).
struct tree_builder
{
    lsdtt_strahler_channel_network net;
    std::vector<int> T;   // T[k], k = 1..omega-1
    int next_junction = 0;

    int new_junction(int owner)
    {
        net.channel_id_of_upstream_junction.push_back(owner);
        return next_junction++;
    }

    // Builds an order-j channel draining to junction `down` (or the outlet if
    // down < 0); returns its id.
    int make(int j, int down)
    {
        const int id = static_cast<int>(net.channels.size());
        net.channels.emplace_back();
        {
            auto& c = net.channels.back();
            c.channel_id = id;
            c.strahler_order = j;
            c.downstream_junction = down < 0 ? 1000000 : down;
            c.flows_to_outlet = down < 0;
            c.flats = {0, 1};
        }
        const int head = new_junction(id);
        net.channels[static_cast<std::size_t>(id)].upstream_junction = head;
        if (j >= 2)
        {
            make(j - 1, head);
            make(j - 1, head);
        }
        bool head_used = false;
        for (int k = 1; k < j; ++k)
            for (int n = 0; n < T[static_cast<std::size_t>(k)]; ++n)
            {
                int at;
                if (k == 2 && !head_used) { at = head; head_used = true; }
                else at = new_junction(id);
                make(j - k, at);
            }
        return id;
    }
};

void run_perfect_tree()
{
    struct tc { double a, c; int omega; };
    for (const tc& t : {tc{1, 2, 5}, tc{1, 3, 4}, tc{2, 2, 4}})
    {
        const std::string l = "a " + num(t.a) + " c " + num(t.c) + " order " + std::to_string(t.omega);
        tree_builder b;
        b.T.assign(static_cast<std::size_t>(t.omega), 0);
        for (int k = 1; k < t.omega; ++k)
            b.T[static_cast<std::size_t>(k)] = static_cast<int>(std::lround(t.a * std::pow(t.c, k - 1)));
        b.make(t.omega, -1);
        assign_tokunaga_receiver_channels(b.net);

        // N_j from the recursion N_omega = 1, N_j = 2 N_{j+1} + sum_k T_k N_{j+k}.
        std::vector<long long> N(static_cast<std::size_t>(t.omega + 2), 0);
        N[static_cast<std::size_t>(t.omega)] = 1;
        for (int j = t.omega - 1; j >= 1; --j)
        {
            long long v = 2 * N[static_cast<std::size_t>(j + 1)];
            for (int k = 1; j + k <= t.omega; ++k)
                v += b.T[static_cast<std::size_t>(k)] * N[static_cast<std::size_t>(j + k)];
            N[static_cast<std::size_t>(j)] = v;
        }
        long long creators = 0;
        for (int j = 2; j <= t.omega; ++j) creators += 2 * N[static_cast<std::size_t>(j)];

        long long n_side = 0, n_cre = 0, n_head_side = 0;
        for (const auto& c : b.net.channels)
        {
            if (c.receiver_channel_id < 0) continue;
            const auto& r = b.net.channels[static_cast<std::size_t>(c.receiver_channel_id)];
            if (c.side_tributary) ++n_side; else ++n_cre;
            if (c.side_tributary && c.downstream_junction == r.upstream_junction) ++n_head_side;
        }
        check(n_cre == creators, l + ": creators = 2 sum_{j>=2} N_j = " + std::to_string(creators));
        check(n_head_side == [&] { long long s = 0; for (int j = 3; j <= t.omega; ++j) s += N[static_cast<std::size_t>(j)]; return s; }(),
              l + ": offset-2 tributaries entering at a head junction are side tributaries");

        const lsdtt_tokunaga_self_similarity_test r =
            analyse_tokunaga_self_similarity(b.net, lsdtt_tokunaga_options{});
        bool nj_ok = true;
        for (const auto& oc : r.order_counts)
            nj_ok = nj_ok && oc.n_used == N[static_cast<std::size_t>(oc.order)] && oc.n_incomplete == 0;
        check(nj_ok, l + ": N_j = the recursion");
        bool tij_ok = true;
        for (const auto& p : r.pair_counts)
            tij_ok = tij_ok && p.t_ij == static_cast<double>(b.T[static_cast<std::size_t>(p.receiver_order - p.donor_order)]);
        check(tij_ok && !r.pair_counts.empty(), l + ": every T_ij = a c^(k-1) exactly");
        bool tk_ok = true;
        for (const auto& st : r.offset_stats)
            tk_ok = tk_ok && st.mean_t == static_cast<double>(b.T[static_cast<std::size_t>(st.offset)]) &&
                    st.pooled_t == st.mean_t;
        check(tk_ok, l + ": mean_t = pooled_t = T_k");
        check(r.fit.valid && rel_near(r.fit.a, t.a, 1e-12) && rel_near(r.fit.c, t.c, 1e-12) &&
                  rel_near(r.fit.r_squared, 1.0, 1e-12),
              l + ": ols a = " + num(r.fit.a) + ", c = " + num(r.fit.c));
        check(r.fit_poisson.valid && rel_near(r.fit_poisson.a, t.a, 1e-9) &&
                  rel_near(r.fit_poisson.c, t.c, 1e-9) && r.fit_poisson.exponent_se > 0.0,
              l + ": poisson a = " + num(r.fit_poisson.a) + ", c = " + num(r.fit_poisson.c));
        compare_with_recount(b.net, true, l + " (recount)");

        // Incomplete subtree: a random order-(omega-1) channel and every channel
        // in its subtree incomplete, plus its receivers down to the root (as a
        // truncated basin would make them).
        std::mt19937 rng(5);
        std::vector<int> cand;
        for (const auto& c : b.net.channels)
            if (c.strahler_order == t.omega - 1) cand.push_back(c.channel_id);
        const int pick = cand[rng() % cand.size()];
        std::function<void(int)> mark_down = [&](int id) {
            auto& c = b.net.channels[static_cast<std::size_t>(id)];
            c.basin_complete = false;
            if (c.receiver_channel_id >= 0) mark_down(c.receiver_channel_id);
        };
        mark_down(pick);
        // Its whole subtree: channels whose receiver chain reaches `pick`.
        for (auto& c : b.net.channels)
        {
            int x = c.channel_id;
            while (x >= 0 && x != pick) x = b.net.channels[static_cast<std::size_t>(x)].receiver_channel_id;
            if (x == pick) c.basin_complete = false;
        }
        compare_with_recount(b.net, true, l + " incomplete subtree, rejected");
        compare_with_recount(b.net, false, l + " incomplete subtree, kept");

        // Inconsistent flags (incomplete donor of a complete receiver) throw.
        for (auto& c : b.net.channels) c.basin_complete = true;
        for (auto& c : b.net.channels)
            if (c.strahler_order == 1 && c.side_tributary) { c.basin_complete = false; break; }
        expect_throw([&] { (void)analyse_tokunaga_self_similarity(b.net, lsdtt_tokunaga_options{}); },
                     "an incomplete channel drains into a complete one", l + ": inconsistent flags");
    }
}

// =============================================================================
// dem_network
// =============================================================================
void run_dem_network()
{
    for (const unsigned seed : {3u, 11u, 29u})
        for (const bool hole : {false, true})
        {
            const std::string l = "seed " + std::to_string(seed) + (hole ? " with nodata hole" : "");
            const int nr = 150, nc = 170;
            lsdtt_raster_cpu noise = generate_red_noise_surface(nr, nc, 10.0, seed, 0.0, 3.0, 6, 1);
            std::vector<float> d = noise.get_data();
            std::vector<std::uint8_t> mk(noise.get_mask());
            for (int r = 0; r < nr; ++r)
                for (int c = 0; c < nc; ++c)
                    d[static_cast<std::size_t>(r) * nc + c] += static_cast<float>(0.4 * std::min(r, nr - 1 - r));
            if (hole)
                for (int r = 60; r < 72; ++r)
                    for (int c = 80; c < 95; ++c) mk[static_cast<std::size_t>(r) * nc + c] = 0;
            lsdtt_raster_meta m = noise.get_meta();
            m.set_default_synthetic_georeference();
            const lsdtt_raster_cpu dem = fill_pits(lsdtt_raster_cpu(std::move(d), std::move(mk), m), 1e-4f, "oooo", 1);
            lsdtt_flowinfo_options fo;
            fo.n_threads = 1;
            const lsdtt_flowinfo flow(dem.get_data_array(), dem.get_mask_array(), dem.get_meta(), fo);
            const lsdtt_junction_network_cpu jn(flow, flow.get_sources_index_threshold(20));
            lsdtt_strahler_channel_network net = build_strahler_channel_network(flow, jn, dem);
            assign_tokunaga_receiver_channels(net);
            flag_strahler_channel_basin_completeness(net, flow);

            // Completeness by brute force on each channel's last own pixel.
            std::size_t n_inc = 0;
            bool comp_ok = true, inv_ok = true;
            for (const auto& c : net.channels)
            {
                const std::int64_t last = c.flats[c.flats.size() - 2];
                const bool bf = lsdtt_basin_cpu(last, flow).check_basin_completeness();
                comp_ok = comp_ok && (bf == c.basin_complete);
                if (!c.basin_complete) ++n_inc;
                if (c.receiver_channel_id >= 0)
                {
                    const auto& r = net.channels[static_cast<std::size_t>(c.receiver_channel_id)];
                    inv_ok = inv_ok && c.tokunaga_offset >= 1 &&
                             (!r.basin_complete || c.basin_complete);
                }
            }
            check(comp_ok, l + ": basin_complete = lsdtt_basin_cpu completeness of the last own pixel");
            check(inv_ok, l + ": offsets >= 1; a complete receiver has complete donors");
            check(n_inc > 0 && n_inc < net.channels.size(), l + ": some channels complete, some not (" +
                                                               std::to_string(n_inc) + " of " +
                                                               std::to_string(net.channels.size()) + " incomplete)");

            // Every channel of order >= 2 has >= 2 creators, and they are exactly
            // the order j - 1 donor junctions at its head.
            std::map<int, int> creators_at;
            for (const auto& c : net.channels)
                if (c.receiver_channel_id >= 0 && !c.side_tributary) ++creators_at[c.receiver_channel_id];
            bool cre_ok = true;
            for (const auto& c : net.channels)
            {
                if (c.strahler_order < 2) continue;
                int donors_jm1 = 0;
                const lsdtt_junction_index_slice ds = jn.donor_junctions(c.upstream_junction);
                for (const std::int32_t* it = ds.begin(); it != ds.end(); ++it)
                    if (jn.stream_order_of_junction(*it) == c.strahler_order - 1) ++donors_jm1;
                cre_ok = cre_ok && donors_jm1 >= 2 && creators_at[c.channel_id] == donors_jm1;
            }
            check(cre_ok, l + ": creators = the order j - 1 donor junctions at each head (>= 2)");

            compare_with_recount(net, true, l + ", rejected");
            compare_with_recount(net, false, l + ", kept");
        }
}

// =============================================================================
// poisson_glm
// =============================================================================
void run_poisson_glm()
{
    {
        // Two x values: the MLE fits each group's total exactly.
        const std::vector<double> x{0, 0, 1, 1, 1}, y{3, 4, 10, 0, 6}, E{2, 5, 1, 3, 4};
        std::vector<double> off;
        for (double e : E) off.push_back(std::log(e));
        const lsdtt_poisson_regression_result r = compute_poisson_log_linear_regression(x, y, off);
        const double Y0 = 7, E0 = 7, Y1 = 16, E1 = 8;
        const double b0 = std::log(Y0 / E0), b1 = std::log(Y1 / E1) - b0;
        check(r.valid && rel_near(r.intercept, b0, 1e-12) && rel_near(r.slope, b1, 1e-12),
              "two groups: b0 = log(Y0/E0), b1 = log(Y1/E1) - b0 (got " + num(r.intercept) + ", " +
                  num(r.slope) + ")");
        check(rel_near(r.slope_se, std::sqrt(1.0 / Y0 + 1.0 / Y1), 1e-10) &&
                  rel_near(r.intercept_se, std::sqrt(1.0 / Y0), 1e-10),
              "two groups: var b1 = 1/Y0 + 1/Y1, var b0 = 1/Y0");
    }
    {
        // Data exactly on the model: recovered, deviance 0.
        std::vector<double> x, y, off;
        for (int k = 0; k < 5; ++k)
            for (double e : {1.0, 4.0, 9.0})
            {
                x.push_back(k);
                y.push_back(e * 0.7 * std::pow(2.5, k));
                off.push_back(std::log(e));
            }
        const lsdtt_poisson_regression_result r = compute_poisson_log_linear_regression(x, y, off);
        check(r.valid && rel_near(std::exp(r.intercept), 0.7, 1e-10) &&
                  rel_near(std::exp(r.slope), 2.5, 1e-10) && std::fabs(r.deviance) < 1e-8,
              "exact data: a 0.7, c 2.5 recovered, deviance 0 (got " + num(std::exp(r.slope)) + ")");
        // Without the offset the same counts are fitted with exposure 1:
        // log mu = b0 + b1 x has no exposure term, so the slope still recovers
        // log 2.5 (each exposure group is a constant multiple of the same
        // geometric series) and b0 absorbs the mean exposure.
        const lsdtt_poisson_regression_result r0 = compute_poisson_log_linear_regression(x, y);
        check(r0.valid && rel_near(std::exp(r0.slope), 2.5, 1e-10),
              "no offset: slope still log 2.5 (got " + num(std::exp(r0.slope)) + ")");
    }
    check(!compute_poisson_log_linear_regression({1, 1, 1}, {1, 2, 3}).valid, "one x value: invalid");
    check(!compute_poisson_log_linear_regression({0, 1, 2}, {0, 0, 0}).valid, "all zero: invalid");
    check(!compute_poisson_log_linear_regression({0, 1, 2}, {0, 0, 5}).valid,
          "all counts at the largest x (MLE at infinity): invalid");
    check(compute_poisson_log_linear_regression({0, 1, 2}, {0, 5, 0}).valid,
          "counts only at an interior x: finite MLE, valid");
    expect_throw([] { (void)compute_poisson_log_linear_regression({0, 1}, {1, -1}); }, "y finite and >= 0",
                 "negative count");
    expect_throw([] { (void)compute_poisson_log_linear_regression({0, 1}, {1}); }, "lengths differ",
                 "length mismatch");
}

// =============================================================================
// offsets
// =============================================================================
void run_offsets()
{
    auto cell = [](int i, int j, long long n, long long N) {
        lsdtt_tokunaga_pair_count p;
        p.donor_order = i;
        p.receiver_order = j;
        p.n_side_tributaries = n;
        p.n_receiving_channels = N;
        p.t_ij = static_cast<double>(n) / static_cast<double>(N);
        return p;
    };
    // j = 2: N 10, (1,2) 15.  j = 3: N 2, (2,3) 1, (1,3) 6.  j = 4: N 1, (3,4) 0, (2,4) 2, (1,4) 9.
    const std::vector<lsdtt_tokunaga_pair_count> pc = {
        cell(1, 2, 15, 10), cell(1, 3, 6, 2), cell(2, 3, 1, 2),
        cell(1, 4, 9, 1), cell(2, 4, 2, 1), cell(3, 4, 0, 1)};
    const std::vector<lsdtt_tokunaga_offset_stat> st = calculate_tokunaga_offset_statistics(pc);
    // k = 1: T = 1.5, 0.5, 0 -> mean 2/3; pooled (15 + 1 + 0) / (10 + 2 + 1) = 16/13.
    // k = 2: T = 3, 2       -> mean 2.5;  pooled (6 + 2) / (2 + 1) = 8/3.
    // k = 3: T = 9          -> mean 9;    pooled 9.
    check(st.size() == 3, "three offsets");
    if (st.size() == 3)
    {
        check(rel_near(st[0].mean_t, 2.0 / 3.0, 1e-15) && rel_near(st[0].pooled_t, 16.0 / 13.0, 1e-15) &&
                  st[0].n_receiver_orders == 3 && st[0].n_side_tributaries == 16 &&
                  st[0].n_receiving_channels == 13,
              "k = 1: mean_t 2/3 (zero cell included), pooled 16/13");
        check(rel_near(st[1].mean_t, 2.5, 1e-15) && rel_near(st[1].pooled_t, 8.0 / 3.0, 1e-15),
              "k = 2: mean_t 2.5, pooled 8/3");
        check(st[2].mean_t == 9.0 && st[2].pooled_t == 9.0, "k = 3: 9");
        const lsdtt_tokunaga_fit f = fit_tokunaga_law(st);
        // OLS of log(2/3), log(2.5), log 9 on 0, 1, 2: slope = (log 9 - log(2/3)) / 2.
        check(f.valid && rel_near(f.exponent, (std::log(9.0) - std::log(2.0 / 3.0)) / 2.0, 1e-13) &&
                  f.n_offsets_used == 3,
              "ols slope = (log 9 - log 2/3) / 2 (3 equally spaced points)");
    }
    const std::vector<lsdtt_tokunaga_pair_count> one = {cell(1, 2, 4, 2)};
    check(!fit_tokunaga_law(calculate_tokunaga_offset_statistics(one)).valid, "a single offset: no ols fit");
    check(!fit_tokunaga_law_poisson(one).valid, "a single offset: no poisson fit");
}

} // namespace

int main(int argc, char* argv[])
{
    const std::string mode = (argc > 1) ? argv[1] : "";
    try
    {
        if (mode == "perfect_tree")      run_perfect_tree();
        else if (mode == "dem_network")  run_dem_network();
        else if (mode == "poisson_glm")  run_poisson_glm();
        else if (mode == "offsets")      run_offsets();
        else
        {
            std::cerr << "Usage: lsdtt-test-tokunaga-statistics <perfect_tree|dem_network|poisson_glm|offsets>\n";
            return 2;
        }
    }
    catch (const std::exception& e)
    {
        std::cout << "FAIL: unexpected exception: " << e.what() << "\n";
        ++g_failures;
    }
    std::cout << mode << ": " << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    std::cout << "RESULT: " << (g_failures == 0 ? "PASS" : "FAIL") << "\n";
    return g_failures == 0 ? 0 : 1;
}
