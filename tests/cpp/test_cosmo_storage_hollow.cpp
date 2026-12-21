// test_cosmo_storage_hollow.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Hollow placement of the cosmogenic sand-storage tracer (place_hollows).
//
//   H1  Count. On a tilted diamond-square network (threshold 40 pixels): one
//       hollow per first-order channel head; every head is a channel pixel
//       with no channel pixel upslope of it, and every such channel pixel is a
//       head (so the count is set by the initiation threshold); prescribed
//       capacity on every hollow                                   (property)
//   H2  Plane. A plane falling 0.5 m/m to the south, gradient raster 0.5
//       south of row R0 and 0.2 north of it, critical 0.4: each head's patch
//       is exactly the pixels of its column between R0 and the head, and
//       capacity = patch size x cell area x depth          (exact_solution)
//   H3  Patch = an independent breadth-first search over D8 donors from the
//       head through steep pixels, on the diamond-square network with its 3x3
//       surface gradient (tilt 0.3, relief 150 m), at critical 0.2, 0.4, 0.6; patches nest as the
//       critical gradient falls; patches of different hollows never overlap;
//       hollow_patch_index agrees                                  (property)
//   H4  Critical gradient above every pixel's gradient: no hollows, every head
//       counted as without one. Critical 0 (any slope): every head with a
//       sloping donor has a hollow                                 (property)
//   H5  Bad input is refused: no s_vector, no gradient, a gradient on another
//       grid, non-positive capacity or depth, negative critical     (negative)
//
// The hollow store (HollowModel), on the same network (prescribed 2000 m^3,
// 1 m deep, 1800 kg/m^3; erosion 0.02 g/cm^2/yr; varying concentrations;
// production 5/30/15 atoms/g/yr in spallation plus two muon pathways):
//   H6  T-V7. Over 300 yr from empty with one-year packets, every hollow
//       holds V_n = V_max (1 - (1 - Q/V_max)^n), Q its head input (1e-12),
//       and the quartz atoms of its stack follow the exact recurrence
//       A <- A e^{-lambda} + q sum_i P_i Gamma_i (1 - e^{-h/Gamma_i})
//       (1 - e^{-lambda})/lambda, then + q d C_0 at each deposit (all layers
//       decay alike, so the total needs no layer bookkeeping), for Be-10,
//       Al-26, C-14 (1e-11)                                  (exact_solution)
//   H7  Mass: supplied = trapped + passed; network outlets + stored =
//       instantaneous outlets x years (1e-12). Ten-year packets trap the same
//       mass (1e-12); the atom difference from one-year packets is printed
//                                                                 (property)
//   H8  Link stepping = pixel stepping: outlet fluxes and hollow atoms (1e-12)
//                                                               (metamorphic)
//   H9  A HollowModel with no hollows leaves every outlet flux bit for bit
//       equal to the run with no model                          (metamorphic)
//   H10 evacuate releases exactly the bulk and atoms held, marked stored, and
//       leaves the hollow empty; a hollow not at a first-order head, a
//       production list of the wrong size and a zero packet interval are
//       refused                                               (exact, negative)
//
// Storm-driven failure (2c), T_s = 10 yr, R = 200 yr unless stated, 20 kyr:
//   H11 The failure count is within 4 standard deviations of its expectation
//       (each hollow fails once in R years; the variance of storm-clustered
//       failures is computed exactly); every failure falls in a year whose
//       basin Gumbel variate (the GumbelFloodForcing stream, same seed)
//       reaches that of T_s; the released mass equals the failure log; mass
//       balance at the outlets with failures (1e-11: 20 kyr of sums); in a
//       failure year the flux leaving the head = supply - trapped + the whole
//       wedge, marked stored (1e-12)                               (property)
//   H12 The same failures (year, hollow) at 500 and 2000 m^3, with 1- and
//       10-year packets, and with the hollows inside a composite after the
//       reach active bed (stateless forcing)                    (metamorphic)
//   H13 Per-link storms: each failure is in a storm of its own first-order
//       link; failures in one year are spread over many years       (property)
//   H14 run_three with the active bed (reach) as reference and active bed +
//       hollows as full run: a HollowSet with no hollows gives a storage
//       signal of exactly zero at every channel pixel (T-V14); with hollows
//       the outlet stored fraction is in (0, 1) and the signal is printed
//                                                       (metamorphic, property)
//   H15 build_hollow_production (with argv[1] = crn_parameters.nc): uniform
//       topographic shielding of 0.8 scales total production by 0.8 (1e-12,
//       BraucherBorchers muons);
//       geometric hollows (patch above the head) produce more than at their
//       head pixel. Bad failure parameters are refused   (property, negative)
//   H16 Failure sink: a hollow model with a recording sink and one without,
//       driven alike for 3000 yr (T_s = 10, R = 200): the sink receives the
//       wedges of the failure log, bulk bitwise; in a failure year the head
//       flux without the sink equals, bitwise, the head flux with it plus the
//       wedge (so the wedge is excluded when a sink is set); in every other
//       year the head fluxes are bitwise equal; the failure logs and the
//       hollows' final mass and atoms are bitwise equal         (metamorphic)
// -----------------------------------------------------------------------------

#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_cosmo_storage_active_layer_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_hollow_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_scenario_cpu.hpp"
#include "../../src/cpu/lsdtt_crn_parameters.hpp"
#include "../../src/cpu/lsdtt_raster_surface_metrics_cpu.hpp"
#include "cosmo_storage_test_network.hpp"

using namespace lsdtt;
using namespace lsdtt::cosmo_storage;

namespace
{

int g_checks = 0, g_failures = 0;

void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok) { ++g_failures; std::cerr << "FAIL: " << what << "\n"; }
}

double one(int, int, double) { return 1.0; }
double erate(int, int, double) { return 0.02; }

struct Net
{
    lsdtt_raster_cpu dem;
    std::unique_ptr<lsdtt_flowinfo> flow;
    std::unique_ptr<lsdtt_junction_network_cpu> jn;
    std::unique_ptr<StorageNetwork> net;
};

Net make(lsdtt_raster_cpu dem, int threshold)
{
    Net g;
    g.dem = std::move(dem);
    lsdtt_flowinfo_options fo;
    fo.boundary_conditions = "bbbb";
    fo.build_topological_order = true;
    fo.build_s_vector = true;
    g.flow = std::make_unique<lsdtt_flowinfo>(g.dem.get_data_array(), g.dem.get_mask_array(),
                                              g.dem.get_meta(), fo);
    g.jn = std::make_unique<lsdtt_junction_network_cpu>(*g.flow, g.flow->get_sources_index_threshold(threshold));
    const lsdtt_raster_cpu c = cosmo_storage_test::field(g.dem, one);
    const lsdtt_raster_cpu e = cosmo_storage_test::field(g.dem, erate);
    const NetworkSources s = build_network_sources(MultiNuclideRasters{c, c, c}, e, WeightKind::erosion_eff, e);
    g.net = std::make_unique<StorageNetwork>(*g.flow, *g.jn, s);
    return g;
}

lsdtt_raster_cpu diamond_square(double tilt = 0.08, double relief = 25.0)
{
    const int nr = 129, nc = 129;
    lsdtt_raster_cpu ds = generate_diamond_square_surface(nr, nc, 30.0, 7, 0.55, 1.0, 0.0, relief);
    auto& z = ds.get_data_array();
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c) z(r, c) += static_cast<float>(tilt * 30.0 * (nr - r));
    return fill_pits(ds, 0.0001f);
}

// Independent patch: breadth-first over D8 donors (neighbours whose receiver
// is the current pixel) from the head, through pixels steeper than sc.
std::vector<std::int64_t> bfs_patch(const lsdtt_flowinfo& f, const lsdtt_raster_cpu& grad,
                                    std::int64_t head, double sc)
{
    const int nr = f.n_rows(), nc = f.n_cols();
    std::vector<std::int64_t> out;
    std::deque<std::int64_t> q{head};
    while (!q.empty())
    {
        const std::int64_t k = q.front();
        q.pop_front();
        const int r = static_cast<int>(k / nc), c = static_cast<int>(k % nc);
        for (int dr = -1; dr <= 1; ++dr)
            for (int dc = -1; dc <= 1; ++dc)
            {
                const int rr = r + dr, cc = c + dc;
                if ((dr == 0 && dc == 0) || rr < 0 || cc < 0 || rr >= nr || cc >= nc) continue;
                const std::int64_t d = static_cast<std::int64_t>(rr) * nc + cc;
                if (!f.is_valid_cell(d) || f.receiver_of_unchecked(d) != k || d == k) continue;
                const float gv = grad.get_data_array()(rr, cc);
                if (!grad.get_mask_array()(rr, cc) || !(gv > sc)) continue;
                out.push_back(d);
                q.push_back(d);
            }
    }
    std::sort(out.begin(), out.end());
    return out;
}

void h1()
{
    const Net g = make(diamond_square(), 40);
    HollowPlacementParams p;
    p.capacity_m3 = 321.0;
    const HollowSet s = place_hollows(*g.flow, *g.net, nullptr, p);
    // Channel pixels with no channel pixel upslope.
    std::vector<std::int64_t> tips;
    for (std::int64_t k : g.net->channel_order())
    {
        bool alone = true;
        const auto up = g.flow->upslope_nodes(k);
        for (std::size_t i = 1; i < up.size() && alone; ++i) alone = g.net->channel_index(up[i]) < 0;
        if (alone) tips.push_back(k);
    }
    std::vector<std::int64_t> heads;
    bool cap = true;
    for (const Hollow& h : s.hollows) { heads.push_back(h.head); cap = cap && h.capacity_m3 == 321.0 && h.patch.empty(); }
    std::sort(tips.begin(), tips.end());
    std::sort(heads.begin(), heads.end());
    std::cout << "H1: " << g.net->links().size() << " links, " << s.n_first_order_heads << " first-order heads, "
              << s.hollows.size() << " hollows, " << tips.size() << " channel tips\n";
    check(s.n_first_order_heads > 20 && static_cast<std::int64_t>(s.hollows.size()) == s.n_first_order_heads
              && s.n_heads_without_hollow == 0, "H1 one prescribed hollow per first-order head");
    check(heads == tips, "H1 heads = channel pixels with no channel upslope");
    check(cap, "H1 prescribed capacity on every hollow, no patch");
}

void h2()
{
    const int nr = 60, nc = 12, r0 = 20;
    const double dx = 10.0;
    lsdtt_raster_cpu ds = generate_diamond_square_surface(nr, nc, dx, 1, 0.5, 1.0, 0.0, 0.0);
    auto& z = ds.get_data_array();
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c) z(r, c) = static_cast<float>(0.5 * dx * (nr - r));
    const Net g = make(ds, 30);
    lsdtt_raster_cpu grad = cosmo_storage_test::field(g.dem, one);
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c) grad.get_data_array()(r, c) = r >= r0 ? 0.5f : 0.2f;
    HollowPlacementParams p;
    p.geometry = HollowGeometry::geometric;
    p.critical_gradient = 0.4;
    p.colluvium_depth_m = 1.5;
    const HollowSet s = place_hollows(*g.flow, *g.net, &grad, p);
    bool exact = true;
    for (const Hollow& h : s.hollows)
    {
        const int hr = static_cast<int>(h.head / nc), hc = static_cast<int>(h.head % nc);
        int top = hr;
        for (std::int64_t k : g.flow->upslope_nodes(h.head))
        {
            exact = exact && (k % nc) == hc;   // flow is straight down each column
            top = std::min(top, static_cast<int>(k / nc));
        }
        std::vector<std::int64_t> want;
        for (int r = std::max(r0, top); r < hr; ++r) want.push_back(static_cast<std::int64_t>(r) * nc + hc);
        std::vector<std::int64_t> got = h.patch;
        std::sort(got.begin(), got.end());
        exact = exact && got == want && h.capacity_m3 == static_cast<double>(want.size()) * dx * dx * 1.5;
    }
    std::cout << "H2: " << s.n_first_order_heads << " heads, " << s.hollows.size() << " hollows, patch "
              << (s.hollows.empty() ? 0 : s.hollows.front().patch.size()) << " pixels\n";
    check(s.n_first_order_heads >= 8 && static_cast<std::int64_t>(s.hollows.size()) == s.n_first_order_heads,
          "H2 a hollow at every head");
    check(exact, "H2 patch = column pixels from R0 to the head; capacity = n x area x depth");
}

void h3_h4()
{
    const Net g = make(diamond_square(0.3, 150.0), 40);
    const lsdtt_raster_cpu grad = compute_gradient_magnitude_3x3_square(g.dem);
    const std::int64_t n = static_cast<std::int64_t>(g.dem.get_meta().n_rows) * g.dem.get_meta().n_cols;
    HollowPlacementParams p;
    p.geometry = HollowGeometry::geometric;
    std::vector<std::vector<std::int64_t>> prev;   // per head, at the previous (higher) critical value
    bool same = true, nested = true, disjoint = true, index_ok = true;
    for (double sc : {0.6, 0.4, 0.2})
    {
        p.critical_gradient = sc;
        const HollowSet s = place_hollows(*g.flow, *g.net, &grad, p);
        std::vector<std::vector<std::int64_t>> by_head(static_cast<std::size_t>(n));
        std::vector<int> owner(static_cast<std::size_t>(n), 0);
        std::size_t total = 0;
        for (const Hollow& h : s.hollows)
        {
            std::vector<std::int64_t> got = h.patch;
            std::sort(got.begin(), got.end());
            same = same && got == bfs_patch(*g.flow, grad, h.head, sc);
            for (std::int64_t k : got) ++owner[k];
            total += got.size();
            by_head[h.head] = got;
        }
        for (int o : owner) disjoint = disjoint && o <= 1;
        const std::vector<std::int32_t> idx = hollow_patch_index(s, n);
        std::size_t marked = 0;
        for (std::int64_t k = 0; k < n; ++k)
            if (idx[k] >= 0)
            {
                ++marked;
                const auto& pp = s.hollows[idx[k]].patch;
                index_ok = index_ok && std::find(pp.begin(), pp.end(), k) != pp.end();
            }
        index_ok = index_ok && marked == total;
        if (!prev.empty())
            for (std::int64_t k = 0; k < n; ++k)
                nested = nested && std::includes(by_head[k].begin(), by_head[k].end(), prev[k].begin(), prev[k].end());
        prev = by_head;
        std::cout << "H3: critical " << sc << ": " << s.hollows.size() << " of " << s.n_first_order_heads
                  << " heads have a hollow, " << total << " patch pixels\n";
    }
    check(same, "H3 patch = breadth-first search over D8 donors through steep pixels");
    check(nested, "H3 patches grow as the critical gradient falls");
    check(disjoint, "H3 patches never overlap");
    check(index_ok, "H3 hollow_patch_index agrees with the patches");

    p.critical_gradient = 1.0e6;
    const HollowSet none = place_hollows(*g.flow, *g.net, &grad, p);
    check(none.hollows.empty() && none.n_heads_without_hollow == none.n_first_order_heads
              && none.n_first_order_heads > 0, "H4 critical above every gradient: no hollows");
    p.critical_gradient = 0.0;
    const HollowSet all = place_hollows(*g.flow, *g.net, &grad, p);
    std::int64_t sloping = 0;
    for (std::int32_t l : g.net->links())
    {
        bool fed = false;
        for (std::int32_t m : g.net->links()) fed = fed || g.net->link_receiver(m) == l;
        if (!fed && !bfs_patch(*g.flow, grad, g.net->link_pixels(l).front(), 0.0).empty()) ++sloping;
    }
    std::cout << "H4: critical 0: " << all.hollows.size() << " hollows, " << sloping << " heads with a sloping donor\n";
    check(static_cast<std::int64_t>(all.hollows.size()) == sloping && sloping > 0,
          "H4 critical 0: a hollow at every head with a sloping donor");
}

template <class F>
bool throws(F f)
{
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}

void h5()
{
    const Net g = make(diamond_square(), 40);
    lsdtt_flowinfo_options fo;
    fo.boundary_conditions = "bbbb";
    fo.build_topological_order = true;
    fo.build_s_vector = false;
    const lsdtt_flowinfo nos(g.dem.get_data_array(), g.dem.get_mask_array(), g.dem.get_meta(), fo);
    const lsdtt_raster_cpu grad = compute_gradient_magnitude_3x3_square(g.dem);
    lsdtt_raster_cpu small = generate_diamond_square_surface(33, 33, 30.0, 1, 0.5, 1.0, 0.0, 1.0);
    HollowPlacementParams geo;
    geo.geometry = HollowGeometry::geometric;
    HollowPlacementParams bad_cap;
    bad_cap.capacity_m3 = 0.0;
    HollowPlacementParams bad_depth = geo;
    bad_depth.colluvium_depth_m = -1.0;
    HollowPlacementParams bad_sc = geo;
    bad_sc.critical_gradient = -0.1;
    check(throws([&] { (void)place_hollows(nos, *g.net, nullptr, HollowPlacementParams{}); }), "H5 no s_vector");
    check(throws([&] { (void)place_hollows(*g.flow, *g.net, nullptr, geo); }), "H5 geometric without gradient");
    check(throws([&] { (void)place_hollows(*g.flow, *g.net, &small, geo); }), "H5 gradient on another grid");
    check(throws([&] { (void)place_hollows(*g.flow, *g.net, nullptr, bad_cap); }), "H5 zero capacity");
    check(throws([&] { (void)place_hollows(*g.flow, *g.net, &grad, bad_depth); }), "H5 negative depth");
    check(throws([&] { (void)place_hollows(*g.flow, *g.net, &grad, bad_sc); }), "H5 negative critical gradient");
}

// ---------------------------------------------------------------- store
std::array<PathwayProduction, kNuclides> hollow_production()
{
    std::array<PathwayProduction, kNuclides> p{};
    const double lambda[3] = {4.99e-7, 9.83e-7, 1.21e-4};
    const double P0[3] = {5.0, 30.0, 15.0};
    for (int n = 0; n < kNuclides; ++n)
    {
        p[n].lambda = lambda[n];
        p[n].P[0] = P0[n] * 0.97; p[n].Gamma[0] = 160.0;
        p[n].P[1] = P0[n] * 0.02; p[n].Gamma[1] = 1500.0;
        p[n].P[2] = P0[n] * 0.01; p[n].Gamma[2] = 4320.0;
        p[n].P[3] = 0.0;          p[n].Gamma[3] = 1.0;
    }
    return p;
}

Net make_conc(lsdtt_raster_cpu dem, int threshold, NetworkSources& src)
{
    Net g = make(std::move(dem), threshold);
    const MultiNuclideRasters c{cosmo_storage_test::field(g.dem, cosmo_storage_test::be10),
                                cosmo_storage_test::field(g.dem, cosmo_storage_test::al26),
                                cosmo_storage_test::field(g.dem, cosmo_storage_test::c14)};
    const lsdtt_raster_cpu e = cosmo_storage_test::field(g.dem, erate);
    src = build_network_sources(c, e, WeightKind::erosion_eff, e);
    g.net = std::make_unique<StorageNetwork>(*g.flow, *g.jn, src);
    return g;
}

double rel(double a, double b) { return std::fabs(a - b) / std::max(std::fabs(b), 1e-300); }

void store()
{
    NetworkSources src;
    const Net g = make_conc(diamond_square(), 40, src);
    HollowPlacementParams hp;
    hp.capacity_m3 = 2000.0;
    const HollowSet set = place_hollows(*g.flow, *g.net, nullptr, hp);
    const std::vector<std::array<PathwayProduction, kNuclides>> prod(set.hollows.size(), hollow_production());
    const int years = 300;

    // ---- H6: one-year packets, closed forms ----
    HollowStoreParams p1;
    p1.packet_interval_yr = 1;
    p1.mean_recurrence_yr = 0.0;   // no failures in H6-H10
    StorageNetwork n1 = *g.net;
    HollowModel m1(n1, src, set, prod, p1);
    for (int y = 0; y < years; ++y) n1.run_year(y, &m1);
    double worst_v = 0.0, worst_a = 0.0, min_fill = 1.0, max_fill = 0.0;
    for (std::size_t i = 0; i < set.hollows.size(); ++i)
    {
        const Flux& in = g.net->lateral(set.hollows[i].head);
        const double Q = in.bulk, cap = m1.capacity_g(i);
        const double area = set.hollows[i].area_m2 * 1.0e4;
        const double Vn = cap * (1.0 - std::pow(1.0 - Q / cap, years));
        worst_v = std::max(worst_v, rel(m1.stored_g(i), Vn));
        min_fill = std::min(min_fill, Vn / cap); max_fill = std::max(max_fill, Vn / cap);
        const double q = in.weight * src.weight_to_grams / in.bulk;
        for (int n = 0; n < kNuclides; ++n)
        {
            const PathwayProduction& pp = prod[i][n];
            const double C0 = in.atoms[n] / in.weight;
            const double dec = std::exp(-pp.lambda), grow = (1.0 - dec) / pp.lambda;
            double V = 0.0, A = 0.0;
            for (int y = 0; y < years; ++y)
            {
                if (y > 0)
                {
                    const double h = V / area;
                    double prodsum = 0.0;
                    for (int k = 0; k < 4; ++k) prodsum += pp.P[k] * pp.Gamma[k] * (1.0 - std::exp(-h / pp.Gamma[k]));
                    A = A * dec + q * prodsum * grow;
                }
                const double take = std::min(Q * (1.0 - V / cap), cap - V);
                V += take;
                A += q * (take / area) * C0;
            }
            worst_a = std::max(worst_a, rel(m1.stack(i).atoms(0, n), A));
        }
    }
    std::cout << "H6: " << set.hollows.size() << " hollows, fill after " << years << " yr " << min_fill << " .. "
              << max_fill << "; worst rel error: volume " << worst_v << ", atoms " << worst_a << "\n";
    check(worst_v < 1e-12, "H6 V_n = V_max (1 - (1 - Q/V_max)^n)");
    check(worst_a < 1e-11, "H6 stack atoms = exact burial recurrence");
    check(min_fill > 0.05 && max_fill < 0.99, "H6 hollows part filled (the test exercises the filling curve)");

    // ---- H7: mass balance; ten-year packets ----
    double out_inst = 0.0, out_run = 0.0;
    for (std::int32_t l : g.net->links())
        if (g.net->link_receiver(l) < 0)
        {
            out_inst += g.net->instantaneous()[g.net->link_pixels(l).back()].bulk;
            out_run += n1.last_flux(g.net->link_pixels(l).back()).bulk;
        }
    // Outlet mass over the run: sum the reported years.
    StorageNetwork nb = *g.net;
    HollowModel mb(nb, src, set, prod, p1);
    double out_sum = 0.0;
    for (int y = 0; y < years; ++y)
    {
        nb.run_year(y, &mb);
        for (std::int32_t l : g.net->links())
            if (g.net->link_receiver(l) < 0) out_sum += nb.last_flux(g.net->link_pixels(l).back()).bulk;
    }
    const HollowTotals& t1 = mb.totals();
    double passed = 0.0;
    for (std::size_t i = 0; i < set.hollows.size(); ++i) passed += g.net->lateral(set.hollows[i].head).bulk * years;
    passed -= t1.trapped_g;
    const double bal_net = rel(out_sum + mb.total_stored_g(), out_inst * years);
    const double bal_h = rel(t1.trapped_g + passed, t1.supplied_g);
    const double bal_s = rel(mb.total_stored_g(), t1.trapped_g);
    HollowStoreParams p10 = p1;
    p10.packet_interval_yr = 10;
    StorageNetwork n10 = *g.net;
    HollowModel m10(n10, src, set, prod, p10);
    for (int y = 0; y < years; ++y) n10.run_year(y, &m10);
    double worst_m = 0.0, d_atoms[3] = {0, 0, 0};
    for (std::size_t i = 0; i < set.hollows.size(); ++i)
    {
        worst_m = std::max(worst_m, rel(m10.stored_g(i), m1.stored_g(i)));
        for (int n = 0; n < kNuclides; ++n) d_atoms[n] = std::max(d_atoms[n], rel(m10.atoms(i, n), m1.atoms(i, n)));
    }
    std::cout << "H7: outlets + stored vs instantaneous " << bal_net << "; supplied " << bal_h << "; stored vs trapped "
              << bal_s << "; 10-yr packets: mass " << worst_m << ", atoms Be/Al/C max rel diff " << d_atoms[0] << " "
              << d_atoms[1] << " " << d_atoms[2] << "; outlet bulk last year " << out_run / out_inst << " of instantaneous\n";
    check(bal_net < 1e-12 && bal_h < 1e-12 && bal_s < 1e-12, "H7 mass balance (outlets, hollows)");
    check(worst_m < 1e-12, "H7 ten-year packets trap the same mass");

    // ---- H8: stepping ----
    StorageNetwork np = *g.net;
    np.use_pixel_stepping();
    HollowModel mp(np, src, set, prod, p1);
    for (int y = 0; y < years; ++y) np.run_year(y, &mp);
    double worst_s = 0.0;
    for (std::int32_t l : g.net->links())
    {
        const std::int64_t o = g.net->link_pixels(l).back();
        const Flux a = n1.last_flux(o), b = np.last_flux(o);
        worst_s = std::max(worst_s, rel(a.bulk, b.bulk));
        for (int n = 0; n < kNuclides; ++n) worst_s = std::max(worst_s, rel(a.atoms[n], b.atoms[n]));
    }
    for (std::size_t i = 0; i < set.hollows.size(); ++i)
        for (int n = 0; n < kNuclides; ++n) worst_s = std::max(worst_s, rel(mp.atoms(i, n), m1.atoms(i, n)));
    std::cout << "H8: link vs pixel stepping worst rel " << worst_s << "\n";
    check(worst_s < 1e-12, "H8 link stepping = pixel stepping");

    // ---- H9: no hollows ----
    StorageNetwork na = *g.net, nz = *g.net;
    HollowModel mz(nz, src, HollowSet{}, {}, p1);
    for (int y = 0; y < 5; ++y) { na.run_year(y, nullptr); nz.run_year(y, &mz); }
    bool same = true;
    for (std::int32_t l : g.net->links())
    {
        const std::int64_t o = g.net->link_pixels(l).back();
        const Flux a = na.last_flux(o), b = nz.last_flux(o);
        same = same && a.bulk == b.bulk && a.weight == b.weight && a.stored == b.stored;
        for (int n = 0; n < kNuclides; ++n) same = same && a.atoms[n] == b.atoms[n];
    }
    check(same, "H9 no hollows: bit for bit the run with no model");

    // ---- H10: evacuation and refusals ----
    const std::size_t i = 0;
    const double held = m10.stored_g(i);
    std::array<double, kNuclides> at{};
    for (int n = 0; n < kNuclides; ++n) at[n] = m10.atoms(i, n);
    const Flux r = m10.evacuate(i, m10.stack(i).now());   // the last packet (yr 299): nothing pending
    double worst_r = rel(r.bulk, held);
    for (int n = 0; n < kNuclides; ++n) worst_r = std::max(worst_r, rel(r.atoms[n], at[n]));
    std::cout << "H10: released " << r.bulk / 1e6 << " t, worst rel error (bulk, atoms) " << worst_r << "\n";
    check(worst_r < 1e-12 && r.stored == r.bulk && m10.stored_g(i) == 0.0 && m10.stack(i).total_thickness() == 0.0,
          "H10 evacuate releases the bulk and atoms held, marked stored, and empties the hollow");
    HollowSet bad = set;
    bad.hollows[0].link = g.net->link_receiver(bad.hollows[0].link);
    StorageNetwork nn = *g.net;
    check(throws([&] { HollowModel m(nn, src, bad, prod, p1); }), "H10 hollow not at a first-order head");
    check(throws([&] { HollowModel m(nn, src, set, {}, p1); }), "H10 production of the wrong size");
    HollowStoreParams p0 = p1;
    p0.packet_interval_yr = 0;
    check(throws([&] { HollowModel m(nn, src, set, prod, p0); }), "H10 zero packet interval");
}

// ---------------------------------------------------------------- failure
struct FailRun
{
    std::vector<HollowModel::FailureRecord> log;
    double out_sum = 0.0, stored = 0.0, released = 0.0;
};

FailRun fail_run(const Net& g, const NetworkSources& src, double capacity_m3, int packet, bool composite,
                 bool basin, int years, double Ts, double R)
{
    HollowPlacementParams hp;
    hp.capacity_m3 = capacity_m3;
    const HollowSet set = place_hollows(*g.flow, *g.net, nullptr, hp);
    const std::vector<std::array<PathwayProduction, kNuclides>> prod(set.hollows.size(), hollow_production());
    HollowStoreParams p;
    p.packet_interval_yr = packet;
    p.trigger_return_period_yr = Ts;
    p.mean_recurrence_yr = R;
    p.seed = 7;
    p.basin_wide_storms = basin;
    StorageNetwork n = *g.net;
    HollowModel m(n, src, set, prod, p);
    FailRun fr;
    m.set_failure_log(&fr.log);
    const std::int32_t max_link = g.net->links().back();
    const std::vector<std::array<PathwayProduction, kNuclides>> lp(static_cast<std::size_t>(max_link + 1), hollow_production());
    std::vector<double> len(static_cast<std::size_t>(g.net->n_pixels()), 30.0);
    ActiveLayerModel al(n, len, lp, ActiveLayerParams{});
    CompositeStorageModel comp({&al, &m});
    StorageModel* model = composite ? static_cast<StorageModel*>(&comp) : &m;
    for (int y = 0; y < years; ++y)
    {
        n.run_year(y, model);
        for (std::int32_t l : g.net->links())
            if (g.net->link_receiver(l) < 0) fr.out_sum += n.last_flux(g.net->link_pixels(l).back()).bulk;
    }
    fr.stored = m.total_stored_g() + (composite ? al.total_stock().bulk : 0.0);
    fr.released = m.totals().released_g;
    return fr;
}

void failures(const char* nc_path)
{
    NetworkSources src;
    const Net g = make_conc(diamond_square(), 40, src);
    const int years = 20000;
    const double Ts = 10.0, R = 200.0;
    double out_inst = 0.0;
    for (std::int32_t l : g.net->links())
        if (g.net->link_receiver(l) < 0) out_inst += g.net->instantaneous()[g.net->link_pixels(l).back()].bulk;

    // ---- H11 ----
    const FailRun a = fail_run(g, src, 2000.0, 10, false, true, years, Ts, R);
    const double nh = static_cast<double>(place_hollows(*g.flow, *g.net, nullptr, HollowPlacementParams{}).hollows.size());
    const double ps = 1.0 / Ts, q = Ts / R;
    const double mean = years * ps * nh * q;
    const double ex2 = ps * (nh * q * (1.0 - q) + nh * nh * q * q);
    const double sd = std::sqrt(years * (ex2 - (ps * nh * q) * (ps * nh * q)));
    const GumbelFloodForcing forcing(7, true);
    const double ys = ReachCapacityModel::gumbel_reduced_variate(Ts);
    bool in_storms = true;
    double logged = 0.0;
    std::vector<std::int64_t> per_year(static_cast<std::size_t>(years), 0);
    for (const auto& f : a.log)
    {
        in_storms = in_storms && forcing.variate(f.year, -1) >= ys;
        logged += f.released_g;
        ++per_year[static_cast<std::size_t>(f.year)];
    }
    long storm_years = 0, fail_years = 0;
    for (int y = 0; y < years; ++y)
    {
        storm_years += forcing.variate(y, -1) >= ys;
        fail_years += per_year[y] > 0;
    }
    const double bal = rel(a.out_sum + a.stored, out_inst * years);
    std::cout << "H11: " << a.log.size() << " failures (expected " << mean << " +- " << sd << "), " << storm_years
              << " storm years, " << fail_years << " years with failures; released " << a.released / 1e6
              << " t; mass balance " << bal << "\n";
    check(std::fabs(a.log.size() - mean) < 4.0 * sd, "H11 failure count matches a mean recurrence of R");
    check(in_storms, "H11 every failure in a storm year of the flood stream");

    // The wedge leaves: one hollow, driven year by year through exchange_head.
    {
        HollowStoreParams p;
        p.trigger_return_period_yr = Ts;
        p.mean_recurrence_yr = R;
        p.seed = 7;
        p.packet_interval_yr = 1;
        const HollowSet s1 = place_hollows(*g.flow, *g.net, nullptr, HollowPlacementParams{});
        StorageNetwork nw = *g.net;
        HollowModel m(nw, src, s1, std::vector<std::array<PathwayProduction, kNuclides>>(s1.hollows.size(), hollow_production()), p);
        std::vector<HollowModel::FailureRecord> log;
        m.set_failure_log(&log);
        const std::int32_t l0 = s1.hollows[0].link;
        double worst = 0.0;
        int seen = 0;
        for (int y = 0; y < 3000 && seen < 5; ++y)
        {
            const std::size_t before = log.size();
            const double held = m.stored_g(0);
            Flux f = g.net->lateral(s1.hollows[0].head);
            const double Q = f.bulk;
            m.exchange_head(l0, f, y);
            if (log.size() > before)
            {
                ++seen;
                // emptied, then took Q (1 - 0) capped by capacity; passed = Q - taken + wedge
                const double taken = std::min(Q, m.capacity_g(0));
                worst = std::max(worst, rel(f.bulk, Q - taken + held));
                worst = std::max(worst, rel(f.stored, held));
            }
        }
        std::cout << "H11: " << seen << " failures of one hollow: flux leaving the head = supply - trapped + wedge, "
                  << "worst rel " << worst << "\n";
        check(seen > 0 && worst < 1e-12, "H11 a failure's wedge leaves at the head (it is not re-trapped)");
    }
    check(rel(logged, a.released) < 1e-12 && bal < 1e-11, "H11 released = failure log; mass balance (20 kyr of sums)");

    // ---- H12 ----
    auto key = [](const FailRun& r) {
        std::vector<std::pair<std::int64_t, std::int32_t>> k;
        for (const auto& f : r.log) k.emplace_back(f.year, f.hollow);
        return k;
    };
    const int y12 = 5000;
    const auto k0 = key(fail_run(g, src, 2000.0, 10, false, true, y12, Ts, R));
    const bool same = key(fail_run(g, src, 500.0, 10, false, true, y12, Ts, R)) == k0
                      && key(fail_run(g, src, 2000.0, 1, false, true, y12, Ts, R)) == k0
                      && key(fail_run(g, src, 2000.0, 10, true, true, y12, Ts, R)) == k0;
    std::cout << "H12: " << k0.size() << " failures in " << y12 << " yr, identical across runs: " << same << "\n";
    check(same && !k0.empty(), "H12 same failures across capacity, packets and the composite");

    // ---- H13 ----
    const FailRun b = fail_run(g, src, 2000.0, 10, false, false, y12, Ts, R);
    const GumbelFloodForcing fl(7, false);
    const HollowSet set = place_hollows(*g.flow, *g.net, nullptr, HollowPlacementParams{});
    bool own = true;
    std::vector<int> py(static_cast<std::size_t>(y12), 0);
    for (const auto& f : b.log)
    {
        own = own && fl.variate(f.year, set.hollows[f.hollow].link) >= ys;
        ++py[static_cast<std::size_t>(f.year)];
    }
    const int max_in_year = *std::max_element(py.begin(), py.end());
    const int max_basin = [&] { std::vector<int> c(y12, 0); int mx = 0; for (auto& p : k0) mx = std::max(mx, ++c[p.first]); return mx; }();
    std::cout << "H13: per-link storms " << b.log.size() << " failures, most in one year " << max_in_year
              << " (basin-wide storms: " << max_basin << ")\n";
    check(own && !b.log.empty(), "H13 per-link storms: each failure in its own link's storm");

    // ---- H14: run_three ----
    {
        const std::int32_t max_link = g.net->links().back();
        const std::vector<std::array<PathwayProduction, kNuclides>> lp(static_cast<std::size_t>(max_link + 1), hollow_production());
        std::vector<double> len(static_cast<std::size_t>(g.net->n_pixels()), 30.0);
        HollowStoreParams hs;
        hs.trigger_return_period_yr = Ts;
        hs.mean_recurrence_yr = R;
        ThreeRunParams tp;
        tp.spin_up_yr = 2000;
        tp.report_yr = 1000;
        auto three = [&](const HollowSet& set) {
            StorageNetwork in = *g.net, rn = *g.net, fn = *g.net;
            const std::vector<std::array<PathwayProduction, kNuclides>> hp(set.hollows.size(), hollow_production());
            ActiveLayerModel ar(rn, len, lp, ActiveLayerParams{}), af(fn, len, lp, ActiveLayerParams{});
            HollowModel hm(fn, src, set, hp, hs);
            CompositeStorageModel full({&hm, &af});
            const ThreeRunResult r = run_three(in, rn, ar, fn, full, tp);
            return std::make_pair(r, compute_signals(r));
        };
        const auto z = three(HollowSet{});
        bool zero = true;
        for (std::int64_t k : g.net->channel_order())
            zero = zero && z.second.storage[0][k] == 0.0 && z.second.storage[2][k] == 0.0
                   && z.second.storage_c14_be10[k] == 0.0 && z.first.stored_fraction[k] == 0.0;
        check(zero, "H14 no hollows: storage signal exactly zero (T-V14)");
        HollowPlacementParams hp;
        hp.capacity_m3 = 2000.0;
        const auto w = three(place_hollows(*g.flow, *g.net, nullptr, hp));
        std::int64_t out = -1;
        for (std::int32_t l : g.net->links())
            if (g.net->link_receiver(l) < 0)
            {
                const std::int64_t o = g.net->link_pixels(l).back();
                if (out < 0 || g.net->instantaneous()[o].bulk > g.net->instantaneous()[out].bulk) out = o;
            }
        const double fs = w.first.stored_fraction[out];
        std::cout << "H14: largest outlet: stored fraction " << fs << ", storage signal Be-10 " << w.second.storage[0][out]
                  << ", C-14 " << w.second.storage[2][out] << ", C-14/Be-10 " << w.second.storage_c14_be10[out] << "\n";
        check(fs > 0.0 && fs < 1.0 && std::isfinite(w.second.storage[0][out]), "H14 hollows: outlet stored fraction in (0, 1)");
    }

    // ---- H15 ----
    HollowStoreParams bad;
    bad.trigger_return_period_yr = 0.5;
    StorageNetwork nn = *g.net;
    check(throws([&] { HollowModel m(nn, src, set, std::vector<std::array<PathwayProduction, kNuclides>>(set.hollows.size()), bad); }),
          "H15 trigger return period below 1 yr refused");
    bad.trigger_return_period_yr = 100.0;
    bad.mean_recurrence_yr = 50.0;
    check(throws([&] { HollowModel m(nn, src, set, std::vector<std::array<PathwayProduction, kNuclides>>(set.hollows.size()), bad); }),
          "H15 mean recurrence shorter than the trigger refused");
    if (nc_path == nullptr) { std::cout << "H15: no crn_parameters.nc given; production checks skipped\n"; return; }
    const CrnNcData nc = lsdtt_crn_parameters::load_nc_data(nc_path);
    const Net s = make(diamond_square(0.3, 150.0), 40);
    const lsdtt_raster_cpu grad = compute_gradient_magnitude_3x3_square(s.dem);
    HollowPlacementParams gp;
    gp.geometry = HollowGeometry::geometric;
    const HollowSet geo = place_hollows(*s.flow, *s.net, &grad, gp);
    HollowSet heads = geo;
    for (Hollow& h : heads.hollows) h.patch.clear();
    lsdtt_raster_cpu shield = cosmo_storage_test::field(s.dem, one);
    {
        auto& sd = shield.get_data_array();
        for (int r = 0; r < sd.n_rows(); ++r)
            for (int c = 0; c < sd.n_cols(); ++c) sd(r, c) = 0.8f;
    }
    const ProductionChoice choice;
    const auto p_geo = build_hollow_production(geo, s.dem, nullptr, choice, nc);
    const auto p_sh = build_hollow_production(geo, s.dem, &shield, choice, nc);
    const auto p_head = build_hollow_production(heads, s.dem, nullptr, choice, nc);
    double worst = 0.0;
    bool higher = true;
    for (std::size_t i = 0; i < geo.hollows.size(); ++i)
    {
        worst = std::max(worst, rel(p_sh[i][0].total() / p_geo[i][0].total(), static_cast<double>(0.8f)));
        higher = higher && p_geo[i][0].P[0] > p_head[i][0].P[0];
    }
    std::cout << "H15: " << geo.hollows.size() << " geometric hollows; shielding 0.8 rel error " << worst
              << "; Be-10 spallation hollow/head " << p_geo[0][0].P[0] / p_head[0][0].P[0] << " (first hollow)\n";
    check(worst < 1e-12, "H15 topographic shielding scales hollow production");
    check(higher, "H15 hollow (patch mean elevation) produces more than its head pixel");
}

// ---------------------------------------------------------------- sink
struct RecordingSink : public HollowFailureSink
{
    struct Rec { std::int32_t link; std::int64_t head; Flux wedge; double t; };
    std::vector<Rec> got;
    void receive_failure(std::int32_t link, std::int64_t head, const Flux& wedge, double t) override
    {
        got.push_back({link, head, wedge, t});
    }
};

bool same_flux(const Flux& a, const Flux& b)
{
    bool s = a.bulk == b.bulk && a.weight == b.weight && a.stored == b.stored;
    for (int n = 0; n < kNuclides; ++n) s = s && a.atoms[n] == b.atoms[n];
    return s;
}

void h16()
{
    NetworkSources src;
    const Net g = make_conc(diamond_square(), 40, src);
    HollowPlacementParams hp;
    hp.capacity_m3 = 2000.0;
    const HollowSet set = place_hollows(*g.flow, *g.net, nullptr, hp);
    const std::vector<std::array<PathwayProduction, kNuclides>> prod(set.hollows.size(), hollow_production());
    HollowStoreParams p;
    p.trigger_return_period_yr = 10.0;
    p.mean_recurrence_yr = 200.0;
    p.seed = 7;
    StorageNetwork na = *g.net, nb = *g.net;
    HollowModel a(na, src, set, prod, p), b(nb, src, set, prod, p);
    RecordingSink sink;
    a.set_failure_sink(&sink);
    std::vector<HollowModel::FailureRecord> la, lb;
    a.set_failure_log(&la);
    b.set_failure_log(&lb);
    bool heads_ok = true, wedge_in_b = true, at_head = true;
    long n_fail_years = 0;
    for (int y = 0; y < 3000; ++y)
        for (std::size_t i = 0; i < set.hollows.size(); ++i)
        {
            const std::int32_t l = set.hollows[i].link;
            Flux fa = g.net->lateral(set.hollows[i].head), fb = fa;
            const std::size_t before = sink.got.size();
            a.exchange_head(l, fa, y);
            b.exchange_head(l, fb, y);
            if (sink.got.size() > before)
            {
                ++n_fail_years;
                const RecordingSink::Rec& r = sink.got.back();
                at_head = at_head && r.link == l && r.head == set.hollows[i].head && r.t == y;
                Flux sum = fa;
                sum += r.wedge;
                wedge_in_b = wedge_in_b && same_flux(sum, fb) && r.wedge.bulk > 0.0 && r.wedge.stored == r.wedge.bulk;
            }
            else
                heads_ok = heads_ok && same_flux(fa, fb);
        }
    bool log_ok = la.size() == sink.got.size() && la.size() == lb.size();
    for (std::size_t k = 0; log_ok && k < la.size(); ++k)
        log_ok = la[k].year == lb[k].year && la[k].hollow == lb[k].hollow && la[k].released_g == lb[k].released_g
                 && la[k].released_g == sink.got[k].wedge.bulk;
    bool state_ok = true;
    for (std::size_t i = 0; i < set.hollows.size(); ++i)
    {
        state_ok = state_ok && a.stored_g(i) == b.stored_g(i);
        for (int n = 0; n < kNuclides; ++n) state_ok = state_ok && a.atoms(i, n) == b.atoms(i, n);
    }
    std::cout << "H16: " << sink.got.size() << " wedges to the sink over 3000 yr (" << n_fail_years
              << " hollow failure-years)\n";
    check(!sink.got.empty(), "H16 failures reach the sink");
    check(log_ok, "H16 sink receives the wedges of the failure log, bulk bitwise; logs equal with and without sink");
    check(at_head, "H16 sink called with the hollow's link, head pixel and year");
    check(wedge_in_b, "H16 failure year: head flux without sink = head flux with sink + wedge, bitwise");
    check(heads_ok, "H16 other years: head fluxes bitwise equal with and without sink");
    check(state_ok, "H16 hollow mass and atoms bitwise equal with and without sink");
}

}  // namespace

int main(int argc, char* argv[])
{
    try
    {
        h1();
        h2();
        h3_h4();
        h5();
        store();
        failures(argc > 1 ? argv[1] : nullptr);
        h16();
    }
    catch (const std::exception& e)
    {
        std::cerr << "FAIL: unexpected exception: " << e.what() << "\n";
        return 1;
    }
    std::cout << g_checks << " checks, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}
