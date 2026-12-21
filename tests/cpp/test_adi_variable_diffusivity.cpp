// test_adi_variable_diffusivity.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Rutger Vervoordeldonk
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Spatially variable diffusivity in the ADI hillslope solver
// (compute_adi_hillslope_transport with kappa_field), and its plumbing through
// run_lem_step:
//   * a uniform field gives the scalar output bit for bit (open, no-flux,
//     periodic edges, with channels and masked cells)
//   * two cells: the face uses the harmonic mean (exact closed form)
//   * a closed domain conserves volume across contacts
//   * steady state between fixed ends: slopes jump at a contact by the inverse
//     ratio of the diffusivities (flux continuity)
//   * mirroring the DEM and the field mirrors the answer; transposing it
//     transposes the answer to within the ADI splitting error, which shrinks
//     about as dt^2
//   * stability at a very long timestep with a 1000x contrast, in the norm the
//     proof uses: ||(I - A_y) z|| never grows
//   * refusals: wrong size, negative or non-finite values; a non-adi model
//     with a field in run_lem_step

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "lsdtt_hillslope_transport_cpu.hpp"
#include "lsdtt_lem_cpu.hpp"
#include "lsdtt_raster_cpu.hpp"

using namespace lsdtt;

namespace
{
int g_checks = 0, g_failures = 0;
void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok) ++g_failures;
    std::cout << (ok ? "  ok    " : "  FAIL  ") << what << "\n";
}

bool throws_with(const std::function<void()>& f, const std::string& needle)
{
    try { f(); }
    catch (const std::exception& e)
    {
        const bool ok = std::string(e.what()).find(needle) != std::string::npos;
        if (!ok) std::cout << "        (message was: " << e.what() << ")\n";
        return ok;
    }
    return false;
}

lsdtt_raster_cpu raster(int nr, int nc, double dx, std::vector<float> z,
                        std::vector<std::uint8_t> mask = {})
{
    lsdtt_raster_meta m;
    m.n_rows = nr;
    m.n_cols = nc;
    m.cell_size = dx;
    m.no_data_value = -9999.0;
    if (mask.empty()) mask.assign(z.size(), 1u);
    return lsdtt_raster_cpu(std::move(z), std::move(mask), m);
}

bool same_bits(const std::vector<float>& a, const std::vector<float>& b)
{
    return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(float)) == 0;
}

// A rough surface with a fixed seed.
std::vector<float> rough(int nr, int nc, unsigned seed = 7)
{
    std::vector<float> z(static_cast<std::size_t>(nr) * nc);
    unsigned s = seed;
    for (auto& v : z)
    {
        s = s * 1103515245u + 12345u;
        v = 10.0f + static_cast<float>((s >> 8) % 1000) * 0.01f;
    }
    return z;
}

// Two units split down the middle column: kL west, kR east.
std::vector<float> two_units(int nr, int nc, float kL, float kR)
{
    std::vector<float> k(static_cast<std::size_t>(nr) * nc);
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c) k[static_cast<std::size_t>(r * nc + c)] = (c < nc / 2) ? kL : kR;
    return k;
}

double total(const std::vector<float>& z)
{
    double s = 0.0;
    for (float v : z) s += v;
    return s;
}

// -----------------------------------------------------------------------------
void test_uniform_equals_scalar()
{
    std::cout << "A uniform field equals the scalar diffusivity\n";
    const int nr = 17, nc = 23;
    const float kappa = 0.037f, dt = 55.0f;
    std::vector<std::uint8_t> mask(static_cast<std::size_t>(nr) * nc, 1u);
    mask[5 * nc + 7] = 0;
    mask[11 * nc + 15] = 0;
    std::vector<std::uint8_t> channel(mask.size(), 0u);
    for (int c = 3; c < 12; ++c) channel[static_cast<std::size_t>(9 * nc + c)] = 1;
    const std::vector<float> field(mask.size(), kappa);

    for (const std::string bc : {"oooo", "nnnn", "opop", "popo", "pppp", "onon"})
    {
        const auto dem = raster(nr, nc, 3.0, rough(nr, nc), mask);
        const auto a = compute_adi_hillslope_transport(dem, kappa, dt, bc, channel);
        const auto b = compute_adi_hillslope_transport(dem, 999.0f, dt, bc, channel, field);
        check(same_bits(a.get_data(), b.get_data()), "boundary " + bc + ": bit for bit");
    }
}

// -----------------------------------------------------------------------------
void test_two_cells_harmonic()
{
    std::cout << "Two cells: the face uses the harmonic mean\n";
    // One row of two cells, closed. The first half step is implicit east-west,
    //   (1 + g) a* - g b* = a0,  -g a* + (1 + g) b* = b0,
    // the second is explicit east-west (the columns have one cell each),
    //   a = a* + g (b* - a*).
    // With a0 = 1 and b0 = 0 that gives a = 1 / (1 + 2 g).
    const double h = 2.0, dt = 10.0, kP = 1.0, kE = 0.01;
    const auto dem = raster(1, 2, h, {1.0f, 0.0f});
    const auto out = compute_adi_hillslope_transport(
        dem, 0.0f, static_cast<float>(dt), "nnnn", {},
        {static_cast<float>(kP), static_cast<float>(kE)});
    const double kf = 2.0 * kP * kE / (kP + kE);
    const double g = kf * dt / (2.0 * h * h);
    const double a = 1.0 / (1.0 + 2.0 * g);
    check(std::fabs(out.get_data()[0] - a) < 1e-6 && std::fabs(out.get_data()[1] - (1.0 - a)) < 1e-6,
          "z_P = 1 / (1 + 2 g) with g from the harmonic mean");
    const double g_arith = 0.5 * (kP + kE) * dt / (2.0 * h * h);
    const double a_arith = 1.0 / (1.0 + 2.0 * g_arith);
    check(std::fabs(out.get_data()[0] - a_arith) > 1e-2, "and not the arithmetic mean");

    // The order of the two cells does not matter: the face is shared.
    const auto flipped = compute_adi_hillslope_transport(
        raster(1, 2, h, {0.0f, 1.0f}), 0.0f, static_cast<float>(dt), "nnnn", {},
        {static_cast<float>(kE), static_cast<float>(kP)});
    check(std::fabs(flipped.get_data()[1] - out.get_data()[0]) < 1e-6,
          "swapping the cells swaps the answer");
}

// -----------------------------------------------------------------------------
void test_conservation()
{
    std::cout << "Volume conservation in a closed domain\n";
    // A zero-mean surface, so float32 rounding of the sum stays small: the
    // scalar solver drifts by the same rounding on a surface at z ~ 15.
    const int nr = 30, nc = 40;
    std::vector<float> k = two_units(nr, nc, 0.5f, 0.005f);
    for (int r = 0; r < nr; r += 3) k[static_cast<std::size_t>(r * nc + 5)] = 2.0f;   // a third unit
    std::vector<float> z0 = rough(nr, nc);
    for (auto& v : z0) v -= 15.0f;
    const double v0 = total(z0);
    const double tol = 1e-6 * static_cast<double>(z0.size()) * 10.0;   // ~ n eps |z| per step, 10 steps
    for (const std::string bc : {"nnnn", "pppp", "pnpn", "npnp"})
    {
        auto dem = raster(nr, nc, 1.0, z0);
        for (int step = 0; step < 10; ++step)
            dem = compute_adi_hillslope_transport(dem, 0.0f, 20.0f, bc, {}, k);
        const double dv = total(dem.get_data()) - v0;
        double moved = 0.0;
        for (std::size_t i = 0; i < z0.size(); ++i) moved += std::fabs(dem.get_data()[i] - z0[i]);
        check(std::fabs(dv) < tol && moved > 100.0 * tol,
              bc + ", 100x contrast: volume change " + std::to_string(dv) + " (material moved " +
                  std::to_string(moved) + ")");
    }
}

// -----------------------------------------------------------------------------
void test_steady_contact()
{
    std::cout << "Steady state across a contact\n";
    // One row between fixed ends: z = 0 at the west edge, z = 10 at the east.
    // At steady state the flux kappa dz/dx is the same everywhere, so the slope
    // in each unit is inversely proportional to its diffusivity.
    const int nc = 41;
    std::vector<float> z(nc, 5.0f);
    z[0] = 0.0f;
    z[nc - 1] = 10.0f;
    const float kL = 1.0f, kR = 0.1f;
    auto dem = raster(1, nc, 1.0, z);
    const std::vector<float> k = two_units(1, nc, kL, kR);
    // kappa dt / h^2 <= 1, so there is no Crank-Nicolson ringing to wait out.
    for (int step = 0; step < 20000; ++step)
        dem = compute_adi_hillslope_transport(dem, 0.0f, 1.0f, "nono", {}, k);
    const auto& zs = dem.get_data();
    const double slope_left = zs[10] - zs[9];
    const double slope_right = zs[30] - zs[29];
    check(std::fabs(slope_right / slope_left - kL / kR) < 1e-3 * (kL / kR),
          "slope ratio = " + std::to_string(slope_right / slope_left) + " (expect " +
              std::to_string(kL / kR) + ")");
    bool linear = true;
    for (int c = 2; c < nc / 2 - 1; ++c)
        if (std::fabs((zs[c] - zs[c - 1]) - slope_left) > 1e-4 * slope_left) linear = false;
    check(linear, "linear within each unit");
}

// -----------------------------------------------------------------------------
void test_symmetry()
{
    std::cout << "Symmetry\n";
    const int nr = 20, nc = 26;
    const auto z = rough(nr, nc, 11);
    std::vector<float> k(z.size());
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
            k[static_cast<std::size_t>(r * nc + c)] = ((r / 4 + c / 5) % 2) ? 0.8f : 0.02f;

    auto mirror = [&](const std::vector<float>& v)
    {
        std::vector<float> m(v.size());
        for (int r = 0; r < nr; ++r)
            for (int c = 0; c < nc; ++c)
                m[static_cast<std::size_t>(r * nc + (nc - 1 - c))] = v[static_cast<std::size_t>(r * nc + c)];
        return m;
    };
    const auto a = compute_adi_hillslope_transport(raster(nr, nc, 1.0, z), 0.0f, 30.0f, "nnnn", {}, k);
    const auto b = compute_adi_hillslope_transport(raster(nr, nc, 1.0, mirror(z)), 0.0f, 30.0f,
                                                   "nnnn", {}, mirror(k));
    const auto bm = mirror(b.get_data());
    double worst = 0.0;
    for (std::size_t i = 0; i < bm.size(); ++i)
        worst = std::max(worst, static_cast<double>(std::fabs(bm[i] - a.get_data()[i])));
    check(worst < 1e-4, "mirroring east-west mirrors the answer (max diff " + std::to_string(worst) + ")");

    // Transposing swaps the order of the two sweeps, so the answers differ by
    // the ADI splitting error. On a smooth surface it is small, and relative to
    // the change in one step it falls about as dt^2 (checked as > dt^1.5).
    std::vector<float> bump(z.size());
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c)
        {
            const double x = c - 12.3, y = r - 8.7;
            bump[static_cast<std::size_t>(r * nc + c)] = static_cast<float>(10.0 * std::exp(-(x * x + y * y) / 30.0));
        }
    auto transpose = [&](const std::vector<float>& v)
    {
        std::vector<float> t(v.size());
        for (int r = 0; r < nr; ++r)
            for (int c = 0; c < nc; ++c)
                t[static_cast<std::size_t>(c * nr + r)] = v[static_cast<std::size_t>(r * nc + c)];
        return t;
    };
    auto relative_split = [&](float dt)
    {
        const auto a = compute_adi_hillslope_transport(raster(nr, nc, 1.0, bump), 0.0f, dt, "nnnn", {}, k);
        const auto t = compute_adi_hillslope_transport(raster(nc, nr, 1.0, transpose(bump)), 0.0f, dt,
                                                       "nnnn", {}, transpose(k));
        double diff = 0.0, change = 0.0;
        for (int r = 0; r < nr; ++r)
            for (int c = 0; c < nc; ++c)
            {
                const std::size_t i = static_cast<std::size_t>(r * nc + c);
                diff = std::max(diff, static_cast<double>(std::fabs(
                    t.get_data()[static_cast<std::size_t>(c * nr + r)] - a.get_data()[i])));
                change = std::max(change, static_cast<double>(std::fabs(a.get_data()[i] - bump[i])));
            }
        return diff / change;
    };
    const double e1 = relative_split(1.0f), e4 = relative_split(0.25f);
    check(e1 < 0.02, "transposing transposes the answer, dt = 1: relative difference " + std::to_string(e1));
    check(e4 < e1 / 8.0, "the difference is splitting error: falls about as dt^2 (" +
                              std::to_string(e4) + " at dt = 0.25)");
}

// -----------------------------------------------------------------------------
void test_stability()
{
    std::cout << "Stability\n";
    // The proof: one step multiplies ||(I - A_y) z|| by at most 1, for any dt and
    // any non-negative face diffusivities. (The plain max or L2 norm may grow a
    // little, with uniform kappa too.) Closed domain, unit cells, so the
    // north-south face between rows r and r+1 has gamma = kappa_f dt / 2.
    const int nr = 25, nc = 25;
    const float dt = 1000.0f;
    std::vector<float> z(static_cast<std::size_t>(nr) * nc);
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c) z[static_cast<std::size_t>(r * nc + c)] = ((r + c) % 2) ? 1.0f : -1.0f;
    const auto k = two_units(nr, nc, 10.0f, 0.01f);
    auto weighted = [&](const std::vector<float>& v)
    {
        double s2 = 0.0;
        for (int r = 0; r < nr; ++r)
            for (int c = 0; c < nc; ++c)
            {
                const std::size_t i = static_cast<std::size_t>(r * nc + c);
                double w = v[i];
                for (int dr : {-1, 1})
                {
                    const int q = r + dr;
                    if (q < 0 || q >= nr) continue;
                    const std::size_t j = static_cast<std::size_t>(q * nc + c);
                    const double kf = (k[i] == k[j]) ? k[i] : 2.0 * k[i] * k[j] / (k[i] + k[j]);
                    w -= kf * dt / 2.0 * (v[j] - v[i]);
                }
                s2 += w * w;
            }
        return std::sqrt(s2);
    };
    auto dem = raster(nr, nc, 1.0, z);
    double prev = weighted(z);
    const double first = prev;
    bool ok = true;
    for (int step = 0; step < 200; ++step)
    {
        dem = compute_adi_hillslope_transport(dem, 0.0f, dt, "nnnn", {}, k);
        const double now = weighted(dem.get_data());
        if (!std::isfinite(now) || now > prev * (1.0 + 1e-4)) ok = false;
        prev = now;
    }
    check(ok, "checkerboard, kappa dt / h^2 up to 1e4, 1000x contrast: ||(I - A_y) z|| never grows (" +
                  std::to_string(first) + " -> " + std::to_string(prev) + ")");
}

// -----------------------------------------------------------------------------
void test_refusals()
{
    std::cout << "Refusals\n";
    const auto dem = raster(3, 3, 1.0, rough(3, 3));
    check(throws_with([&] { (void)compute_adi_hillslope_transport(dem, 0.0f, 1.0f, "nnnn", {},
                                                                  std::vector<float>(4, 1.0f)); },
                      "kappa_field has 4 cells"),
          "a wrong-sized field is refused");
    std::vector<float> neg(9, 1.0f);
    neg[4] = -0.1f;
    check(throws_with([&] { (void)compute_adi_hillslope_transport(dem, 0.0f, 1.0f, "nnnn", {}, neg); },
                      "finite and >= 0"),
          "a negative diffusivity is refused");
    std::vector<float> nan(9, 1.0f);
    nan[2] = std::numeric_limits<float>::quiet_NaN();
    check(throws_with([&] { (void)compute_adi_hillslope_transport(dem, 0.0f, 1.0f, "nnnn", {}, nan); },
                      "finite and >= 0"),
          "a NaN diffusivity is refused");
    std::vector<std::uint8_t> mask(9, 1u);
    mask[2] = 0;
    check(!throws_with([&] { (void)compute_adi_hillslope_transport(raster(3, 3, 1.0, rough(3, 3), mask),
                                                                   0.0f, 1.0f, "nnnn", {}, nan); }, ""),
          "a NaN on a masked cell is never read");

    lsdtt_lem_options opts;
    opts.enable_d8_fluvial_erosion = false;
    opts.enable_uplift = false;
    opts.enable_hillslope_transport = true;
    opts.hillslope_transport_model = "linear_implicit";
    opts.hillslope_diffusivity_field.assign(9, 1.0f);
    check(throws_with([&] { (void)run_lem_step(dem, opts, {}); }, "needs the hillslope model adi"),
          "run_lem_step refuses a field for a model other than adi");
    opts.hillslope_transport_model = "adi";
    opts.hillslope_diffusivity_field.assign(5, 1.0f);
    check(throws_with([&] { (void)run_lem_step(dem, opts, {}); }, "hillslope_diffusivity_field has 5"),
          "run_lem_step refuses a wrong-sized field");

    // run_lem_step with a field reaches the solver: uniform field == scalar.
    opts.hillslope_diffusivity = 0.3f;
    opts.hillslope_diffusivity_field.clear();
    opts.boundary_conditions = "nnnn";
    opts.coupling_regime = hillslope_coupling_regime::coupled;
    const auto big = raster(12, 14, 1.0, rough(12, 14));
    const auto scalar = run_lem_step(big, opts, {}).first;
    opts.hillslope_diffusivity_field.assign(12 * 14, 0.3f);
    const auto field = run_lem_step(big, opts, {}).first;
    check(same_bits(scalar.get_data(), field.get_data()),
          "run_lem_step: a uniform field equals the scalar bit for bit");
}
} // namespace

int main()
{
    test_uniform_equals_scalar();
    test_two_cells_harmonic();
    test_conservation();
    test_steady_contact();
    test_symmetry();
    test_stability();
    test_refusals();
    std::cout << "\n" << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}
