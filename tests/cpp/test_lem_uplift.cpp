// test_lem_uplift.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Uplift in run_lem_step: its place in the step (uplift acts during the implicit
// incision) and per-pixel uplift rates.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "lsdtt_lem_cpu.hpp"
#include "lsdtt_lem_parameter_rasters_cpu.hpp"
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

bool same_bits(const lsdtt_raster_cpu& a, const lsdtt_raster_cpu& b)
{
    return a.get_data().size() == b.get_data().size() &&
           std::memcmp(a.get_data().data(), b.get_data().data(),
                       a.get_data().size() * sizeof(float)) == 0;
}

// A one-row river draining west to the fixed pixel 0. The area of pixel c is
// (N - c) cells, so every quantity is known in closed form.
constexpr int N = 60;
constexpr double DX = 20.0;
constexpr float KR = 2e-4f, Z0 = 100.0f;
double area(int c) { return (N - c) * DX * DX; }

lsdtt_raster_cpu river()
{
    std::vector<float> z(N);
    for (int c = 0; c < N; ++c) z[static_cast<std::size_t>(c)] = Z0 + 0.2f * c;
    return raster(1, N, DX, z);
}

// The same river repeated on ROWS rows, periodic north-south, for D-infinity,
// whose facets need neighbouring rows. Flow is straight west, so the areas are
// those of the one-row river.
constexpr int ROWS = 5;
std::vector<float> on_rows(const std::vector<float>& row)
{
    std::vector<float> out;
    for (int r = 0; r < ROWS; ++r) out.insert(out.end(), row.begin(), row.end());
    return out;
}

// The D-inf kernel prints a line per call.
struct quiet
{
    std::ostringstream sink;
    std::streambuf* old = std::cout.rdbuf(sink.rdbuf());
    ~quiet() { std::cout.rdbuf(old); }
};

lsdtt_lem_options river_options(float dt, float n, float U)
{
    lsdtt_lem_options o;
    o.timestep = dt;
    o.erodibility = KR;
    o.m_exponent = 0.5f;
    o.n_exponent = n;
    o.uplift_rate = U;
    o.divide_area_by_dx = false;
    o.boundary_conditions = "nnnb";
    o.n_threads = 1;
    return o;
}

template <class F> bool throws(F f)
{
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}
} // namespace

int main()
{
    const std::vector<std::int64_t> outlet{0};

    std::cout << "-- U1: uplift acts during the implicit incision --\n";
    for (float n : {1.0f, 2.0f})
    {
        const float dt = 1000.0f, U = 5e-4f;
        const lsdtt_raster_cpu z0 = river();
        lsdtt_lem_options o = river_options(dt, n, U);
        // m = 0.5, n = 2 erodes more slowly: raise K so that erosion is significant
        o.erodibility = n == 1.0f ? KR : 20 * KR;
        const lsdtt_raster_cpu z1 = run_lem_step(z0, o, outlet).first;
        double worst = 0.0, erosion = 0.0;
        for (int c = 1; c < N; ++c)
        {
            const double za = z0.get_data()[c], zb = z1.get_data()[c], zr = z1.get_data()[c - 1];
            const double E = o.erodibility * std::sqrt(area(c)) * std::pow((zb - zr) / DX, n);
            worst = std::max(worst, std::fabs((zb - za) / dt - (U - E)) / U);
            erosion = std::max(erosion, E / U);
        }
        check(worst < 1e-3, "n = " + std::to_string(n) + ": (z1-z0)/dt = U - K A^m S^n on every "
              "pixel (worst residual " + std::to_string(worst) + " U)");
        check(erosion > 0.5, "and erosion is not negligible (" + std::to_string(erosion) + " U)");
    }

    std::cout << "-- U2: steady profile is exact above a fixed base level, whatever dt --\n";
    for (float dt : {100.0f, 1000.0f})
    {
        const float U = 5e-4f;
        lsdtt_raster_cpu z = river();
        const lsdtt_lem_options o = river_options(dt, 1.0f, U);
        for (int i = 0; i < static_cast<int>(2e6f / dt); ++i) z = run_lem_step(z, o, outlet).first;
        double exact = Z0, worst = 0.0;
        for (int c = 1; c < N; ++c)
        {
            exact += DX * U / (KR * std::sqrt(area(c)));
            worst = std::max(worst, std::fabs(z.get_data()[c] - exact));
        }
        check(worst < 0.005, "dt " + std::to_string(dt) + ": max error " + std::to_string(worst)
              + " m (U dt = " + std::to_string(U * dt) + " m)");
    }

    std::cout << "-- U3: steady profile with a step in uplift --\n";
    for (bool dinf : {false, true})
    {
        // Detachment-limited: K A^m S = U locally, whatever the uplift upstream.
        lsdtt_lem_options o = river_options(1000.0f, 1.0f, 99.0f);  // scalar must be ignored
        o.enable_d8_fluvial_erosion = !dinf;
        o.enable_dinf_fluvial_erosion = dinf;
        o.uplift_field.assign(N, 2e-4f);
        for (int c = 25; c < N; ++c) o.uplift_field[static_cast<std::size_t>(c)] = 8e-4f;
        const std::vector<float> U = o.uplift_field;
        lsdtt_raster_cpu z = river();
        std::vector<std::int64_t> fixed = outlet;
        int row = 0;
        if (dinf)
        {
            z = raster(ROWS, N, DX, on_rows(river().get_data()));
            o.uplift_field = on_rows(U);
            o.boundary_conditions = "pnpb";
            fixed.clear();
            for (int r = 0; r < ROWS; ++r) fixed.push_back(static_cast<std::int64_t>(r) * N);
            row = ROWS / 2;
        }
        o.compute_erosion_rate_field = true;
        lsdtt_lem_step_stats st;
        {
            quiet q;
            for (int i = 0; i < 2000; ++i)
            {
                auto r = run_lem_step(z, o, fixed);
                z = std::move(r.first);
                st = std::move(r.second);
            }
        }
        double exact = Z0, worst = 0.0, e = 0.0;
        for (int c = 1; c < N; ++c)
        {
            const std::size_t i = static_cast<std::size_t>(row) * N + c;
            const double u = U[static_cast<std::size_t>(c)];
            exact += DX * u / (KR * std::sqrt(area(c)));
            worst = std::max(worst, std::fabs(z.get_data()[i] - exact));
            e = std::max(e, std::fabs(st.erosion_rate[i] / u - 1.0));
        }
        check(worst < 0.005, std::string(dinf ? "D-inf" : "D8") + ": max error "
              + std::to_string(worst) + " m");
        check(e < 0.02, "the erosion rate map equals the LOCAL uplift (worst "
              + std::to_string(e) + ")");
    }

    std::cout << "-- U4: a uniform field is the scalar, bit for bit --\n";
    {
        std::vector<float> z(31 * 27);
        for (int r = 0; r < 31; ++r)
            for (int c = 0; c < 27; ++c)
                z[static_cast<std::size_t>(r) * 27 + c] = static_cast<float>(
                    0.3 * std::min({r, c, 30 - r, 26 - c}) + 0.2 * std::sin(1.7 * r + 2.3 * c));
        const lsdtt_raster_cpu dem = raster(31, 27, 10.0, z);
        for (const std::string model : {"none", "cidre", "linear", "roering_implicit", "roering_explicit_fv"})
            for (bool dinf : {false, true})
            {
                lsdtt_lem_options a;
                a.enable_d8_fluvial_erosion = !dinf;
                a.enable_dinf_fluvial_erosion = dinf;
                a.enable_hillslope_transport = model != "none";
                if (model != "none") a.hillslope_transport_model = model;
                a.enable_nonlinear_hillslopes = model == "roering_explicit_fv" || model == "roering_implicit";
                a.critical_hillslope_slope = 0.8f;
                a.incision_threshold_area = 100.0f;
                a.n_threads = 1;
                lsdtt_lem_options b = a;
                b.uplift_field.assign(z.size(), a.uplift_rate);
                b.uplift_rate = 7.0f;
                const auto flats = build_boundary_flats(dem, "oooo");
                lsdtt_raster_cpu za = dem, zb = dem;
                {
                    quiet q;
                    for (int i = 0; i < 4; ++i)
                    {
                        za = run_lem_step(za, a, flats).first;
                        zb = run_lem_step(zb, b, flats).first;
                    }
                }
                check(same_bits(za, zb) && !same_bits(za, dem),
                      model + (dinf ? ", D-inf" : ", D8"));
            }
    }

    std::cout << "-- U5: fixed pixels, base-level fall, subsidence, uplift off --\n";
    {
        lsdtt_lem_options o = river_options(100.0f, 1.0f, 0.0f);
        o.enable_d8_fluvial_erosion = false;
        o.uplift_field.assign(N, 1e-3f);
        o.uplift_field[10] = -2e-3f;
        o.uplift_field[11] = 0.0f;
        const lsdtt_raster_cpu z0 = river();
        lsdtt_raster_cpu z1 = run_lem_step(z0, o, outlet).first;
        auto moved = [&](const lsdtt_raster_cpu& z, int c)
        { return static_cast<double>(z.get_data()[c]) - z0.get_data()[c]; };
        check(moved(z1, 0) == 0.0, "the fixed pixel is not uplifted");
        check(std::fabs(moved(z1, 5) - 0.1) < 2e-5, "an uplifted pixel rises by U dt");
        check(std::fabs(moved(z1, 10) + 0.2) < 2e-5, "a subsiding pixel falls by |U| dt");
        check(moved(z1, 11) == 0.0, "zero uplift leaves a pixel alone");
        o.enable_uplift = false;
        check(same_bits(run_lem_step(z0, o, outlet).first, z0), "enable_uplift: false ignores the field");

        // The incision must see the base level the step ENDS with.
        lsdtt_lem_options f = river_options(1000.0f, 1.0f, 0.0f);
        f.baselevel_fall_rate = 1e-3f;
        const lsdtt_raster_cpu zf = run_lem_step(z0, f, outlet).first;
        check(std::fabs(moved(zf, 0) + 1.0) < 2e-5, "base level falls by fall_rate dt");
        double worst = 0.0;
        for (int c = 1; c < N; ++c)
        {
            const double E = KR * std::sqrt(area(c)) * (zf.get_data()[c] - zf.get_data()[c - 1]) / DX;
            worst = std::max(worst, std::fabs(moved(zf, c) / 1000.0 + E));
        }
        check(worst < 1e-6, "incision is implicit in the fallen base level (worst "
              + std::to_string(worst * 1e6) + "e-6 m/yr)");
    }

    std::cout << "-- U6: validation and scaling --\n";
    {
        std::vector<std::uint8_t> mask(6, 1u);
        mask[5] = 0;
        const lsdtt_raster_cpu dem = raster(2, 3, 10.0, std::vector<float>(6, 1.0f), mask);
        const float nan = std::numeric_limits<float>::quiet_NaN();
        std::vector<float> u{1e-4f, 2e-4f, 0.0f, -1e-4f, 3e-4f, nan};
        const lsdtt_lem_uplift_field f = validate_lem_uplift_values(u, {}, dem);
        check(f.n_valid == 5 && f.n_negative == 1 && f.values[5] == 0.0f, "a NaN on DEM nodata is ignored");
        check(std::fabs(f.mean_value - 1e-4) < 1e-10 && f.max_value == 3e-4f, "range and mean");
        check(f.warnings.size() == 1 && f.warnings[0].find("subside") != std::string::npos,
              "subsidence is allowed, with a warning");
        std::vector<float> bad = u;
        bad[2] = nan;
        check(throws([&] { validate_lem_uplift_values(bad, {}, dem); }), "NaN on a valid pixel is refused");
        check(throws([&] { validate_lem_uplift_values(u, {1, 1, 0, 1, 1, 0}, dem); }),
              "nodata on a valid pixel is refused");
        check(throws([&] { validate_lem_uplift_values({1e-4f}, {}, dem); }), "a wrong size is refused");
        u[0] = 0.5f;
        bool units = false;
        for (const auto& w : validate_lem_uplift_values(u, {}, dem).warnings)
            units = units || w.find("mm/yr") != std::string::npos;
        check(units, "rates above 0.1 m/yr draw a units warning");

        lsdtt_lem_options o;
        o.uplift_field = bad;
        check(throws([&] { run_lem_step(dem, o, {}); }), "run_lem_step refuses NaN");
        o.uplift_field = {1e-4f};
        check(throws([&] { run_lem_step(dem, o, {}); }), "run_lem_step refuses a wrong size");

        std::vector<float> out;
        scale_lem_uplift_field({1e-4f, -2e-4f}, 1e-4f, 3e-4f, out);
        check(std::fabs(out[0] - 3e-4f) < 1e-10f && std::fabs(out[1] + 6e-4f) < 1e-10f, "scaling");
        scale_lem_uplift_field({1e-4f}, 1e-4f, 0.0f, out);
        check(out[0] == 0.0f, "a forcing rate of zero switches uplift off");
        scale_lem_uplift_field({1.2345e-4f}, 1e-4f, 1e-4f, out);
        check(out[0] == 1.2345e-4f, "a factor of one changes no bits");
        check(throws([&] { scale_lem_uplift_field({1e-4f}, 0.0f, 1e-4f, out); }), "a zero reference is refused");
    }

    std::cout << "\n" << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}
