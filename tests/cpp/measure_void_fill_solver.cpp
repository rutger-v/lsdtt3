// measure_void_fill_solver.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Large-void solver measurement for fill_voids (delta_surface): CG iterations,
// final relative residual, max |fill - truth| and wall time against void
// diameter, for the float and double CG instances, with the restart every 50
// iterations and without. REPORTED, NEVER ASSERTED: the program fails only if
// it cannot run.
//
// The test world: an interior disc void of diameter D pixels, centred in a
// grid of D + 2 * 12 cells at 10 m. Primary = tilted plane. Secondary =
// primary + delta, with
//     delta = a*c + b*r + A * (x^2 - y^2 + x*y) / R^2     (x, y from the centre)
// The quadratic term is a long-wavelength, smooth variation (amplitude A over
// the void radius R) that is EXACTLY harmonic under the 8-neighbour operator
// (sum of dx^2 = sum of dy^2 = 6, sum of dx*dy = 0), as is the linear part. So
// the discrete solution equals delta and max |fill - truth| measures solver
// error plus float rounding of the secondary and the fill, not interpolation
// error. Ring 0 and no outlier cut keep the rim delta exact; two rows per
// diameter also run ring 2, without the outlier cut (ring-median bias only)
// and with the default 3-MAD cut (the "rejected" column counts rim cells cut).
//
// The elevation Laplacian of fill_interior_nodata (double CG, no restart since
// 2026-12-06; it was float, restart 50, which stalled at D = 1000 px) is
// run on the same primary voids for comparison.
//
// Timings are from whatever machine runs this; on a laptop they are thermally
// limited and only comparable within one run.
//
// Usage:
//   lsdtt-measure-void-fill-solver [--diameters 100,250,500] [--no-elevation]
//                                  [--configs d0,d50,f0,f50,ring2,ring2cut]
//                                  [--no-scaling]
// configs: d = double, f = float CG instance; 0 = no restart, 50 = restart
// every 50 iterations; ring2 / ring2cut = double, no restart, ring 2 without /
// with the 3-MAD outlier cut. Default: all of them.
// Default diameters: 100,250,500,1000 (the heavy ctest). Larger voids by hand.
// -----------------------------------------------------------------------------

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include <sys/resource.h>

#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_nodata_filling_cpu.hpp"

using namespace lsdtt;

namespace {

constexpr double k_cell   = 10.0;
constexpr int    k_margin = 12;

struct world
{
    int n = 0;
    std::vector<float>   truth;
    std::vector<uint8_t> is_void;
    lsdtt_raster_cpu     primary;
    lsdtt_raster_cpu     secondary;
    std::int64_t         n_void = 0;
};

lsdtt_raster_meta make_meta(int n)
{
    lsdtt_raster_meta m;
    m.n_rows        = n;
    m.n_cols        = n;
    m.cell_size     = k_cell;
    m.x_min         = 500000.0;
    m.y_min         = 4100000.0;
    m.no_data_value = -9999.0;
    return m;
}

// delta_scale multiplies the varying part of delta (the constant 6 m is kept).
world make_world(int diameter, double delta_scale)
{
    world w;
    w.n = diameter + 2 * k_margin;
    const int    n  = w.n;
    const double c0 = 0.5 * (n - 1), R = 0.5 * diameter;
    const std::size_t nn = static_cast<std::size_t>(n) * n;
    w.truth.resize(nn);
    w.is_void.assign(nn, 0);
    std::vector<float> s(nn);
    std::vector<uint8_t> pmask(nn, 1), smask(nn, 1);
    std::vector<float> p(nn);
    const double a = 0.02, b = -0.015, A = 3.0;   // m per pixel, m per pixel, m
    for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c)
        {
            const std::size_t i = static_cast<std::size_t>(r) * n + c;
            const double x = c - c0, y = r - c0;
            const double z = 300.0 + 0.004 * c * k_cell + 0.003 * r * k_cell;
            const double d = 6.0 + delta_scale * (a * c + b * r + A * (x * x - y * y + x * y) / (R * R));
            w.truth[i] = static_cast<float>(z);
            s[i]       = static_cast<float>(z + d);
            p[i]       = w.truth[i];
            if (x * x + y * y <= R * R)
            {
                w.is_void[i] = 1;
                p[i]         = -9999.0f;
                pmask[i]     = 0;
                ++w.n_void;
            }
        }
    w.primary   = lsdtt_raster_cpu(std::move(p), std::move(pmask), make_meta(n));
    w.secondary = lsdtt_raster_cpu(std::move(s), std::move(smask), make_meta(n));
    return w;
}

double max_err(const lsdtt_raster_cpu& filled, const world& w)
{
    double e = 0.0;
    for (std::size_t i = 0; i < w.truth.size(); ++i)
        if (w.is_void[i])
            e = std::max(e, std::abs(static_cast<double>(filled.get_data()[i]) - w.truth[i]));
    return e;
}

double peak_rss_mb()
{
    rusage u{};
    getrusage(RUSAGE_SELF, &u);
    return u.ru_maxrss / 1024.0;   // Linux: kB
}

struct row
{
    int         diameter;
    std::int64_t n_void;
    std::string config;
    int         ring;
    double      scale;
    int         iterations;
    double      residual;
    double      error;
    double      seconds;
    bool        hit_max;
    std::int64_t rejected;
};

std::vector<row> g_rows;

double seconds_since(std::chrono::steady_clock::time_point t0)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

void run_delta(const world& w, int diameter, bool use_double, int restart, int ring,
               double scale, const std::string& config, double mads = 0.0)
{
    lsdtt_void_fill_options o;
    o.method                         = "delta_surface";
    o.delta_ring_pixels              = ring;
    o.delta_outlier_mads             = mads;
    o.n_threads                      = 1;
    o.solver_detail.use_double       = use_double;
    o.solver_detail.restart_interval = restart;
    const auto t0 = std::chrono::steady_clock::now();
    const lsdtt_void_fill_result res = fill_voids(w.primary, &w.secondary, nullptr, nullptr, o);
    const double dt = seconds_since(t0);
    g_rows.push_back({diameter, w.n_void, config, ring, scale, res.solver_iterations,
                      res.solver_residual, max_err(res.filled, w), dt,
                      res.solver_iterations >= o.max_iter, res.n_rim_rejected});
    std::cerr << "  " << config << " ring " << ring << ": " << res.summary << "\n";
}

void run_elevation(const world& w, int diameter)
{
    // fill_interior_nodata through fill_voids(laplacian), which is bitwise the
    // same and reports the iterations.
    lsdtt_void_fill_options o;
    o.method    = "laplacian";
    o.n_threads = 1;
    const auto t0 = std::chrono::steady_clock::now();
    const lsdtt_void_fill_result res = fill_voids(w.primary, nullptr, nullptr, nullptr, o);
    const double dt = seconds_since(t0);
    g_rows.push_back({diameter, w.n_void, "elevation double r0", -1, 1.0, res.solver_iterations,
                      res.solver_residual, max_err(res.filled, w), dt,
                      res.solver_iterations >= o.max_iter, 0});
}

std::vector<int> parse_list(const std::string& s)
{
    std::vector<int> v;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, ',')) if (!item.empty()) v.push_back(std::stoi(item));
    return v;
}

} // namespace

int main(int argc, char** argv)
{
    std::vector<int> diameters = {100, 250, 500, 1000};
    bool elevation = true, scaling = true;
    std::string configs = "d0,d50,f0,f50,ring2,ring2cut";
    for (int i = 1; i < argc; ++i)
    {
        const std::string a = argv[i];
        if (a == "--diameters" && i + 1 < argc) diameters = parse_list(argv[++i]);
        else if (a == "--no-elevation") elevation = false;
        else if (a == "--no-scaling") scaling = false;
        else if (a == "--configs" && i + 1 < argc) configs = "," + std::string(argv[++i]) + ",";
        else
        {
            std::cerr << "unknown argument " << a << "\n";
            return 2;
        }
    }

    for (int d : diameters)
    {
        const world w = make_world(d, 1.0);
        std::cerr << "diameter " << d << ": " << w.n_void << " void cells, grid " << w.n << "^2\n";
        const std::string cf = "," + configs + ",";
        auto want = [&](const char* k) { return cf.find(std::string(",") + k + ",") != std::string::npos; };
        if (want("d0"))       run_delta(w, d, true, 0, 0, 1.0, "delta double r0");
        if (want("d50"))      run_delta(w, d, true, 50, 0, 1.0, "delta double r50");
        if (want("f0"))       run_delta(w, d, false, 0, 0, 1.0, "delta float r0");
        if (want("f50"))      run_delta(w, d, false, 50, 0, 1.0, "delta float r50");
        if (want("ring2"))    run_delta(w, d, true, 0, 2, 1.0, "delta double r0 ring2");
        if (want("ring2cut")) run_delta(w, d, true, 0, 2, 1.0, "delta double r0 ring2 3MAD", 3.0);
        if (elevation) run_elevation(w, d);
    }

    // Tolerance scaling: the varying part of delta x 1, 10, 100 on one void.
    if (scaling)
    {
        const int d = 250;
        for (double sc : {1.0, 10.0, 100.0})
        {
            const world w = make_world(d, sc);
            run_delta(w, d, true, 0, 0, sc, "delta double r0");
        }
    }

    std::cout << "\nVOID FILL SOLVER MEASUREMENT (timings: this machine, single thread; "
                 "laptop timings are thermally limited)\n";
    std::cout << "tolerance 1e-6, max_iter 10000; error = max |fill - truth| over the void (m); "
                 "ring -1 = elevation Laplacian; outlier cut off unless the config says 3MAD\n";
    std::cout << std::left << std::setw(9) << "diameter" << std::setw(11) << "n_void"
              << std::setw(28) << "config" << std::setw(6) << "ring" << std::setw(7) << "scale"
              << std::setw(8) << "iter" << std::setw(13) << "rel_resid" << std::setw(13) << "max_err_m"
              << std::setw(10) << "seconds" << std::setw(9) << "rejected" << "max_iter_hit\n";
    for (const row& r : g_rows)
    {
        std::cout << std::left << std::setw(9) << r.diameter << std::setw(11) << r.n_void
                  << std::setw(28) << r.config << std::setw(6) << r.ring << std::setw(7) << r.scale
                  << std::setw(8) << r.iterations << std::setw(13) << std::setprecision(4) << r.residual
                  << std::setw(13) << std::setprecision(4) << r.error
                  << std::setw(10) << std::setprecision(4) << r.seconds
                  << std::setw(9) << r.rejected
                  << (r.hit_max ? "yes" : "no") << "\n";
    }
    std::cout << "peak RSS " << peak_rss_mb() << " MB\n";
    return 0;
}
