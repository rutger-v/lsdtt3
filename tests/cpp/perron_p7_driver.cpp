// perron_p7_driver.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

// =============================================================================
// P7: matched-accuracy efficiency and step limits, Newton-Roering vs explicit finite-volume.
//
// How to run it: docs/developer_notes/benchmarking_lem_algorithms.md
//
// Every diagnostic is gathered here from the public solver APIs. The laptop profile (default on WSL) enforces
// a wall-clock budget and indirect thermal safeguards: a canary kernel, a 50%
// duty cycle, a load check and single-threaded, interleaved repeats.
//
// usage: lsdtt-perron-p7 <out_dir> [options]   (see --help)
// =============================================================================

#include "perron_fixtures.hpp"

#include "../../src/cpu/lsdtt_hillslope_explicit_fv_cpu.hpp"
#include "../../src/cpu/lsdtt_hillslope_implicit_cpu.hpp"
#include "../../src/cpu/lsdtt_hillslope_newton_cpu.hpp"
#include "../../src/cpu/lsdtt_hillslope_operator_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace fs = std::filesystem;
using namespace perron;

namespace
{
using clock_type = std::chrono::steady_clock;
constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

double since(clock_type::time_point t)
{
    return std::chrono::duration<double>(clock_type::now() - t).count();
}

// -----------------------------------------------------------------------------
// Configuration
// -----------------------------------------------------------------------------
struct config
{
    fs::path out_dir;
    std::string profile;                       // "laptop" | "server"
    bool on_wsl = false;
    std::vector<std::string> problems{"P1", "P2"};
    std::vector<std::string> cases{"T", "E", "S"};
    std::vector<int> grids;
    std::set<std::string> arms{"N_fixed", "N_adapt", "C99", "C85", "I_trbdf2"};
    int repeats = 0;
    double budget_s = 0.0;                     // <= 0: no budget
    bool dry_run = false;
    bool smoke = false;
    double interval = 250000.0;                // yr, cases T and E
    // Case S is shorter: at 250 kyr P1 has already reached its 2U steady state, so
    // S would not measure a transient.
    double interval_S = 25000.0;
    std::vector<double> newton_dts{31.25, 100, 312.5, 1000, 3125, 10000, 31250, 125000, 250000};
    std::vector<double> dz_targets{0.01, 0.03, 0.1, 0.3, 1.0};
    std::vector<double> cfls{0.9, 0.5, 0.25, 0.1};
    // TR-BDF2 runs under its own PI controller; the sweep is over its local-error
    // tolerance (m). Fixed-dt TR-BDF2 with the controller disabled went
    // super-critical in the first run.
    std::vector<double> trbdf2_tols{1e-2, 1e-3, 1e-4};
    int trbdf2_max_grid = 25;
    // Reference: explicit finite-volume Richardson 2 z(c) - z(2c), self-checked against
    // 2 z(2c) - z(4c). Explicit finite-volume error is first order in CFL (measured).
    double ref_cfl = 0.025;
    bool thermal = true;                       // canary cooldown + duty cycle + load check
    std::string tag;
};

bool contains_ci(const std::string& s, const std::string& needle)
{
    std::string a = s, b = needle;
    std::transform(a.begin(), a.end(), a.begin(), ::tolower);
    std::transform(b.begin(), b.end(), b.begin(), ::tolower);
    return a.find(b) != std::string::npos;
}

bool detect_wsl()
{
    std::ifstream in("/proc/sys/kernel/osrelease");
    std::string s; std::getline(in, s);
    return contains_ci(s, "microsoft");
}

std::vector<std::string> split(const std::string& s, char sep)
{
    std::vector<std::string> out; std::stringstream ss(s); std::string item;
    while (std::getline(ss, item, sep)) if (!item.empty()) out.push_back(item);
    return out;
}

void usage()
{
    std::cout <<
        "usage: lsdtt-perron-p7 <out_dir> [options]\n"
        "  --profile laptop|server   default: laptop on WSL, server otherwise\n"
        "  --force-server            allow --profile server on WSL\n"
        "  --problem P1|P2|all       default all\n"
        "  --case T|E|S|all          default all (comma lists accepted)\n"
        "  --grids 25,50             default: laptop 25,50; server 25,50,100,150\n"
        "  --arms N_fixed,N_adapt,C99,C85,I_trbdf2\n"
        "  --repeats N               default: laptop 3, server 5\n"
        "  --budget-min M            default: laptop 20, server none\n"
        "  --dry-run                 preflight only; print the run list with predicted times\n"
        "  --smoke                   25^2, T case, 10 kyr, two settings per arm, one repeat\n";
}

config parse(int argc, char** argv)
{
    config c;
    if (argc < 2 || std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")
    { usage(); std::exit(argc < 2 ? 2 : 0); }
    c.out_dir = argv[1];
    c.on_wsl = detect_wsl();
    std::string profile, grids, arms, problems, cases;
    int repeats = -1; double budget = -1.0; bool force_server = false;
    for (int i = 2; i < argc; ++i)
    {
        const std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
            return argv[++i];
        };
        if (a == "--profile") profile = next();
        else if (a == "--force-server") force_server = true;
        else if (a == "--problem") problems = next();
        else if (a == "--case") cases = next();
        else if (a == "--grids") grids = next();
        else if (a == "--arms") arms = next();
        else if (a == "--repeats") repeats = std::stoi(next());
        else if (a == "--budget-min") budget = 60.0 * std::stod(next());
        else if (a == "--dry-run") c.dry_run = true;
        else if (a == "--smoke") c.smoke = true;
        else if (a == "--help" || a == "-h") { usage(); std::exit(0); }
        else throw std::invalid_argument("unknown option " + a);
    }
    if (profile.empty()) profile = c.on_wsl ? "laptop" : "server";
    if (profile != "laptop" && profile != "server")
        throw std::invalid_argument("--profile must be laptop or server");
    if (profile == "server" && c.on_wsl && !force_server)
        throw std::invalid_argument("this is WSL: --profile server needs --force-server");
    c.profile = profile;

    const bool laptop = profile == "laptop";
    c.grids = laptop ? std::vector<int>{25, 50} : std::vector<int>{25, 50, 100, 150};
    c.repeats = laptop ? 3 : 5;
    c.budget_s = laptop ? 20.0 * 60.0 : 0.0;
    c.thermal = laptop;
    c.ref_cfl = laptop ? 0.025 : 0.0125;
    c.trbdf2_max_grid = laptop ? 25 : 100;

    if (!problems.empty() && problems != "all") c.problems = split(problems, ',');
    if (!cases.empty() && cases != "all") c.cases = split(cases, ',');
    if (!grids.empty()) { c.grids.clear(); for (auto& g : split(grids, ',')) c.grids.push_back(std::stoi(g)); }
    if (!arms.empty()) { c.arms.clear(); for (auto& a : split(arms, ',')) c.arms.insert(a); }
    if (repeats > 0) c.repeats = repeats;
    if (budget >= 0.0) c.budget_s = budget;

    for (const auto& p : c.problems) if (p != "P1" && p != "P2") throw std::invalid_argument("bad problem " + p);
    for (const auto& k : c.cases) if (k != "T" && k != "E" && k != "S") throw std::invalid_argument("bad case " + k);
    for (const auto& a : c.arms)
        if (a != "N_fixed" && a != "N_adapt" && a != "C99" && a != "C85" && a != "I_trbdf2")
            throw std::invalid_argument("bad arm " + a);
    if (laptop)
        for (int g : c.grids)
            if (g > 50) throw std::invalid_argument("grids above 50 are server-only");

    if (c.smoke)
    {
        c.grids = {25}; c.cases = {"T"}; c.repeats = 1; c.interval = 10000.0; c.interval_S = 10000.0;
        c.newton_dts = {1000, 10000}; c.dz_targets = {0.1, 1.0}; c.cfls = {0.9, 0.5};
        c.trbdf2_tols = {1e-2, 1e-3}; c.thermal = false;
    }

    std::ostringstream tag;
    tag << c.profile << (c.smoke ? "_smoke" : "") << "__";
    for (std::size_t i = 0; i < c.problems.size(); ++i) tag << (i ? "-" : "") << c.problems[i];
    tag << "_";
    for (std::size_t i = 0; i < c.cases.size(); ++i) tag << c.cases[i];
    tag << "_n";
    for (std::size_t i = 0; i < c.grids.size(); ++i) tag << (i ? "-" : "") << c.grids[i];
    c.tag = tag.str();
    return c;
}

// -----------------------------------------------------------------------------
// Budget and thermal safeguards
// -----------------------------------------------------------------------------
struct guard
{
    const config& cfg;
    clock_type::time_point start = clock_type::now();
    double canary_baseline = NaN;
    double last_canary = NaN;
    clock_type::time_point last_canary_time = clock_type::now();

    explicit guard(const config& c) : cfg(c) {}

    double elapsed() const { return since(start); }
    double remaining() const
    {
        return cfg.budget_s > 0.0 ? cfg.budget_s - elapsed() : std::numeric_limits<double>::infinity();
    }
    bool fits(double predicted_s) const { return predicted_s <= remaining(); }

    void sleep(double s) const
    {
        if (s > 0.0) std::this_thread::sleep_for(std::chrono::duration<double>(s));
    }

    // A fixed deterministic explicit finite-volume kernel (P2 50^2, C99, 3000 substeps).
    static double canary_once()
    {
        static const fixture f = make_p2(50);
        lsdtt::lsdtt_hillslope_explicit_fv_options o;
        o.D = K; o.U = f.source; o.Sc = SC; o.r_match = 0.99; o.cfl_safety = 0.9;
        o.boundary_conditions = f.bc; o.max_substeps = 3000; o.n_threads = 1;
        const auto dem = to_raster(f.nr, f.nc, f.h, f.initial);
        lsdtt::lsdtt_hillslope_explicit_fv_workspace ws;
        const auto t = clock_type::now();
        (void)lsdtt::compute_hillslope_explicit_fv_transport(dem, f.fixed, 1.0e12, o, &ws);
        return since(t);
    }

    static double load1()
    {
        std::ifstream in("/proc/loadavg"); double l = NaN; in >> l; return l;
    }

    void baseline()
    {
        if (cfg.thermal)
        {
            const double l = load1();
            if (l > 1.5)
            {
                std::cout << "load average " << l << " > 1.5: waiting up to 2 min\n";
                for (int k = 0; k < 12 && load1() > 1.5; ++k) sleep(10.0);
                if (load1() > 1.5) std::cout << "WARNING: load still " << load1() << "; timings may be contaminated\n";
            }
        }
        std::vector<double> t;
        for (int k = 0; k < 3; ++k) t.push_back(canary_once());
        std::sort(t.begin(), t.end());
        canary_baseline = t[1];
        last_canary = canary_baseline;
        last_canary_time = clock_type::now();
        std::cout << "canary baseline " << canary_baseline << " s\n";
    }

    // Before a timed run. Runs the canary when the run is long enough to matter
    // or at least every 30 s; on the laptop a slow canary triggers cooldowns.
    // Returns {canary_s, thermal_flag}.
    std::pair<double, int> before_run(double predicted_s)
    {
        if (!(predicted_s > 1.0) && since(last_canary_time) < 30.0) return {last_canary, 0};
        double c = canary_once();
        int retries = 0;
        while (cfg.thermal && c > 1.15 * canary_baseline && retries < 4)
        {
            std::cout << "  canary " << c << " s > 1.15 x baseline: cooling 30 s\n";
            sleep(30.0); c = canary_once(); ++retries;
        }
        last_canary = c; last_canary_time = clock_type::now();
        return {c, c > 1.15 * canary_baseline ? 1 : 0};
    }

    void after_run(double elapsed_s) const
    {
        if (cfg.thermal) sleep(std::min(elapsed_s, 60.0));
    }
};

// -----------------------------------------------------------------------------
// Problem setup
// -----------------------------------------------------------------------------
fixture make_fixture(const std::string& p, int n)
{
    return p == "P1" ? make_p1(n) : make_p2(n);
}

// Evolving cells further than two cells (Chebyshev) from any fixed cell.
std::vector<std::uint8_t> eval_mask(const fixture& f)
{
    std::vector<std::uint8_t> m(f.fixed.size(), 0);
    const bool wrap_rows = f.problem == "P1";
    for (int r = 0; r < f.nr; ++r)
        for (int c = 0; c < f.nc; ++c)
        {
            const std::size_t i = static_cast<std::size_t>(r) * f.nc + c;
            if (f.fixed[i]) continue;
            bool near = false;
            for (int dr = -2; dr <= 2 && !near; ++dr)
                for (int dc = -2; dc <= 2 && !near; ++dc)
                {
                    int rr = r + dr, cc = c + dc;
                    if (wrap_rows) rr = (rr % f.nr + f.nr) % f.nr;
                    if (rr < 0 || rr >= f.nr || cc < 0 || cc >= f.nc) continue;
                    if (f.fixed[static_cast<std::size_t>(rr) * f.nc + cc]) near = true;
                }
            m[i] = near ? 0 : 1;
        }
    return m;
}

struct error_stats { double rms = NaN, rms_rel = NaN, max_abs = NaN; };

error_stats errors(const std::vector<double>& z, const std::vector<double>& ref,
                   const std::vector<std::uint8_t>& mask, double relief)
{
    error_stats e;
    if (z.size() != ref.size()) return e;
    double s2 = 0.0, mx = 0.0; long n = 0;
    for (std::size_t i = 0; i < z.size(); ++i)
    {
        if (!mask[i]) continue;
        const double d = z[i] - ref[i];
        if (!std::isfinite(d)) return e;
        s2 += d * d; mx = std::max(mx, std::fabs(d)); ++n;
    }
    if (n == 0) return e;
    e.rms = std::sqrt(s2 / n); e.rms_rel = e.rms / relief; e.max_abs = mx;
    return e;
}

std::uint64_t fingerprint(const std::vector<double>& z)
{
    std::uint64_t h = 1469598103934665603ull;
    for (double v : z)
    {
        const float f = static_cast<float>(v);
        unsigned char b[sizeof(float)]; std::memcpy(b, &f, sizeof(float));
        for (unsigned char x : b) { h ^= x; h *= 1099511628211ull; }
    }
    return h;
}

bool all_finite(const std::vector<double>& z)
{
    return std::all_of(z.begin(), z.end(), [](double v) { return std::isfinite(v); });
}

// Copy of the explicit finite-volume solver's soft-critical tangent (it is file-local there).
double explicit_fv_tangent(double r, double r_match)
{
    if (r <= r_match) { const double d = 1.0 - r * r; return (1.0 + r * r) / (d * d); }
    const double d = 1.0 - r_match * r_match;
    const double mp = 2.0 * r_match / (d * d);
    return 1.0 / d + mp * (r - r_match) + r * mp;
}

// Max face slope ratio with the explicit finite-volume solver's reconstruction: E and S faces,
// face-normal difference plus the tangential centred slopes averaged across the
// face, skipping faces whose two cells are both fixed.
double driver_max_ratio(const fixture& f, const std::vector<double>& z_in)
{
    // The solver receives a float raster; evaluate the same rounded field.
    std::vector<double> z(z_in.size());
    for (std::size_t i = 0; i < z.size(); ++i) z[i] = static_cast<double>(static_cast<float>(z_in[i]));
    const std::vector<std::uint8_t> valid(z.size(), 1);
    const lsdtt::lsdtt_hillslope_domain dom =
        lsdtt::lsdtt_hillslope_domain::make(f.nr, f.nc, f.bc, valid);
    const lsdtt::lsdtt_hillslope_stencil<double> st(dom, z.data(), f.h);
    auto fixed = [&](std::size_t i, int r, int c) { return f.fixed[i] || dom.is_dirichlet_edge(r, c); };
    const bool pew = dom.bc_e == 'p' && dom.bc_w == 'p';
    const bool pns = dom.bc_n == 'p' && dom.bc_s == 'p';
    double mx = 0.0;
    for (int r = 0; r < f.nr; ++r)
        for (int c = 0; c < f.nc; ++c)
        {
            const std::size_t i = dom.index(r, c);
            if (c + 1 < f.nc || (c == f.nc - 1 && pew))
            {
                int er = r, ec = c; dom.neighbour(r, c, 0, 1, er, ec);
                const std::size_t ei = dom.index(er, ec);
                if (ei != i && !(fixed(i, r, c) && fixed(ei, er, ec)))
                {
                    const double sn = (st.at(er, ec) - st.at(r, c)) / f.h;
                    const double stg = 0.5 * (st.slope_y(r, c) + st.slope_y(er, ec));
                    mx = std::max(mx, std::sqrt(sn * sn + stg * stg) / SC);
                }
            }
            if (r + 1 < f.nr || (r == f.nr - 1 && pns))
            {
                int sr = r, sc = c; dom.neighbour(r, c, 1, 0, sr, sc);
                const std::size_t si = dom.index(sr, sc);
                if (si != i && !(fixed(i, r, c) && fixed(si, sr, sc)))
                {
                    const double sn = (st.at(sr, sc) - st.at(r, c)) / f.h;
                    const double stg = 0.5 * (st.slope_x(r, c) + st.slope_x(sr, sc));
                    mx = std::max(mx, std::sqrt(sn * sn + stg * stg) / SC);
                }
            }
        }
    return mx;
}

long evolving_count(const fixture& f)
{
    return static_cast<long>(std::count(f.fixed.begin(), f.fixed.end(), 0));
}

std::string backend_for(const fixture& f)
{
    // AUTO rule in lsdtt_hillslope_newton_options: direct below the threshold.
    return evolving_count(f) <= 250000 ? "SparseLU" : "BiCGSTAB+ILUT";
}

// -----------------------------------------------------------------------------
// Solver runners
// -----------------------------------------------------------------------------
struct run_out
{
    std::vector<double> z;
    bool completed = false;
    std::string message;
    double elapsed = 0.0, setup = 0.0;
    long accepted = 0, rejected = 0;
    long long iters = 0, line_search = 0;
    int max_iters_step = 0;
    long fact = -1, solves = -1;
    long long faces = 0;
    double min_sub = NaN, max_sub = NaN;
    double max_r = NaN, t_max_min = NaN, t_max_max = NaN;
    double max_step_dz = NaN;          // Newton adaptive: largest accepted max|dz|, m
    double final_ratio = NaN;          // centred max |grad z|/Sc of the output field
    bool limiter = false;
    double mass_balance = NaN;
    std::string reject_cause = "none";
    std::string backend = "-";
};

lsdtt::lsdtt_hillslope_newton_options newton_opts(const fixture& f, double source)
{
    lsdtt::lsdtt_hillslope_newton_options o;
    o.D = static_cast<float>(K); o.U = static_cast<float>(source); o.Sc = static_cast<float>(SC);
    o.nonlinear = true; o.boundary_conditions = f.bc;
    o.residual_tol = 1e-11; o.max_iterations = 60; o.solver_choice = -1; o.n_threads = 1;
    return o;
}

std::vector<double> newton_steady(const fixture& f, double source, bool& ok)
{
    // Analytical equilibrium at `source` as the starting guess; fixed cells keep
    // the fixture's boundary values.
    const fixture a = f.problem == "P1" ? make_p1(f.n, source) : make_p2(f.n, source);
    std::vector<double> guess = a.exact;
    for (std::size_t i = 0; i < guess.size(); ++i) if (f.fixed[i]) guess[i] = f.initial[i];
    auto o = newton_opts(f, source); o.inv_dt = 0.0; o.max_iterations = 100;
    lsdtt::lsdtt_hillslope_newton_workspace ws;
    const auto r = lsdtt::compute_hillslope_newton(to_raster(f.nr, f.nc, f.h, guess), f.fixed, o, {}, &ws);
    ok = r.converged;
    return to_double(r.elevation);
}

// Fixed-step backward Euler through the production transient function: dt_init =
// dt_min = dt_max = dt, and iters_hi out of reach so the controller never shrinks.
// A Newton failure at that size is then a failed run, not a smaller step.
run_out newton_fixed(const fixture& f, const std::vector<double>& start, double source,
                     double dt, double interval, lsdtt::lsdtt_hillslope_newton_workspace* ws_in = nullptr)
{
    run_out out; out.backend = backend_for(f);
    lsdtt::lsdtt_hillslope_newton_transient_options o;
    o.newton = newton_opts(f, source);
    o.dt_init = o.dt_min = o.dt_max = static_cast<float>(dt);
    o.iters_hi = 1000000; o.max_rejects = 0;
    lsdtt::lsdtt_hillslope_newton_workspace local;
    lsdtt::lsdtt_hillslope_newton_workspace& ws = ws_in ? *ws_in : local;
    const auto dem = to_raster(f.nr, f.nc, f.h, start);
    const auto t0 = clock_type::now();
    const auto r = lsdtt::compute_hillslope_newton_transient(dem, f.fixed, static_cast<float>(interval), o, &ws);
    out.elapsed = since(t0);
    out.completed = r.converged; out.message = r.message;
    if (!r.converged) { out.rejected = r.n_rejected_substeps; out.reject_cause = "convergence"; }
    out.accepted = r.n_substeps; out.iters = r.total_newton_iters; out.line_search = -1;
    out.max_r = r.max_slope_ratio; out.limiter = r.limiter_active;
    out.min_sub = r.min_dt; out.max_sub = r.max_dt; out.max_step_dz = r.max_step_dz;
    out.fact = ws.n_factorisations(); out.solves = ws.n_solves();
    out.z = to_double(r.elevation);
    return out;
}

run_out newton_adapt(const fixture& f, const std::vector<double>& start, double source,
                     double dz_target, double interval)
{
    run_out out; out.backend = backend_for(f);
    lsdtt::lsdtt_hillslope_newton_transient_options o;
    o.newton = newton_opts(f, source);
    o.dt_init = static_cast<float>(std::min(1000.0, interval)); o.dt_max = static_cast<float>(interval);
    o.dz_target = static_cast<float>(dz_target); o.max_rejects = 1000;
    lsdtt::lsdtt_hillslope_newton_workspace ws;
    const auto dem = to_raster(f.nr, f.nc, f.h, start);
    const auto t0 = clock_type::now();
    const auto r = lsdtt::compute_hillslope_newton_transient(dem, f.fixed, static_cast<float>(interval), o, &ws);
    out.elapsed = since(t0);
    out.completed = r.converged; out.message = r.message;
    out.accepted = r.n_substeps; out.rejected = r.n_rejected_substeps;
    {
        const int conv = r.n_rejected_substeps - r.n_rejected_dz;
        out.reject_cause = r.n_rejected_substeps == 0 ? "none"
                         : conv == 0 ? "dz_target" : r.n_rejected_dz == 0 ? "convergence" : "dz_target+convergence";
    }
    out.iters = r.total_newton_iters; out.line_search = -1;
    out.max_r = r.max_slope_ratio; out.limiter = r.limiter_active;
    out.min_sub = r.min_dt; out.max_sub = r.max_dt; out.max_step_dz = r.max_step_dz;
    out.fact = ws.n_factorisations(); out.solves = ws.n_solves();
    out.z = to_double(r.elevation);
    return out;
}

lsdtt::lsdtt_hillslope_explicit_fv_options explicit_fv_opts(const fixture& f, double source,
                                                      double r_match, double cfl)
{
    lsdtt::lsdtt_hillslope_explicit_fv_options o;
    o.D = K; o.U = source; o.Sc = SC; o.r_match = r_match; o.cfl_safety = cfl;
    o.boundary_conditions = f.bc; o.max_substeps = 100000000; o.n_threads = 1;
    return o;
}

run_out explicit_fv(const fixture& f, const std::vector<double>& start, double source,
                 double r_match, double cfl, double interval)
{
    run_out out;
    const auto o = explicit_fv_opts(f, source, r_match, cfl);
    lsdtt::lsdtt_hillslope_explicit_fv_workspace ws;
    const auto dem = to_raster(f.nr, f.nc, f.h, start);
    const auto t0 = clock_type::now();
    const auto r = lsdtt::compute_hillslope_explicit_fv_transport(dem, f.fixed, interval, o, &ws);
    out.elapsed = since(t0);
    out.completed = r.completed; out.message = r.message;
    out.accepted = r.n_substeps; out.faces = r.n_face_evaluations;
    out.min_sub = r.min_substep; out.max_sub = r.max_substep;
    out.max_r = std::max(r.initial_max_slope_ratio, r.final_max_slope_ratio);
    // Every substep but the clipped last one is cfl h^2 / (4 D T_max).
    const double c = cfl * f.h * f.h / (4.0 * K);
    // The largest substep is never the clipped final one unless only one substep
    // was taken, so it gives the smallest T_max exactly. The smallest substep is
    // usually the clipped final one, so T_max,max is NOT derivable from a timed run;
    // the step-limit snapshots supply that curve instead.
    out.t_max_min = c / r.max_substep;
    out.t_max_max = r.n_substeps == 1 ? out.t_max_min : NaN;
    out.z = to_double(r.elevation);
    // Mass balance over evolving cells: uplift - Dirichlet export - storage change.
    double dv = 0.0;
    for (std::size_t i = 0; i < start.size(); ++i)
        if (!f.fixed[i]) dv += (out.z[i] - start[i]) * f.h * f.h;
    out.mass_balance = source * interval * evolving_count(f) * f.h * f.h - r.net_dirichlet_export_volume - dv;
    return out;
}

// TR-BDF2 under its own PI controller; the setting is error_tol (m).
run_out trbdf2(const fixture& f, const std::vector<double>& start, double source,
               double error_tol, double interval)
{
    run_out out;
    lsdtt::lsdtt_roering_implicit_options o;
    o.D = static_cast<float>(K); o.U = static_cast<float>(source); o.Sc = static_cast<float>(SC);
    o.nonlinear = true; o.boundary_conditions = f.bc;
    o.dt_init = static_cast<float>(std::min(1000.0, interval)); o.dt_max = static_cast<float>(interval);
    o.relaxation_omega = 1.0f; o.picard_tol = 1.0e-8f; o.picard_max_iter = 300;
    o.time_integrator = 1; o.error_tol = static_cast<float>(error_tol); o.solver_choice = 0; o.n_threads = 1;
    const auto dem = to_raster(f.nr, f.nc, f.h, start);
    std::vector<std::uint8_t> ch(f.fixed);
    const auto t0 = clock_type::now();
    const auto r = lsdtt::compute_roering_hillslope_transport_implicit(dem, ch, static_cast<float>(interval), o);
    out.elapsed = since(t0);
    out.z = to_double(r.elevation);
    out.completed = all_finite(out.z) && !r.limiter_fired;
    out.message = !all_finite(out.z) ? "non-finite field"
                : r.limiter_fired ? "limiter (post-step projection) fired" : "completed";
    out.accepted = r.n_substeps; out.rejected = r.n_rejected_substeps;
    out.reject_cause = r.n_rejected_substeps > 0 ? "error_or_limiter" : "none";
    out.iters = r.total_picard_iters; out.line_search = -1;
    out.max_r = r.max_slope_ratio; out.limiter = r.limiter_fired;
    out.max_sub = r.final_dt; out.backend = "SimplicialLDLT";
    return out;
}

// Every arm: a field with any centred slope above Sc is not a valid solution of
// the Roering law, whatever its error against the reference.
void check_feasible(const fixture& f, run_out& r)
{
    if (r.z.empty()) return;
    r.final_ratio = lsdtt::compute_max_slope_ratio(to_raster(f.nr, f.nc, f.h, r.z), f.fixed,
                                                   static_cast<float>(SC), f.bc);
    if (r.completed && !(r.final_ratio <= 1.0))
    {
        r.completed = false;
        r.message = "invalid: output max |grad z|/Sc = " + std::to_string(r.final_ratio) + " > 1";
    }
}

// -----------------------------------------------------------------------------
// Reference cache: raw doubles behind a one-line text key.
// -----------------------------------------------------------------------------
struct ref_cache
{
    fs::path dir;
    bool load(const std::string& key, std::vector<double>& z, double& cost) const
    {
        std::ifstream in(dir / (key + ".bin"), std::ios::binary);
        if (!in) return false;
        std::string header; std::getline(in, header);
        if (header != key) return false;
        std::size_t n = 0; in.read(reinterpret_cast<char*>(&n), sizeof n);
        in.read(reinterpret_cast<char*>(&cost), sizeof cost);
        z.resize(n); in.read(reinterpret_cast<char*>(z.data()), static_cast<std::streamsize>(n * sizeof(double)));
        return static_cast<bool>(in);
    }
    void save(const std::string& key, const std::vector<double>& z, double cost) const
    {
        fs::create_directories(dir);
        std::ofstream out(dir / (key + ".bin"), std::ios::binary);
        out << key << '\n';
        const std::size_t n = z.size();
        out.write(reinterpret_cast<const char*>(&n), sizeof n);
        out.write(reinterpret_cast<const char*>(&cost), sizeof cost);
        out.write(reinterpret_cast<const char*>(z.data()), static_cast<std::streamsize>(n * sizeof(double)));
    }
};

std::string fmt(double v)
{
    std::ostringstream s; s << std::setprecision(17) << v; return s.str();
}

// Short form for file keys and labels.
std::string kf(double v)
{
    std::ostringstream s; s << std::setprecision(6) << v; return s.str();
}

// -----------------------------------------------------------------------------
// Preflight cost model for one (problem, grid)
// -----------------------------------------------------------------------------
struct cost_model
{
    // Newton seconds per step at dt = 10, 1000, 31250 (log-interpolated).
    double n10 = NaN, n1k = NaN, n31k = NaN;
    double cell_per_substep = NaN;          // s per explicit_fv substep
    double dt_c99 = NaN, dt_c85 = NaN;      // stable substep at CFL 0.9 on the steady field
    double steady_s = NaN;

    double newton_step(double dt) const
    {
        const double x = std::log10(dt);
        if (x <= 3.0) { const double t = (x - 1.0) / 2.0; return std::exp((1 - t) * std::log(n10) + t * std::log(n1k)); }
        const double t = std::min(1.0, (x - 3.0) / (std::log10(31250.0) - 3.0));
        return std::exp((1 - t) * std::log(n1k) + t * std::log(n31k)) * (x > std::log10(31250.0) ? 1.3 : 1.0);
    }
    double newton_run(double dt, double interval) const
    {
        return std::ceil(interval / dt) * newton_step(std::min(dt, interval));
    }
    double explicit_fv_run(double r_match, double cfl, double interval) const
    {
        const double dt09 = r_match > 0.9 ? dt_c99 : dt_c85;
        // 1.3: the S case steepens beyond the steady field.
        return 1.3 * interval / (dt09 * cfl / 0.9) * cell_per_substep;
    }
};

cost_model probe(const fixture& f, const std::vector<double>& steady)
{
    cost_model m;
    auto step_cost = [&](double dt, int n) {
        lsdtt::lsdtt_hillslope_newton_workspace ws;
        const auto r = newton_fixed(f, steady, U_EFF, dt, dt * n, &ws);
        return r.elapsed / std::max<long>(1, r.accepted);
    };
    m.n10 = step_cost(10.0, 20);
    m.n1k = step_cost(1000.0, 5);
    m.n31k = step_cost(31250.0, 3);
    for (double rm : {0.99, 0.85})
    {
        auto o = explicit_fv_opts(f, U_EFF, rm, 0.9); o.max_substeps = 200;
        lsdtt::lsdtt_hillslope_explicit_fv_workspace ws;
        const auto t = clock_type::now();
        const auto r = lsdtt::compute_hillslope_explicit_fv_transport(
            to_raster(f.nr, f.nc, f.h, steady), f.fixed, 1.0e12, o, &ws);
        const double per = since(t) / std::max<long>(1, r.n_substeps);
        if (rm > 0.9) { m.dt_c99 = r.max_substep; m.cell_per_substep = per; }
        else m.dt_c85 = r.max_substep;
    }
    return m;
}

// -----------------------------------------------------------------------------
// Output rows
// -----------------------------------------------------------------------------
struct row
{
    std::string problem, kase, arm, setting_name; int grid = 0; double setting = NaN; int repeat = 0;
    std::string reference; std::string status;  // completed | failed | skipped_budget
    error_stats err; double constitutive_rms = NaN;
    double canary = NaN; int thermal_flag = 0; int next_ok = -1;
    run_out r;
};

const char* RUN_HEADER =
    "profile,problem,case,grid,arm,setting_name,setting,repeat,reference,status,completed,"
    "rms_m,rms_over_relief,max_abs_m,mass_balance_m3,constitutive_deviation_rms_m,setup_s,"
    "elapsed_s,canary_s,thermal_flag,threads,accepted_substeps,rejected_substeps,reject_cause,"
    "newton_iterations,max_iterations_per_step,line_search_steps,factorisations,solves,"
    "solver_backend,face_evaluations,min_substep_yr,max_substep_yr,max_step_dz_m,max_slope_ratio,"
    "final_max_slope_ratio_centred,t_max_min,t_max_max,limiter_active,next_step_ok,message\n";

void write_row(std::ofstream& out, const config& cfg, const row& w)
{
    const run_out& r = w.r;
    out << cfg.profile << ',' << w.problem << ',' << w.kase << ',' << w.grid << ',' << w.arm << ','
        << w.setting_name << ',' << fmt(w.setting) << ',' << w.repeat << ',' << w.reference << ','
        << w.status << ',' << (r.completed ? 1 : 0) << ',' << fmt(w.err.rms) << ',' << fmt(w.err.rms_rel)
        << ',' << fmt(w.err.max_abs) << ',' << fmt(r.mass_balance) << ',' << fmt(w.constitutive_rms) << ','
        << fmt(r.setup) << ',' << fmt(r.elapsed) << ',' << fmt(w.canary) << ',' << w.thermal_flag << ",1,"
        << r.accepted << ',' << r.rejected << ',' << r.reject_cause << ',' << r.iters << ','
        << r.max_iters_step << ',' << r.line_search << ',' << r.fact << ',' << r.solves << ','
        << r.backend << ',' << r.faces << ',' << fmt(r.min_sub) << ',' << fmt(r.max_sub) << ','
        << fmt(r.max_step_dz) << ',' << fmt(r.max_r) << ',' << fmt(r.final_ratio) << ',' << fmt(r.t_max_min) << ',' << fmt(r.t_max_max) << ',' << (r.limiter ? 1 : 0)
        << ',' << w.next_ok << ',' << std::quoted(r.message) << '\n';
    out.flush();
}

// Wall time to reach a target error from (error, time) points, log-log
// interpolated between the cheapest point that meets the target and the next
// cheaper point. Flags: "interpolated"; "at_cheapest" (the cheapest setting
// already meets it -- an upper bound); "unreachable" (no tested setting meets it).
std::pair<double, std::string> time_at(std::vector<std::pair<double, double>> pts, double target)
{
    pts.erase(std::remove_if(pts.begin(), pts.end(), [](const std::pair<double, double>& p) {
        return !(p.first > 0.0) || !std::isfinite(p.first) || !(p.second > 0.0); }), pts.end());
    if (pts.empty() || !(target > 0.0)) return {NaN, "no_data"};
    std::sort(pts.begin(), pts.end(), [](const auto& x, const auto& y) { return x.second < y.second; });
    for (std::size_t i = 0; i < pts.size(); ++i)
    {
        if (pts[i].first > target) continue;
        if (i == 0) return {pts[0].second, "at_cheapest"};
        const auto& lo = pts[i - 1]; const auto& hi = pts[i];
        const double t = (std::log(target) - std::log(lo.first)) / (std::log(hi.first) - std::log(lo.first));
        return {std::exp(std::log(lo.second) + t * (std::log(hi.second) - std::log(lo.second))), "interpolated"};
    }
    return {NaN, "unreachable"};
}

double median(std::vector<double> v)
{
    v.erase(std::remove_if(v.begin(), v.end(), [](double x) { return !std::isfinite(x); }), v.end());
    if (v.empty()) return NaN;
    std::sort(v.begin(), v.end());
    const std::size_t n = v.size();
    return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

// -----------------------------------------------------------------------------
// One (problem, grid): references, checks, timed arms
// -----------------------------------------------------------------------------
struct job
{
    std::string arm; double setting; std::string name; double predicted;
};

struct context
{
    const config& cfg;
    guard& g;
    ref_cache cache;
    std::ofstream runs, refs, matched, limits;
    bool failed = false;
    double dry_total = 0.0;
};

// Divides T into whole steps (so the first-order trend is not bent by a clipped
// last step); T itself is always admitted.
std::vector<double> whole_steps(const std::vector<double>& dts, double T)
{
    std::vector<double> out;
    for (double dt : dts)
        if (dt < T && std::fabs(T / dt - std::round(T / dt)) < 1e-9) out.push_back(dt);
    out.push_back(T);
    return out;
}

int run_problem_grid(context& cx, const std::string& problem, int n)
{
    const config& cfg = cx.cfg;
    const fixture f = make_fixture(problem, n);
    const auto mask = eval_mask(f);
    std::cout << "\n=== " << problem << " n=" << n << " (" << f.nr << "x" << f.nc << ", h=" << f.h
              << " m, " << evolving_count(f) << " evolving cells, relief " << f.relief << " m)\n";

    // Steady states at U and 2U (E and S start from the first; T and S are
    // measured for distance to their own steady state).
    auto steady_at = [&](double source, std::vector<double>& z) -> bool {
        double cost = 0.0;
        const std::string key = problem + "_n" + std::to_string(n) + "_steady_U" + kf(source);
        if (cx.cache.load(key, z, cost)) return true;
        bool ok = false; const auto t = clock_type::now();
        z = newton_steady(f, source, ok); cost = since(t);
        if (ok) cx.cache.save(key, z, cost);
        return ok;
    };
    std::vector<double> steady, steady2;
    if (!steady_at(U_EFF, steady) || !steady_at(2.0 * U_EFF, steady2))
    { std::cerr << "FAIL: Newton steady state did not converge\n"; cx.failed = true; return 1; }

    const cost_model cm = probe(f, steady);
    std::cout << "preflight: Newton s/step dt10=" << cm.n10 << " dt1k=" << cm.n1k << " dt31k=" << cm.n31k
              << "; explicit finite-volume s/substep=" << cm.cell_per_substep << ", stable dt (CFL 0.9) C99="
              << cm.dt_c99 << " C85=" << cm.dt_c85 << " yr\n";

    // --- wrapper check (25^2): a one-step transient equals one compute_hillslope_newton
    // call. Both start from the same float field, so the double carry cannot differ.
    if (n == 25 && !cfg.dry_run && (cfg.arms.count("N_fixed") || cfg.arms.count("N_adapt")))
    {
        for (double dt : {1000.0, 125000.0})
        {
            auto o1 = newton_opts(f, U_EFF); o1.inv_dt = 1.0 / static_cast<double>(static_cast<float>(dt));
            const auto dem = to_raster(f.nr, f.nc, f.h, f.initial);
            const auto one = lsdtt::compute_hillslope_newton(dem, f.fixed, o1, dem.get_data());
            const auto tr = newton_fixed(f, f.initial, U_EFF, dt, dt);
            const bool same = one.converged && tr.completed && tr.accepted == 1
                           && fingerprint(to_double(one.elevation)) == fingerprint(tr.z);
            std::cout << "wrapper check one Newton step vs one transient sub-step dt=" << dt << ": "
                      << (same ? "identical" : "DIFFERENT") << "\n";
            cx.refs << problem << ',' << n << ",-,wrapper_dt" << kf(dt) << ",-," << (same ? "pass" : "FAIL") << ",,,,\n";
            if (!same) { std::cerr << "FAIL: transient sub-step differs from a single Newton solve\n"; cx.failed = true; return 1; }
        }
    }

    // Explicit finite-volume reference at one CFL from a start over T, cached.
    auto cell_ref = [&](const std::string& base, const std::vector<double>& start, double source,
                        double rm, double cfl, double T, std::vector<double>& z, double& cost) -> int {
        // 0 = ok, 1 = skipped (budget or dry run), 2 = failed
        const std::string key = base + (rm > 0.9 ? "_C99" : "_C85") + "_cfl" + kf(cfl);
        if (cx.cache.load(key, z, cost)) return 0;
        const double pred = cm.explicit_fv_run(rm, cfl, T);
        if (cfg.dry_run) { cost = pred; return 1; }
        if (!cx.g.fits(pred)) { std::cout << "  reference " << key << " skipped_budget (predicted " << pred << " s)\n"; return 1; }
        const auto t = clock_type::now();
        const auto r = explicit_fv(f, start, source, rm, cfl, T);
        cost = since(t);
        if (!r.completed || !all_finite(r.z)) return 2;
        z = r.z; cx.cache.save(key, z, cost);
        std::cout << "  reference " << key << " done in " << cost << " s\n";
        return 0;
    };

    // --- Gate R (operator check): Newton steady state vs the explicit finite-volume operator
    // relaxed from it over the E interval at the finest reference CFL. The two
    // solvers share the face-symmetric operator, so the gap is their discrete
    // disagreement; it floors every band.
    const std::string baseE = problem + "_n" + std::to_string(n) + "_E_T" + kf(cfg.interval);
    double op_gap = NaN;
    {
        std::vector<double> zE; double cost = 0.0;
        const int st = cell_ref(baseE, steady, U_EFF, 0.99, cfg.ref_cfl, cfg.interval, zE, cost);
        if (st == 2) { std::cerr << "FAIL: Gate R explicit finite-volume relaxation did not complete\n"; cx.failed = true; return 1; }
        if (st == 0)
        {
            const error_stats g = errors(zE, steady, mask, f.relief);
            op_gap = g.rms_rel;
            const bool pass = 10.0 * op_gap <= 1e-3;
            std::cout << "Gate R (operator): RMS(newton_steady - explicit finite-volume relaxed)/relief = " << op_gap
                      << (pass ? "" : "  FAIL") << "\n";
            cx.refs << problem << ',' << n << ",E,newton_steady,explicit_fv_C99_cfl" << kf(cfg.ref_cfl)
                    << "_relaxed," << (pass ? "pass" : "FAIL") << ',' << fmt(g.rms) << ',' << fmt(g.rms_rel)
                    << ',' << fmt(g.max_abs) << ",\n";
            cx.refs.flush();
            if (!pass) { std::cerr << "FAIL: Gate R - Newton and explicit finite-volume operators disagree above every band\n"; cx.failed = true; return 1; }
        }
        else if (cfg.dry_run)
        {
            // Case E counts this run among its own references.
            if (std::find(cfg.cases.begin(), cfg.cases.end(), "E") == cfg.cases.end())
            {
                std::cout << "Gate R reference predicted " << kf(cost) << " s\n";
                cx.dry_total += cost;
            }
        }
        else { std::cout << "Gate R reference skipped_budget: " << problem << " n=" << n << " not run\n"; return 0; }
    }

    for (const std::string& kase : cfg.cases)
    {
        const double T = kase == "S" ? cfg.interval_S : cfg.interval;
        const double source = kase == "S" ? 2.0 * U_EFF : U_EFF;
        const std::vector<double>& start = kase == "T" ? f.initial : steady;
        const std::string base = problem + "_n" + std::to_string(n) + "_" + kase + "_T" + kf(T);
        std::cout << "\n--- case " << kase << " (start " << (kase == "T" ? "flat" : "steady")
                  << ", source " << source << ", " << T << " yr)\n";

        // ---------------- references: explicit finite-volume Richardson per law ----------------
        const double c1 = cfg.ref_cfl, c2 = 2.0 * c1, c4 = 4.0 * c1;
        std::map<std::string, std::vector<double>> R1, R2;   // law -> Richardson fields
        bool refs_ok = true; double ref_pred = 0.0;
        for (const std::string law : {"C99", "C85"})
        {
            const double rm = law == "C99" ? 0.99 : 0.85;
            std::vector<double> z1, z2, z4; double k1 = 0, k2 = 0, k4 = 0;
            const int a = cell_ref(base, start, source, rm, c1, T, z1, k1);
            const int b = cell_ref(base, start, source, rm, c2, T, z2, k2);
            const int d = cell_ref(base, start, source, rm, c4, T, z4, k4);
            if (a == 2 || b == 2 || d == 2) { std::cerr << "FAIL: reference " << law << " did not complete\n"; cx.failed = true; return 1; }
            if (a || b || d) { refs_ok = false; ref_pred += (a ? k1 : 0) + (b ? k2 : 0) + (d ? k4 : 0); continue; }
            std::vector<double> r1(z1.size()), r2(z1.size());
            for (std::size_t i = 0; i < z1.size(); ++i) { r1[i] = 2.0 * z1[i] - z2[i]; r2[i] = 2.0 * z2[i] - z4[i]; }
            R1[law] = std::move(r1); R2[law] = std::move(r2);
        }

        if (cfg.dry_run)
        {
            double tot = 0.0;
            auto pr = [&](const std::string& a, const std::string& s2, double p) {
                std::cout << "  " << std::setw(9) << a << " " << std::setw(12) << s2 << " predicted "
                          << kf(p) << " s x " << cfg.repeats << "\n";
                tot += (p * (cfg.thermal ? 2.0 : 1.0) + 0.5) * cfg.repeats; };
            if (cfg.arms.count("N_fixed")) for (double dt : whole_steps(cfg.newton_dts, T)) pr("N_fixed", "dt=" + kf(dt), cm.newton_run(dt, T));
            if (cfg.arms.count("N_adapt")) for (double dz : cfg.dz_targets) pr("N_adapt", "dz=" + kf(dz), cm.newton_run(100.0, T));
            if (cfg.arms.count("C99")) for (double c : cfg.cfls) pr("C99", "cfl=" + kf(c), cm.explicit_fv_run(0.99, c, T));
            if (cfg.arms.count("C85")) for (double c : cfg.cfls) pr("C85", "cfl=" + kf(c), cm.explicit_fv_run(0.85, c, T));
            if (cfg.arms.count("I_trbdf2") && n <= cfg.trbdf2_max_grid)
                for (double e : cfg.trbdf2_tols) pr("I_trbdf2", "tol=" + kf(e), 3.0 * cm.newton_run(1000.0, T));
            std::cout << "  case total: references " << kf(ref_pred) << " s + arms " << kf(tot)
                      << " s (incl. duty cycle and canary)\n";
            cx.dry_total += ref_pred + tot;
            continue;
        }
        if (!refs_ok) { std::cout << "references incomplete: case " << kase << " skipped\n"; continue; }

        // Reference self-consistency and the band floor.
        const error_stats sc99 = errors(R1["C99"], R2["C99"], mask, f.relief);
        const error_stats sc85 = errors(R1["C85"], R2["C85"], mask, f.relief);
        const double floor = kase == "E" ? op_gap : std::max(op_gap, sc99.rms_rel);
        for (const auto& [law, e] : {std::pair<std::string, error_stats>{"C99", sc99}, {"C85", sc85}})
        {
            std::cout << "reference " << law << " Richardson(" << kf(c1) << "," << kf(c2) << ") vs ("
                      << kf(c2) << "," << kf(c4) << "): rms/relief = " << e.rms_rel << "\n";
            cx.refs << problem << ',' << n << ',' << kase << ",explicit_fv_" << law << "_richardson_cfl" << kf(c1)
                    << ",explicit_fv_" << law << "_richardson_cfl" << kf(c2) << ",self_consistency," << fmt(e.rms)
                    << ',' << fmt(e.rms_rel) << ',' << fmt(e.max_abs) << ",\n";
        }
        const std::vector<double> bands{1e-3, 1e-4, 1e-5};
        std::vector<double> reportable;
        for (double b : bands) if (b >= 10.0 * floor) reportable.push_back(b);
        std::cout << "band floor " << floor << " -> " << reportable.size() << " of 3 bands reportable\n";
        cx.refs << problem << ',' << n << ',' << kase << ",band_floor,-," << (reportable.empty() ? "FAIL" : "pass")
                << ",," << fmt(floor) << ",," << reportable.size() << '\n';
        if (reportable.empty())
        { std::cerr << "FAIL: reference floor " << floor << " leaves no reportable band\n"; cx.failed = true; return 1; }

        // Distance of the reference from steady state: a transient case that has
        // already arrived measures nothing about time accuracy.
        if (kase != "E")
        {
            const error_stats ds = errors(R1["C99"], kase == "S" ? steady2 : steady, mask, f.relief);
            const bool evolving = ds.rms_rel >= 10.0 * floor;
            std::cout << "reference distance to its steady state: rms/relief = " << ds.rms_rel
                      << (evolving ? "" : "  WARNING: at steady state; time accuracy is not exercised") << "\n";
            cx.refs << problem << ',' << n << ',' << kase << ",explicit_fv_C99_richardson,newton_steady_U"
                    << kf(source) << ',' << (evolving ? "evolving" : "WARN_at_steady") << ',' << fmt(ds.rms)
                    << ',' << fmt(ds.rms_rel) << ',' << fmt(ds.max_abs) << ",\n";
        }
        cx.refs.flush();

        // Scoring: E against the steady state itself (timestep-free); T and S
        // against the C99 Richardson reference. C85 is scored against its own law.
        const std::vector<double>& score_ref = kase == "E" ? steady : R1["C99"];
        const std::vector<double>& refC85 = R1["C85"];
        const std::string score_name = kase == "E" ? "newton_steady" : "explicit_fv_C99_richardson_cfl" + kf(c1);

        // C85 vs C99 law check on P2 (no face reaches r = 0.85 there except in S).
        if (problem == "P2")
        {
            const bool same = fingerprint(R1["C99"]) == fingerprint(refC85);
            std::cout << "C85 vs C99 reference on P2: " << (same ? "identical" : "DIFFERENT") << "\n";
            if (!same && kase != "S")
            { std::cerr << "FAIL: C85 differs from C99 on P2 case " << kase << "\n"; cx.failed = true; return 1; }
        }

        // ---------------- step-limit snapshots (untimed) ----------------
        if (kase != "E")
        {
            // A chunked C99 run at CFL 0.9 supplies 20 snapshots. Chunking rounds the
            // field to float at each boundary, so it is used for snapshots only.
            std::vector<double> z = start; const int nsnap = 20;
            for (int s = 0; s <= nsnap; ++s)
            {
                if (s > 0) z = explicit_fv(f, z, source, 0.99, 0.9, T / nsnap).z;
                const double mine = driver_max_ratio(f, z);
                for (double rm : {0.99, 0.85})
                {
                    auto o = explicit_fv_opts(f, source, rm, 0.9); o.max_substeps = 1;
                    lsdtt::lsdtt_hillslope_explicit_fv_workspace ws;
                    const auto r = lsdtt::compute_hillslope_explicit_fv_transport(
                        to_raster(f.nr, f.nc, f.h, z), f.fixed, 1.0e9, o, &ws);
                    const double predicted = 0.9 * f.h * f.h / (4.0 * K * explicit_fv_tangent(mine, rm));
                    const bool ratio_match = std::fabs(mine - r.initial_max_slope_ratio) <= 1e-12 * std::max(1.0, mine);
                    cx.limits << problem << ',' << n << ',' << kase << ',' << fmt(s * T / nsnap) << ','
                              << (rm > 0.9 ? "C99" : "C85") << ",0.9," << fmt(mine) << ',' << fmt(r.initial_max_slope_ratio)
                              << ',' << (ratio_match ? 1 : 0) << ',' << fmt(r.max_substep) << ',' << fmt(predicted) << ','
                              << fmt(0.9 * f.h * f.h / (4.0 * K * r.max_substep)) << '\n';
                    if (!ratio_match)
                    {
                        std::cerr << "FAIL: driver max slope ratio " << mine << " != solver " << r.initial_max_slope_ratio << "\n";
                        cx.failed = true; return 1;
                    }
                }
            }
            cx.limits.flush();
        }

        // ---------------- timed arms ----------------
        std::vector<job> jobs;
        {
            std::vector<std::vector<job>> per_arm;
            auto add = [&](const std::string& arm, std::vector<job> v) { if (cfg.arms.count(arm)) per_arm.push_back(std::move(v)); };
            std::vector<job> a, b, c, d, e;
            for (double dt : whole_steps(cfg.newton_dts, T)) a.push_back({"N_fixed", dt, "dt_yr", cm.newton_run(dt, T)});
            for (double c99 : cfg.cfls) b.push_back({"C99", c99, "cfl_safety", cm.explicit_fv_run(0.99, c99, T)});
            for (double c85 : cfg.cfls) c.push_back({"C85", c85, "cfl_safety", cm.explicit_fv_run(0.85, c85, T)});
            // Adaptive costs are unknown a priori; N_adapt is bounded by the 100 yr
            // fixed-step cost (the gate now binds, so small targets take many steps).
            for (double dz : cfg.dz_targets) d.push_back({"N_adapt", dz, "dz_target_m", cm.newton_run(100.0, T)});
            if (n <= cfg.trbdf2_max_grid)
                for (double tol : cfg.trbdf2_tols) e.push_back({"I_trbdf2", tol, "error_tol_m", 3.0 * cm.newton_run(1000.0, T)});
            add("N_fixed", a); add("C99", b); add("C85", c); add("N_adapt", d); add("I_trbdf2", e);
            std::size_t longest = 0; for (auto& v : per_arm) longest = std::max(longest, v.size());
            for (std::size_t i = 0; i < longest; ++i) for (auto& v : per_arm) if (i < v.size()) jobs.push_back(v[i]);
        }

        std::map<std::string, std::uint64_t> fp;            // arm|setting -> fingerprint
        std::map<std::string, row> first_rows;               // arm|setting -> first completed row
        std::map<std::string, std::vector<double>> times;    // arm|setting -> elapsed per repeat
        for (int rep = 1; rep <= cfg.repeats; ++rep)
        {
            for (const job& j : jobs)
            {
                const std::string id = j.arm + "|" + fmt(j.setting);
                row w; w.problem = problem; w.kase = kase; w.grid = n; w.arm = j.arm;
                w.setting_name = j.name; w.setting = j.setting; w.repeat = rep;
                w.reference = j.arm == "C85" ? "explicit_fv_C85_richardson_cfl" + kf(c1) : score_name;
                const double cost_with_duty = j.predicted * (cfg.thermal ? 2.0 : 1.0) + 0.5;
                if (!cx.g.fits(cost_with_duty))
                {
                    w.status = "skipped_budget"; w.r.message = "predicted " + fmt(j.predicted) + " s";
                    write_row(cx.runs, cfg, w); continue;
                }
                const auto [can, flag] = cx.g.before_run(j.predicted);
                w.canary = can; w.thermal_flag = flag;
                if (j.arm == "N_fixed") w.r = newton_fixed(f, start, source, j.setting, T);
                else if (j.arm == "N_adapt") w.r = newton_adapt(f, start, source, j.setting, T);
                else if (j.arm == "C99") w.r = explicit_fv(f, start, source, 0.99, j.setting, T);
                else if (j.arm == "C85") w.r = explicit_fv(f, start, source, 0.85, j.setting, T);
                else w.r = trbdf2(f, start, source, j.setting, T);
                cx.g.after_run(w.r.elapsed);
                check_feasible(f, w.r);
                w.status = w.r.completed ? "completed"
                         : (w.r.message.rfind("invalid", 0) == 0 ? "invalid_supercritical" : "failed");

                if (w.r.completed)
                {
                    const std::uint64_t h = fingerprint(w.r.z);
                    if (fp.count(id) && fp[id] != h)
                    {
                        std::cerr << "FAIL: " << id << " fingerprint changed between repeats\n";
                        cx.failed = true; return 1;
                    }
                    fp[id] = h;
                    w.err = errors(w.r.z, j.arm == "C85" ? refC85 : score_ref, mask, f.relief);
                    if (j.arm == "C85") w.constitutive_rms = errors(w.r.z, score_ref, mask, f.relief).rms;
                    times[id].push_back(w.r.elapsed);
                    // Repeated-step check, T case, first repeat only (untimed).
                    if (rep == 1 && kase == "T")
                    {
                        bool ok = false;
                        auto feasible = [&](run_out r) { check_feasible(f, r); return r.completed; };
                        if (j.arm == "N_fixed") ok = feasible(newton_fixed(f, w.r.z, source, j.setting, std::min(j.setting, T)));
                        else if (j.arm == "N_adapt") ok = feasible(newton_adapt(f, w.r.z, source, j.setting, w.r.max_sub));
                        else if (j.arm == "I_trbdf2") ok = feasible(trbdf2(f, w.r.z, source, j.setting, w.r.max_sub));
                        else
                        {
                            auto o = explicit_fv_opts(f, source, j.arm == "C85" ? 0.85 : 0.99, j.setting); o.max_substeps = 1;
                            lsdtt::lsdtt_hillslope_explicit_fv_workspace ws;
                            const auto r = lsdtt::compute_hillslope_explicit_fv_transport(
                                to_raster(f.nr, f.nc, f.h, w.r.z), f.fixed, 1.0e12, o, &ws);
                            ok = std::isfinite(r.max_substep) && r.max_substep > 0.0 && all_finite(to_double(r.elevation));
                        }
                        w.next_ok = ok ? 1 : 0;
                    }
                    if (!first_rows.count(id)) first_rows[id] = w;
                }
                std::cout << "  rep " << rep << " " << std::setw(8) << j.arm << " " << j.name << "=" << j.setting
                          << "  " << w.r.elapsed << " s  rms/relief=" << w.err.rms_rel
                          << (w.thermal_flag ? "  [thermal]" : "") << "\n";
                write_row(cx.runs, cfg, w);
            }
        }

        // ---------------- matched-accuracy summary ----------------
        std::map<std::string, std::vector<std::pair<double, double>>> series;   // arm -> (err, median time)
        for (const auto& [id, w] : first_rows)
            series[w.arm].push_back({w.err.rms_rel, median(times[id])});
        double e_cell = NaN, t_cell = NaN;
        const std::string cid = "C99|" + fmt(0.9);
        if (first_rows.count(cid)) { e_cell = first_rows[cid].err.rms_rel; t_cell = median(times[cid]); }
        for (const auto& [arm, pts] : series)
        {
            const auto at_cell = time_at(pts, e_cell);
            cx.matched << problem << ',' << n << ',' << kase << ',' << arm << ",E_cell," << fmt(e_cell) << ','
                       << fmt(at_cell.first) << ',' << at_cell.second << ',' << fmt(t_cell) << '\n';
            for (double b : bands)
            {
                const bool rep_ok = std::find(reportable.begin(), reportable.end(), b) != reportable.end();
                const auto tb = rep_ok ? time_at(pts, b) : std::pair<double, std::string>{NaN, "below_gate_floor"};
                cx.matched << problem << ',' << n << ',' << kase << ',' << arm << ",band," << fmt(b) << ','
                           << fmt(tb.first) << ',' << tb.second << ',' << fmt(t_cell) << '\n';
            }
        }
        // Newton observed order: least squares of log err on log dt over the
        // fixed steps whose error sits 10x above the floor and dt <= 3125 yr.
        {
            std::vector<std::pair<double, double>> xy;
            double emin = NaN;
            for (const auto& [id, w] : first_rows)
            {
                if (w.arm != "N_fixed") continue;
                const double e = w.err.rms_rel;
                if (std::isfinite(e)) emin = std::isfinite(emin) ? std::min(emin, e) : e;
                if (w.setting <= 3125.0 && e > 10.0 * floor) xy.push_back({std::log(w.setting), std::log(e)});
            }
            double slope = NaN;
            if (xy.size() >= 2)
            {
                double mx = 0, my = 0; for (auto& p : xy) { mx += p.first; my += p.second; }
                mx /= xy.size(); my /= xy.size();
                double sxx = 0, sxy = 0; for (auto& p : xy) { sxx += (p.first - mx) * (p.first - mx); sxy += (p.first - mx) * (p.second - my); }
                slope = sxy / sxx;
            }
            if (cfg.arms.count("N_fixed"))
            {
                std::cout << "N_fixed observed order " << slope << " over " << xy.size()
                          << " points; smallest error " << emin << "\n";
                cx.matched << problem << ',' << n << ',' << kase << ",N_fixed,observed_order," << xy.size() << ','
                           << fmt(slope) << ",log_err_vs_log_dt," << fmt(emin) << '\n';
            }
        }
        cx.matched.flush();
    }
    return 0;
}

void write_manifest(const config& cfg, const fs::path& p, const guard& g)
{
    std::ofstream m(p, std::ios::app);
    std::ifstream cpu("/proc/cpuinfo"); std::string line, model; int cores = 0;
    while (std::getline(cpu, line))
    {
        if (model.empty() && line.rfind("model name", 0) == 0) model = line.substr(line.find(':') + 2);
        if (line.rfind("processor", 0) == 0) ++cores;
    }
    std::ifstream os("/proc/sys/kernel/osrelease"); std::string osr; std::getline(os, osr);
    const time_t now = std::time(nullptr);
    m << "run            : " << std::put_time(std::localtime(&now), "%Y-%m-%d %H:%M:%S") << "\n"
      << "tag            : " << cfg.tag << "\n"
      << "profile        : " << cfg.profile << (cfg.on_wsl ? " (WSL detected)" : "") << "\n"
      << "kernel         : " << osr << "\n"
      << "cpu            : " << model << " (" << cores << " logical)\n"
#ifdef __VERSION__
      << "compiler       : " << __VERSION__ << "\n"
#endif
      << "OMP_NUM_THREADS: " << (std::getenv("OMP_NUM_THREADS") ? std::getenv("OMP_NUM_THREADS") : "") << "\n"
      << "OMP_PROC_BIND  : " << (std::getenv("OMP_PROC_BIND") ? std::getenv("OMP_PROC_BIND") : "") << "\n"
      << "parameters     : K=" << K << " Sc=" << SC << " U_eff=" << U_EFF << " L=" << LENGTH
      << " interval=" << cfg.interval << " yr\n"
      << "repeats        : " << cfg.repeats << "  budget_s: " << cfg.budget_s
      << "  thermal safeguards: " << (cfg.thermal ? "on" : "off") << "\n"
      << "canary baseline: " << g.canary_baseline << " s\n"
      << "elapsed        : " << g.elapsed() << " s\n\n";
}

std::ofstream open_csv(const fs::path& p, const char* header)
{
    const bool fresh = !fs::exists(p);
    std::ofstream out(p, std::ios::app);
    out << std::setprecision(17);
    if (fresh) out << header;
    return out;
}

} // namespace

int main(int argc, char** argv)
{
    config cfg;
    try { cfg = parse(argc, argv); }
    catch (const std::exception& e) { std::cerr << "error: " << e.what() << "\n"; usage(); return 2; }

    // Single-threaded throughout; the solvers also receive n_threads = 1.
    setenv("OMP_NUM_THREADS", "1", 1);

    fs::create_directories(cfg.out_dir);
    guard g(cfg);
    std::cout << "P7 driver: profile " << cfg.profile << (cfg.on_wsl ? " (WSL)" : "")
              << ", budget " << (cfg.budget_s > 0 ? fmt(cfg.budget_s / 60.0) + " min" : "none")
              << ", thermal safeguards " << (cfg.thermal ? "on" : "off") << "\n";
    g.baseline();

    context cx{cfg, g, ref_cache{cfg.out_dir / "refs" / (cfg.profile + (cfg.smoke ? "_smoke" : ""))}, {}, {}, {}, {}};
    if (!cfg.dry_run)
    {
        cx.runs = open_csv(cfg.out_dir / ("p7_runs__" + cfg.tag + ".csv"), RUN_HEADER);
        cx.refs = open_csv(cfg.out_dir / ("p7_references__" + cfg.tag + ".csv"),
                           "problem,grid,case,reference,compared_with,gate,rms_m,rms_over_relief,max_abs_m,reportable_bands\n");
        cx.matched = open_csv(cfg.out_dir / ("p7_matched__" + cfg.tag + ".csv"),
                              "problem,grid,case,arm,kind,target_rms_over_relief,time_s,flag,explicit_fv_c99_cfl0.9_time_s\n");
        cx.limits = open_csv(cfg.out_dir / ("p7_step_limits__" + cfg.tag + ".csv"),
                             "problem,grid,case,time_yr,model,cfl_safety,max_r_driver,max_r_solver,ratio_match,"
                             "substep_yr,predicted_substep_yr,t_max_derived\n");
    }

    int rc = 0;
    try
    {
        for (const auto& p : cfg.problems)
            for (int n : cfg.grids)
                if ((rc = run_problem_grid(cx, p, n)) != 0) break;
    }
    catch (const std::exception& e) { std::cerr << "error: " << e.what() << "\n"; rc = 1; }

    if (!cfg.dry_run) write_manifest(cfg, cfg.out_dir / "p7_manifest.txt", g);
    if (cfg.dry_run)
    {
        std::cout << "\npredicted total " << kf(cx.dry_total / 60.0) << " min";
        if (cfg.budget_s > 0.0)
            std::cout << " against a " << kf(cfg.budget_s / 60.0) << " min budget"
                      << (cx.dry_total > cfg.budget_s ? ": runs beyond the budget will be skipped;"
                          " split with --problem/--case" : "");
        std::cout << "\n";
    }
    std::cout << "\nelapsed " << g.elapsed() << " s"
              << (cfg.budget_s > 0 ? " of " + fmt(cfg.budget_s) + " s budget" : "") << "\n";
    if (cx.failed) rc = 1;
    std::cout << (rc == 0 ? "P7 driver finished\n" : "P7 driver stopped on a failed check\n");
    return rc;
}
