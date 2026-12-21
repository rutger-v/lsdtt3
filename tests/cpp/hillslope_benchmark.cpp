// hillslope_benchmark.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

// =============================================================================
// Compute time against error for two ways of solving the Roering nonlinear hillslope
// law: RKL2 (the explicit finite-volume solver) and Q-imp (Perron 2011).
//
// How to run it: docs/developer_notes/benchmarking_lem_algorithms.md
//
// The two methods discretise space differently, so each is scored on its TIME error,
// against its own converged answer; the distance of each from the analytical steady
// state is reported separately. Every method's own accuracy knob is swept, cheapest
// setting first. An arm stops when its next setting would exceed --cap seconds.
//
// usage: lsdtt-hillslope-benchmark <out_dir> --problem strip|disc --grid N [options]
//        lsdtt-hillslope-benchmark <out_dir> --scaling [--grid N] [--threads 1,2,4]
// =============================================================================

#include "perron_fixtures.hpp"
#include "perron_qimp_fast.hpp"

#include "../../src/cpu/lsdtt_hillslope_explicit_fv_cpu.hpp"
#include "../../src/cpu/lsdtt_hillslope_newton_cpu.hpp"
#include "../../src/cpu/lsdtt_perron_qimp_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace fs = std::filesystem;
using namespace perron;
using field = std::vector<double>;
using solver_options = lsdtt::lsdtt_hillslope_explicit_fv_options;

namespace
{
using clock_type = std::chrono::steady_clock;
constexpr double NaN = std::numeric_limits<double>::quiet_NaN();
double since(clock_type::time_point t) { return std::chrono::duration<double>(clock_type::now() - t).count(); }

// Above the steepest slope of any case, so that the law is Roering's throughout.
constexpr double R_MATCH = 0.995;

struct config
{
    fs::path out;
    std::string problem;
    int grid = 0;
    std::vector<std::string> cases{"T", "S", "R", "N95", "N97"};
    std::vector<std::string> arms{"rkl2", "ftcs", "qimp_jacobi", "qimp_ilut", "qimp_direct"};
    double cap = 60.0;
    int repeats = 5;
    bool quick = false, scaling = false;
    std::vector<int> threads{1, 2, 4, 8};
};

std::string str(double v) { std::ostringstream s; s << std::setprecision(10) << v; return s.str(); }

std::vector<std::string> split(const std::string& s)
{
    std::vector<std::string> out; std::stringstream ss(s); std::string i;
    while (std::getline(ss, i, ',')) if (!i.empty()) out.push_back(i);
    return out;
}

lsdtt::lsdtt_raster_cpu to_raster(int nr, int nc, double h, const field& z)
{
    lsdtt::lsdtt_raster_meta m;
    m.n_rows = nr; m.n_cols = nc; m.cell_size = h; m.no_data_value = -9999.0;
    return lsdtt::lsdtt_raster_cpu(std::vector<float>(z.begin(), z.end()),
                                   std::vector<std::uint8_t>(z.size(), 1u), m);
}

solver_options explicit_options(const fixture& f, double U, int threads)
{
    solver_options o;
    o.D = K; o.Sc = SC; o.U = U; o.r_match = R_MATCH; o.cfl_safety = 0.9;
    o.boundary_conditions = f.bc; o.n_threads = threads; o.max_substeps = 2000000000;
    return o;
}

struct outcome
{
    field z;
    bool ok = false;
    double seconds = NaN, final_r = NaN;
    long long work = 0;          // flux evaluations, or linear iterations
    long long steps = 0, rejected = 0;
    std::string why;             // Q-imp: why it stopped
};

// The solver reads a float raster; its double state is taken from the workspace.
outcome explicit_run(const fixture& f, const field& start, double U, double T, const solver_options& o)
{
    const auto dem = to_raster(f.nr, f.nc, f.h, start);
    lsdtt::lsdtt_hillslope_explicit_fv_workspace ws;
    (void)U;
    outcome out;
    const auto t = clock_type::now();
    const auto r = lsdtt::compute_hillslope_explicit_fv_transport(dem, f.fixed, T, o, &ws);
    out.seconds = since(t);
    out.ok = r.completed;
    out.work = r.n_rate_evaluations;
    out.steps = r.n_substeps;
    out.rejected = r.n_rejected_supersteps;
    out.final_r = r.final_max_slope_ratio;
    out.z = std::move(ws.elevation);
    return out;
}

outcome rkl2(const fixture& f, const field& start, double U, double T, double tol, int stages,
             double cfl = 0.9, int threads = 1)
{
    auto o = explicit_options(f, U, threads);
    o.integrator = lsdtt::explicit_fv_integrator::rkl2;
    o.rkl2_error_tol = tol; o.rkl2_max_stages = stages; o.cfl_safety = cfl;
    return explicit_run(f, start, U, T, o);
}

outcome ftcs(const fixture& f, const field& start, double U, double T, double cfl)
{
    auto o = explicit_options(f, U, 1);
    o.cfl_safety = cfl;
    return explicit_run(f, start, U, T, o);
}

// `give_up`: abandon the run when it passes this many seconds.
// `reference`: a converged answer, not a timing; an iterative step that fails is
// taken with the direct solver instead, and counted.
outcome qimp(const fixture& f, const field& start, double U, double T, long long steps,
             qimp_solver s, double tol, double give_up = 1e30, bool reference = false)
{
    outcome out;
    out.z = start;
    const auto t = clock_type::now();
    qimp_fast q(f.nr, f.nc, f.h, K, SC, f.fixed, f.bc[0] == 'p', 1);
    out.ok = true;
    for (long long k = 0; k < steps && out.ok; ++k)
    {
        out.ok = reference ? q.step_reference(out.z, U, T / static_cast<double>(steps), tol)
                           : q.step(out.z, U, T / static_cast<double>(steps), s, tol);
        if (!out.ok) out.why = "step " + std::to_string(k + 1) + " of " + std::to_string(steps) + ": " + q.failure();
        if ((k & 15) == 15 && since(t) > give_up) { out.ok = false; out.why = "gave up after " + std::to_string(since(t)) + " s"; break; }
    }
    out.seconds = since(t);
    out.work = q.linear_iterations();
    out.steps = steps;
    out.rejected = q.direct_fallbacks();
    return out;
}

// RMS over evolving cells. A NaN anywhere gives NaN.
double rms(const fixture& f, const field& a, const field& b)
{
    if (a.size() != b.size()) return NaN;
    double s = 0.0; long n = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (!f.fixed[i]) { const double d = a[i] - b[i]; s += d * d; ++n; }
    return std::sqrt(s / n);
}

field extrapolate(const field& fine, const field& coarse)
{
    field out(fine.size());
    for (std::size_t i = 0; i < out.size(); ++i) out[i] = 2.0 * fine[i] - coarse[i];
    return out;
}

bool finite(const field& z)
{ return std::all_of(z.begin(), z.end(), [](double v) { return std::isfinite(v); }); }

// A fixed piece of work, to compare the machine's speed between and during jobs.
double canary()
{
    static const fixture f = make_p2(60);
    double best = 1e30;
    for (int k = 0; k < 2; ++k)
    {
        auto o = explicit_options(f, U_EFF, 1);
        o.max_substeps = 4000;
        lsdtt::lsdtt_hillslope_explicit_fv_workspace ws;
        const auto dem = to_raster(f.nr, f.nc, f.h, f.initial);
        const auto t = clock_type::now();
        (void)lsdtt::compute_hillslope_explicit_fv_transport(dem, f.fixed, 1e12, o, &ws);
        best = std::min(best, since(t));
    }
    return best;
}

double median(std::vector<double> v)
{
    std::sort(v.begin(), v.end());
    const std::size_t n = v.size();
    return n == 0 ? NaN : (n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]));
}

// The least time in which an arm reaches `target`, log-log interpolated between a run
// that meets it and the next cheaper one that does not. Flags: interpolated;
// at_cheapest (the cheapest setting already meets it: an upper bound); not_reached.
std::pair<double, std::string> time_to(std::vector<std::pair<double, double>> p, double target)
{
    std::sort(p.begin(), p.end(), [](const auto& a, const auto& b) { return a.second < b.second; });
    double best = std::numeric_limits<double>::infinity();
    std::string flag = "not_reached";
    for (std::size_t k = 0; k < p.size(); ++k)
    {
        if (!(p[k].first <= target)) continue;
        double t = p[k].second;
        std::string how = k == 0 ? "at_cheapest" : "interpolated";
        if (k > 0 && p[k - 1].first > target && p[k].first > 0.0)
        {
            const double w = (std::log(target) - std::log(p[k - 1].first))
                           / (std::log(p[k].first) - std::log(p[k - 1].first));
            t = std::exp(std::log(p[k - 1].second) + w * (std::log(t) - std::log(p[k - 1].second)));
        }
        if (t < best) { best = t; flag = how; }
    }
    return {std::isfinite(best) ? best : NaN, flag};
}

// Source (m/yr) whose steady state has slope ratio r at the fixed edge.
double source_for(const std::string& problem, double r)
{
    const double q = r / (1.0 - r * r) * K * SC;
    return problem == "disc" ? 2.0 * q / (0.5 * LENGTH) : q / (0.5 * LENGTH);
}

struct setup { double U0, U1, T; bool rough; std::string text; };

setup make_case(const std::string& c, const std::string& problem)
{
    if (c == "T") return {0.0, U_EFF, 250000.0, false, "flat start, uplift U"};
    if (c == "S") return {U_EFF, 2.0 * U_EFF, 25000.0, false, "steady at U, uplift 2U"};
    if (c == "R") return {U_EFF, 2.0 * U_EFF, 25000.0, true, "steady at U plus 0.1 m noise, uplift 2U"};
    const double r = c == "N95" ? 0.95 : 0.97;
    const double U = source_for(problem, r);
    return {0.4 * U, U, c == "N95" ? 10000.0 : 5000.0, false, "steady at 0.4 U, uplift U, steepest slope approaches " + str(r) + " Sc"};
}

int run_job(const config& cfg)
{
    const fixture f = cfg.problem == "strip" ? make_p1(cfg.grid) : make_p2(cfg.grid);
    const int n = cfg.grid;
    const bool small = n <= 150;
    const long cells = std::count(f.fixed.begin(), f.fixed.end(), 0);
    std::ofstream runs(cfg.out / "hb_runs.csv"), refs(cfg.out / "hb_references.csv"), matched(cfg.out / "hb_time_to_error.csv");
    runs << "problem,grid,evolving_cells,case,arm,setting,repeat,ok,seconds,rms_over_relief,rms_m,steps,work,rejected,canary_s\n";
    refs << "problem,grid,case,check,value,limit,verdict\n";
    matched << "problem,grid,case,arm,target_rms_over_relief,seconds,flag\n";
    runs << std::setprecision(10); refs << std::setprecision(10); matched << std::setprecision(10);
    bool failed = false;
    auto gate = [&](const std::string& c, const std::string& what, double value, double limit)
    {
        const bool report_only = std::isinf(limit);
        const bool ok = report_only ? std::isfinite(value) : value <= limit;
        refs << cfg.problem << ',' << n << ',' << c << ',' << what << ',' << value << ',' << limit << ','
             << (report_only ? "report" : ok ? "pass" : "FAIL") << std::endl;
        std::cout << "  " << what << " = " << value << (ok ? "" : "   FAIL") << std::endl;
        if (!ok) failed = true;
    };
    const double none = std::numeric_limits<double>::infinity();

    std::cout << cfg.problem << ' ' << n << ": " << cells << " evolving cells, h = " << f.h << " m, canary "
              << canary() << " s" << std::endl;

    // The fast Q-imp must be Q-imp. (The library's 2-D step wants fixed edges: disc only.)
    if (cfg.problem == "disc")
    {
        field a = f.exact;
        qimp_fast q(f.nr, f.nc, f.h, K, SC, f.fixed, false, 1);
        const bool ok = q.step(a, 2.0 * U_EFF, 500.0, qimp_solver::direct, 1e-12);
        lsdtt::lsdtt_perron_qimp_options o;
        o.K = K; o.U = 2.0 * U_EFF; o.Sc = SC; o.dx = o.dy = f.h; o.dt = 500.0;
        const auto r = lsdtt::compute_perron_qimp_step_2d(f.exact, f.nr, f.nc, f.fixed, f.exact, o);
        double m = ok && r.completed ? 0.0 : NaN;
        for (std::size_t i = 0; i < a.size(); ++i) m = std::max(m, std::fabs(a[i] - r.elevation[i]));
        gate("-", "fast_qimp_step_minus_library_m", m, 1e-9);
    }
    // Each linear solver must give the same step. If the iterative ones cannot (a
    // library that behaves differently, for example), every Q-imp number would be
    // missing, so stop now rather than after hours.
    {
        const fixture& g = f;
        field d = g.exact;
        for (std::size_t i = 0; i < d.size(); ++i) if (!g.fixed[i]) d[i] *= 0.9;
        for (const double dt : {100.0, 5000.0})
        {
            field z0 = d;
            qimp_fast q(g.nr, g.nc, g.h, K, SC, g.fixed, g.bc[0] == 'p', 1);
            const bool ok0 = q.step(z0, 2.0 * U_EFF, dt, qimp_solver::direct, 0.0);
            for (const auto& [solver, name] : {std::pair<qimp_solver, std::string>{qimp_solver::jacobi, "jacobi"},
                                                {qimp_solver::ilut, "ilut"}})
            {
                field z1 = d;
                qimp_fast p(g.nr, g.nc, g.h, K, SC, g.fixed, g.bc[0] == 'p', 1);
                const bool ok1 = p.step(z1, 2.0 * U_EFF, dt, solver, 1e-10);
                if (!ok0 || !ok1) std::cout << "  Q-imp " << name << " step failed: " << (ok1 ? q.failure() : p.failure()) << std::endl;
                gate("-", "qimp_" + name + "_step_minus_direct_dt" + str(dt) + "_m", ok0 && ok1 ? rms(g, z0, z1) : NaN, 1e-7);
            }
        }
        if (failed) { std::cerr << "FAIL: the Q-imp linear solvers disagree; stopping\n"; return 1; }
    }

    for (const std::string& name : cfg.cases)
    {
        const setup c = make_case(name, cfg.problem);
        const double T = cfg.quick ? 0.1 * c.T : c.T;
        std::cout << "\ncase " << name << ": " << c.text << std::endl;

        field start = f.initial;
        if (c.U0 > 0.0) start = rkl2(f, f.initial, c.U0, 3.0e6, 1e-3, 401).z;
        if (c.rough)
        {
            std::mt19937 rng(17);
            for (std::size_t i = 0; i < start.size(); ++i)
                if (!f.fixed[i]) start[i] += 0.1 * (static_cast<double>(rng() % 2001) / 1000.0 - 1.0);
        }
        for (double& v : start) v = static_cast<double>(static_cast<float>(v));   // what both methods start from

        // ---- converged answers -------------------------------------------------
        const outcome fine = rkl2(f, start, c.U1, T, 1e-9, 51, 0.5);
        const outcome coarse = rkl2(f, start, c.U1, T, 1e-8, 51, 0.5);
        if (!fine.ok || !coarse.ok || !finite(fine.z)) { std::cerr << "FAIL: RKL2 reference\n"; return 1; }
        double relief = 0.0;
        for (std::size_t i = 0; i < fine.z.size(); ++i) if (!f.fixed[i]) relief = std::max(relief, fine.z[i]);
        std::cout << "  relief " << relief << " m, steepest slope at the end " << fine.final_r << " Sc" << std::endl;
        gate(name, "final_max_slope_ratio", fine.final_r, R_MATCH);
        gate(name, "relief_m", relief, none);
        gate(name, "rkl2_reference_self_consistency", rms(f, fine.z, coarse.z) / relief, 1e-6);
        if (n <= 100)
        {
            // Independent of RKL2: forward Euler extrapolated, and fully implicit Newton.
            const double cfl = n <= 25 ? 0.005 : n <= 50 ? 0.02 : 0.05;
            const field e = extrapolate(ftcs(f, start, c.U1, T, cfl).z, ftcs(f, start, c.U1, T, 2.0 * cfl).z);
            gate(name, "rkl2_reference_minus_ftcs_extrapolated", rms(f, fine.z, e) / relief, 1e-5);
        }
        if (n <= 50)
        {
            std::vector<field> z;
            bool ok = true;
            for (int steps : {250, 500})
            {
                lsdtt::lsdtt_hillslope_newton_transient_options o;
                o.newton.D = static_cast<float>(K); o.newton.U = static_cast<float>(c.U1); o.newton.Sc = static_cast<float>(SC);
                o.newton.boundary_conditions = f.bc; o.newton.residual_tol = 1e-10; o.newton.n_threads = 1;
                o.dt_init = o.dt_max = static_cast<float>(T / steps);
                const auto r = lsdtt::compute_hillslope_newton_transient(
                    to_raster(f.nr, f.nc, f.h, start), f.fixed, static_cast<float>(T), o);
                ok = ok && r.converged;
                z.emplace_back(r.elevation.get_data().begin(), r.elevation.get_data().end());
            }
            gate(name, "rkl2_reference_minus_newton_extrapolated",
                 ok ? rms(f, fine.z, extrapolate(z[1], z[0])) / relief : NaN, c.rough || name == "T" ? 1e-3 : 2e-4);
        }

        const long long q_steps = small ? 4096 : 1024;
        std::vector<outcome> qr;
        bool q_ok = true;
        for (long long s : {q_steps / 2, q_steps, 2 * q_steps})
        {
            qr.push_back(qimp(f, start, c.U1, T, s, qimp_solver::jacobi, 1e-10, 40.0 * cfg.cap, true));
            if (qr.back().rejected > 0)
                std::cout << "  Q-imp reference, " << s << " steps: " << qr.back().rejected
                          << " taken with the direct solver" << std::endl;
            q_ok = q_ok && qr.back().ok;
            if (!q_ok) break;
        }
        field q_ref;
        if (q_ok)
        {
            q_ref = extrapolate(qr[2].z, qr[1].z);
            gate(name, "qimp_reference_self_consistency", rms(f, q_ref, extrapolate(qr[1].z, qr[0].z)) / relief, none);
            gate(name, "qimp_converged_minus_rkl2_converged", rms(f, q_ref, fine.z) / relief, none);
        }
        else
        {
            std::cout << "  Q-imp has no converged answer: " << qr.back().why << std::endl;
            refs << cfg.problem << ',' << n << ',' << name << ",qimp_reference,nan,inf,FAILED_TO_RUN" << std::endl;
        }

        // ---- timed runs ---------------------------------------------------------
        double limit = cfg.cap;                       // seconds, for the arms other than RKL2
        struct job { std::string arm, setting; std::function<outcome()> run; };
        std::map<std::string, std::vector<job>> sweep;
        for (double tol : {1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5})
            sweep["rkl2"].push_back({"rkl2", str(tol), [&, tol] { return rkl2(f, start, c.U1, T, tol, 201); }});
        for (double cfl : {0.9, 0.45})
            sweep["ftcs"].push_back({"ftcs", str(cfl), [&, cfl] { return ftcs(f, start, c.U1, T, cfl); }});
        for (long long s = 1; s <= q_steps; s *= 2)
        {
            sweep["qimp_jacobi"].push_back({"qimp_jacobi", str(static_cast<double>(s)), [&, s] { return qimp(f, start, c.U1, T, s, qimp_solver::jacobi, 1e-7, 2.0 * limit); }});
            sweep["qimp_ilut"].push_back({"qimp_ilut", str(static_cast<double>(s)), [&, s] { return qimp(f, start, c.U1, T, s, qimp_solver::ilut, 1e-7, 2.0 * limit); }});
            sweep["qimp_direct"].push_back({"qimp_direct", str(static_cast<double>(s)), [&, s] { return qimp(f, start, c.U1, T, s, qimp_solver::direct, 0.0, 2.0 * limit); }});
        }
        std::map<std::string, std::vector<std::pair<double, double>>> points;
        std::map<std::string, bool> done;
        // RKL2 first. Then the others, interleaved: each arm's k-th setting in turn. An arm
        // stops once a run takes RATIO times RKL2's most accurate one, which bounds the
        // ratio without waiting for it.
        const double RATIO = 30.0;
        std::vector<std::string> order = cfg.arms;
        std::stable_partition(order.begin(), order.end(), [](const std::string& a) { return a == "rkl2"; });
        for (int pass = 0; pass < 2; ++pass)
        for (std::size_t k = 0; k < 16; ++k)
        {
            const double can = canary();
            for (const std::string& arm : order)
            {
                const bool is_q = arm.rfind("qimp", 0) == 0;
                if ((arm == "rkl2") != (pass == 0)) continue;
                if (k >= sweep[arm].size() || done[arm] || (is_q && !q_ok)) continue;
                if (!small && (arm == "ftcs" || arm == "qimp_direct")) continue;
                const job& j = sweep[arm][k];
                std::vector<double> times;
                field first;
                double e = NaN;
                for (int rep = 1; rep <= cfg.repeats; ++rep)
                {
                    const outcome r = j.run();
                    const bool ok = r.ok && finite(r.z);
                    if (rep == 1) { first = r.z; e = ok ? rms(f, r.z, is_q ? q_ref : fine.z) : NaN; }
                    if (rep == 1 && !ok && !r.why.empty()) std::cout << "  " << arm << ' ' << j.setting << " stopped: " << r.why << std::endl;
                    else if (std::memcmp(first.data(), r.z.data(), first.size() * sizeof(double)) != 0)
                    { std::cerr << "FAIL: " << arm << ' ' << j.setting << " is not repeatable\n"; failed = true; }
                    times.push_back(r.seconds);
                    runs << cfg.problem << ',' << n << ',' << cells << ',' << name << ',' << arm << ',' << j.setting << ','
                         << rep << ',' << (ok ? 1 : 0) << ',' << r.seconds << ',' << e / relief << ',' << e << ','
                         << r.steps << ',' << r.work << ',' << r.rejected << ',' << can << std::endl;
                    if (!ok) break;
                    if (r.seconds > 0.5 && rep >= 3) break;
                    if (r.seconds > 5.0 && rep >= 2) break;
                }
                const double t = median(times);
                std::cout << "  " << std::setw(12) << arm << ' ' << std::setw(7) << j.setting << "  " << t << " s  error "
                          << e / relief << (std::isfinite(e) ? "" : "  (did not run)") << std::endl;
                if (std::isfinite(e)) points[arm].push_back({e / relief, t});
                if (arm == "rkl2") limit = std::min(cfg.cap, std::max(0.05, RATIO * t));
                if (2.0 * t > (arm == "rkl2" ? cfg.cap : limit)) done[arm] = true;
                // More than accurate enough: finer settings would only cost time.
                if (std::isfinite(e) && e / relief < 2e-6) done[arm] = true;
            }
        }
        for (const std::string& arm : cfg.arms)
        {
            if (!small && (arm == "ftcs" || arm == "qimp_direct")) continue;
            for (double target : {1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 1e-5})
            {
                const auto t = time_to(points[arm], target);
                matched << cfg.problem << ',' << n << ',' << name << ',' << arm << ',' << target << ',' << t.first << ','
                        << t.second << std::endl;
            }
        }
    }

    // ---- distance of each method's steady state from the analytical one -----------
    for (double U : {U_EFF, source_for(cfg.problem, 0.95)})
    {
        const fixture a = cfg.problem == "strip" ? make_p1(n, U) : make_p2(n, U);
        field guess = a.exact;
        for (std::size_t i = 0; i < guess.size(); ++i) if (a.fixed[i]) guess[i] = a.exact[i];
        const outcome r = rkl2(a, guess, U, 2.0e6, 1e-5, 401);
        const outcome q = qimp(a, guess, U, 2.0e6, 400, qimp_solver::jacobi, 1e-10, 10.0 * cfg.cap, true);
        gate("steady_U" + str(U), "rkl2_steady_minus_analytical", rms(a, r.z, a.exact) / a.relief, none);
        if (q.ok) gate("steady_U" + str(U), "qimp_steady_minus_analytical", rms(a, q.z, a.exact) / a.relief, none);
        else
        {
            std::cout << "  Q-imp steady state failed: " << q.why << std::endl;
            refs << cfg.problem << ',' << n << ",steady_U" << U << ",qimp_steady,nan,inf,FAILED_TO_RUN" << std::endl;
        }
    }
    return failed ? 1 : 0;
}

// Cost of one 100 yr step against grid size and threads, on hills 20 cells wide
// between lowering channels (h = 2 m, D = 0.01, Sc = 0.8). No error is measured.
int run_scaling(const config& cfg)
{
    std::ofstream out(cfg.out / "hb_scaling.csv");
    out << "grid,cells,threads,target_slope_ratio,method,seconds_per_step,work_per_step,ok\n" << std::setprecision(8);
    const std::vector<int> grids = cfg.grid > 0 ? std::vector<int>{cfg.grid} : std::vector<int>{500, 1000, 2000};
    for (int n : grids)
        for (double rt : {0.8, 0.95})
        {
            const double h = 2.0, D = 0.01, Sc = 0.8, E = rt / (1.0 - rt * rt) * D * Sc / (9.5 * h);
            field p(21, 0.0);
            for (int c = 1; c <= 10; ++c)
            {
                const double q = E * (10.0 * h - (c - 0.5) * h) / (D * Sc);
                p[c] = p[c - 1] + h * Sc * (std::sqrt(1.0 + 4.0 * q * q) - 1.0) / (2.0 * q);
                p[20 - c] = p[c];
            }
            const std::size_t N = static_cast<std::size_t>(n) * n;
            field z(N);
            std::vector<std::uint8_t> fixed(N);
            for (int r = 0; r < n; ++r)
                for (int c = 0; c < n; ++c)
                {
                    const std::size_t i = static_cast<std::size_t>(r) * n + c;
                    const int e = std::min({r, n - 1 - r, n - 1 - c, 10});
                    fixed[i] = c % 20 == 0 || r == 0 || c == 0 || r == n - 1 || c == n - 1;
                    z[i] = fixed[i] ? 0.0 : std::min(p[static_cast<std::size_t>(c % 20)], p[static_cast<std::size_t>(e)]);
                }
            for (int th : cfg.threads)
            {
#ifdef _OPENMP
                omp_set_num_threads(th);      // Eigen's sparse products
#endif
                solver_options o;
                o.D = D; o.Sc = Sc; o.r_match = R_MATCH; o.cfl_safety = 0.9; o.boundary_conditions = "nnnn";
                o.n_threads = th; o.max_substeps = 2000000000;
                o.source_rate.assign(N, 0.0);
                for (std::size_t i = 0; i < N; ++i) if (fixed[i]) o.source_rate[i] = -E;
                for (const std::string m : {"rkl2", "ftcs", "qimp_jacobi"})
                {
                    double t = 0.0; long long work = 0; bool ok = true;
                    const int warm = 5, timed = 3;
                    if (m == "qimp_jacobi")
                    {
                        field y = z, fx = z;
                        qimp_fast q(n, n, h, D, Sc, fixed, false, th);
                        for (int k = 0; k < warm + timed && ok; ++k)
                        {
                            for (std::size_t i = 0; i < N; ++i) if (fixed[i]) fx[i] = -E * 100.0 * (k + 1);
                            const long long w0 = q.linear_iterations();
                            const auto t0 = clock_type::now();
                            ok = q.step(y, 0.0, 100.0, qimp_solver::jacobi, 1e-7, &fx);
                            if (k >= warm) { t += since(t0); work += q.linear_iterations() - w0; }
                        }
                    }
                    else
                    {
                        o.integrator = m == "rkl2" ? lsdtt::explicit_fv_integrator::rkl2 : lsdtt::explicit_fv_integrator::ftcs;
                        auto d = to_raster(n, n, h, z);
                        lsdtt::lsdtt_hillslope_explicit_fv_workspace ws;
                        for (int k = 0; k < warm + timed; ++k)
                        {
                            const auto t0 = clock_type::now();
                            auto r = lsdtt::compute_hillslope_explicit_fv_transport(d, fixed, 100.0, o, &ws);
                            if (k >= warm) { t += since(t0); work += r.n_rate_evaluations; }
                            ok = ok && r.completed;
                            d = std::move(r.elevation);
                        }
                    }
                    out << n << ',' << N << ',' << th << ',' << rt << ',' << m << ',' << t / timed << ',' << work / timed << ',' << (ok ? 1 : 0) << std::endl;
                    std::cout << "grid " << n << " r " << rt << " threads " << th << ' ' << std::setw(12) << m << ' ' << t / timed
                              << " s per step" << (ok ? "" : "  FAILED TO RUN") << std::endl;
                }
            }
        }
    return 0;
}

void manifest(const config& cfg)
{
    std::ofstream m(cfg.out / "hb_manifest.txt");
    std::ifstream cpu("/proc/cpuinfo");
    std::string line, model;
    while (std::getline(cpu, line)) if (line.rfind("model name", 0) == 0) { model = line.substr(line.find(':') + 2); break; }
    const std::time_t now = std::time(nullptr);
    m << "run      : " << std::put_time(std::localtime(&now), "%Y-%m-%d %H:%M:%S") << "\ncpu      : " << model
#ifdef __VERSION__
      << "\ncompiler : " << __VERSION__
#endif
      << "\nproblem  : " << cfg.problem << " grid " << cfg.grid << (cfg.scaling ? " (scaling)" : "")
      << "\ncap_s    : " << cfg.cap << "  repeats " << cfg.repeats << (cfg.quick ? "  QUICK" : "")
      << "\nlaw      : K " << K << " Sc " << SC << " U " << U_EFF << " L " << LENGTH << " r_match " << R_MATCH << "\n";
}

void usage()
{
    std::cout <<
        "usage: lsdtt-hillslope-benchmark <out_dir> --problem strip|disc --grid N [options]\n"
        "       lsdtt-hillslope-benchmark <out_dir> --scaling [--grid N] [--threads 1,2,4,8]\n"
        "  --cases T,S,R,N95,N97\n"
        "  --arms rkl2,ftcs,qimp_jacobi,qimp_ilut,qimp_direct   (grids above 150: no ftcs, qimp_direct)\n"
        "  --cap S        longest timed run, s (default 60). An arm also stops at 30 times the time of\n"
        "                 RKL2's most accurate run\n"
        "  --repeats N    default 5; fewer for runs over 2 s and 20 s\n"
        "  --quick        one tenth of the interval, cap 2 s, one repeat: a check, not a result\n"
        "The output directory must not already hold results.\n";
}
} // namespace

int main(int argc, char** argv)
{
    config cfg;
    try
    {
        if (argc < 2 || std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h") { usage(); return argc < 2 ? 2 : 0; }
        cfg.out = argv[1];
        for (int i = 2; i < argc; ++i)
        {
            const std::string a = argv[i];
            auto next = [&]() -> std::string {
                if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
                return argv[++i]; };
            if (a == "--problem") cfg.problem = next();
            else if (a == "--grid") cfg.grid = std::stoi(next());
            else if (a == "--cases") cfg.cases = split(next());
            else if (a == "--arms") cfg.arms = split(next());
            else if (a == "--cap") cfg.cap = std::stod(next());
            else if (a == "--repeats") cfg.repeats = std::stoi(next());
            else if (a == "--quick") cfg.quick = true;
            else if (a == "--scaling") cfg.scaling = true;
            else if (a == "--threads") { cfg.threads.clear(); for (const auto& t : split(next())) cfg.threads.push_back(std::stoi(t)); }
            else throw std::invalid_argument("unknown option " + a);
        }
        if (!cfg.scaling && ((cfg.problem != "strip" && cfg.problem != "disc") || cfg.grid < 10))
            throw std::invalid_argument("give --problem strip|disc and --grid N (N >= 10), or --scaling");
        for (const auto& c : cfg.cases)
            if (c != "T" && c != "S" && c != "R" && c != "N95" && c != "N97") throw std::invalid_argument("unknown case " + c);
        for (const auto& a : cfg.arms)
            if (a != "rkl2" && a != "ftcs" && a != "qimp_jacobi" && a != "qimp_ilut" && a != "qimp_direct")
                throw std::invalid_argument("unknown arm " + a);
        if (cfg.quick) { cfg.cap = 2.0; cfg.repeats = 1; }
        if (fs::exists(cfg.out / "hb_manifest.txt"))
            throw std::invalid_argument("the output directory already holds results: " + cfg.out.string());
        fs::create_directories(cfg.out);
    }
    catch (const std::exception& e) { std::cerr << "error: " << e.what() << "\n"; usage(); return 2; }

    manifest(cfg);
    const auto t = clock_type::now();
    int rc = 1;
    try { rc = cfg.scaling ? run_scaling(cfg) : run_job(cfg); }
    catch (const std::exception& e) { std::cerr << "error: " << e.what() << "\n"; }
    std::cout << "\nelapsed " << since(t) << " s\n" << (rc == 0 ? "hillslope benchmark finished\n" : "hillslope benchmark finished WITH FAILED CHECKS\n");
    std::ofstream(cfg.out / "hb_manifest.txt", std::ios::app) << "elapsed  : " << since(t) << " s\nexit     : " << rc << "\n";
    return rc;
}
