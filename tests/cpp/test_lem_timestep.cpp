// test_lem_timestep.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Timestep control for the coupled LEM.
//
// The defect this guards against is unusually nasty: both solvers in a coupled
// run are unconditionally STABLE, so a timestep far too large for ACCURACY
// produces no error, no warning, and a landscape that converges to ~99% of the
// uplift rate while its hillslope length is wrong by 5.7x. Nothing about the
// output looks wrong.
//
//   D1  The check FIRES on the measured-bad configuration and is SILENT on the
//       measured-good ones. A warning that cries wolf gets ignored.
//   D2  A flat surface carries no gradient, so the check says nothing rather than
//       inventing a reference -- otherwise every diamond-square run would warn.
//   D3  The suggested timestep, fed back in, satisfies the criterion.
//   D4  The controller SHRINKS on overshoot and stops once inside target.
//   D5  It shrinks faster than it grows -- an oversized step corrupts the
//       landscape, an undersized one only costs time.
//   D6  It respects its floor.
//
//   D7  Float rounding: the bound matches hand-computed float spacings, the
//       suggested timestep is the smallest that passes, masked cells and a zero
//       rate are ignored, and the monitor warns once, not every step.
//   D8  The bound describes the real LEM: pure uplift by run_lem_step loses the
//       signal entirely where the bound says it can, and not where it does not.
//
// Usage: lsdtt-test-lem-timestep
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_lem_cpu.hpp"
#include "../../src/cpu/lsdtt_lem_timestep_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"

namespace
{
int g_checks = 0, g_failures = 0;

void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok) { ++g_failures; std::cout << "  FAIL: " << what << "\n"; }
    else     { std::cout << "  ok  : " << what << "\n"; }
}

constexpr int NR = 60, NC = 60;
constexpr float H = 5.0f;

lsdtt::lsdtt_raster_meta meta()
{
    lsdtt::lsdtt_raster_meta m;
    m.n_rows = NR; m.n_cols = NC; m.cell_size = H;
    return m;
}

// A surface with a KNOWN median gradient, so the criterion can be checked against
// arithmetic rather than against whatever a fixture happens to produce.
lsdtt::lsdtt_raster_cpu ramp(double slope)
{
    std::vector<float>   z(static_cast<std::size_t>(NR) * NC);
    std::vector<uint8_t> mask(z.size(), 1);
    for (int r = 0; r < NR; ++r)
        for (int c = 0; c < NC; ++c)
            z[static_cast<std::size_t>(r) * NC + c] =
                static_cast<float>(slope * H * r);
    return lsdtt::lsdtt_raster_cpu(std::move(z), std::move(mask), meta());
}

lsdtt::lsdtt_raster_cpu flat()
{
    std::vector<float>   z(static_cast<std::size_t>(NR) * NC, 0.0f);
    std::vector<uint8_t> mask(z.size(), 1);
    return lsdtt::lsdtt_raster_cpu(std::move(z), std::move(mask), meta());
}
} // namespace

int main()
{
    using namespace lsdtt;
    std::cout << "\n=== coupled-LEM timestep control ===\n";

    const double U = 4.0e-4;
    const auto dem = ramp(0.6);          // cell relief = 5 m * 0.6 = 3 m

    std::cout << "\n-- D1: fires on the bad case, silent on the good ones --\n";
    {
        // The measured table: 5,000 yr clean, 20,000 yr artefact.
        const auto good = diagnose_lem_timestep(dem, U, 5000.0);
        const auto bad  = diagnose_lem_timestep(dem, U, 20000.0);

        std::cout << "     dt= 5000: ratio " << good.ratio << "\n";
        std::cout << "     dt=20000: ratio " << bad.ratio << "\n";
        check(!good.too_large && good.warning.empty(),
              "silent at dt = 5000, which measured clean (4.4% roughness)");
        check(bad.too_large && !bad.warning.empty(),
              "warns at dt = 20000, which measured 12.2% roughness and L_h out by 5.7x");
        check(std::fabs(bad.ratio - 2.676) < 0.05,
              "and the reported ratio matches the arithmetic (U*dt / dx*S)");
    }

    std::cout << "\n-- D2: a flat surface has no reference, so say nothing --\n";
    {
        const auto d = diagnose_lem_timestep(flat(), U, 1.0e6);
        check(!d.too_large && d.warning.empty(),
              "no warning on a flat start even at an absurd dt");
        check(d.reference_slope == 0.0, "and no gradient is invented");
    }

    std::cout << "\n-- D3: the suggested timestep satisfies the criterion --\n";
    {
        const auto bad = diagnose_lem_timestep(dem, U, 20000.0);
        const auto redo = diagnose_lem_timestep(dem, U, bad.suggested_dt_yr);
        std::cout << "     suggested " << bad.suggested_dt_yr << " yr -> ratio "
                  << redo.ratio << "\n";
        check(!redo.too_large, "feeding the suggestion back in clears the warning");
    }

    std::cout << "\n-- D4/D5/D6: the controller --\n";
    {
        lsdtt_lem_timestep_controller_options o;
        lsdtt_lem_timestep_controller tc(20000.0, o);

        // An overshooting step: 8 m of movement against 3 m of cell relief.
        const double dt1 = tc.update(8.0, dem);
        check(dt1 < 20000.0, "shrinks after an overshooting step ("
              + std::to_string(dt1) + " yr)");
        check(tc.last_ratio() > o.target_ratio, "and records the overshoot");

        // Drive it the way a real run does: movement is PROPORTIONAL to the step,
        // so the achieved ratio rises as dt grows and the loop has a fixed point.
        // Feeding a constant movement instead (as an earlier version of this test
        // did) is unphysical -- the ratio can then never rise to meet the target,
        // and the controller walks to the floor with nothing to pull it back.
        //
        // c is chosen so that the ORIGINAL dt of 20000 yr sits at ratio 0.5,
        // inside the dead band, and the post-overshoot dt of 10000 sits at 0.25,
        // below the grow threshold. The controller should therefore climb back.
        const double cell_relief = 3.0;
        const double c = 0.5 * cell_relief / 20000.0;
        double dt = dt1;
        for (int i = 0; i < 200; ++i) dt = tc.update(c * dt, dem);
        check(tc.n_shrinks() >= 1, "shrank at least once");
        check(dt > dt1, "grows back once steps are comfortable again ("
              + std::to_string(dt1) + " -> " + std::to_string(dt) + " yr)");
        check(tc.last_ratio() <= o.target_ratio,
              "and settles without violating the criterion (ratio "
              + std::to_string(tc.last_ratio()) + ")");
        const double settled = tc.update(c * dt, dem);
        check(settled == dt, "holds a steady step once converged ("
              + std::to_string(settled) + " yr)");

        // D5: asymmetry. One overshoot must undo more than one growth step adds.
        lsdtt_lem_timestep_controller a(1000.0, o), b(1000.0, o);
        a.update(8.0, dem);                   // one big overshoot
        b.update(0.1 * 3.0, dem);             // one comfortable step
        const double shrunk = 1000.0 - a.dt();
        const double grown  = b.dt() - 1000.0;
        std::cout << "     one overshoot removes " << shrunk
                  << " yr; one comfortable step adds " << grown << " yr\n";
        check(shrunk > grown,
              "shrinks faster than it grows -- an oversized step corrupts the "
              "landscape, an undersized one only costs time");

        // D6: floor.
        lsdtt_lem_timestep_controller f(1000.0, o);
        for (int i = 0; i < 100; ++i) f.update(1000.0, dem);   // absurd overshoot
        check(f.dt() >= 1000.0 / 100.0 - 1e-9,
              "never falls below the floor (" + std::to_string(f.dt()) + " yr)");
    }

    std::cout << "\n-- D7: float rounding sets a lower limit on the timestep --\n";
    {
        auto flat = [](float z)
        {
            return lsdtt_raster_cpu(std::vector<float>(NR * NC, z),
                                    std::vector<std::uint8_t>(NR * NC, 1), meta());
        };
        auto near = [](double a, double b) { return std::fabs(a / b - 1.0) < 1e-12; };

        // Spacings are exact powers of two: 2^-14 on [512, 1024), 2^-13 on [1024, 2048).
        const auto a = diagnose_lem_float_rounding(flat(1000.0f), 1e-4, 0.0, 100.0);
        check(a.float_spacing_m == std::ldexp(1.0, -14), "spacing at 1000 m is 2^-14 m");
        check(near(a.bound, 1.5 * std::ldexp(1.0, -14) / 1e-2),
              "bound = 3 spacings / (2 U dt)");
        check(!a.too_small && a.warning.empty(), "0.92% at 1000 m, 1e-4 m/yr, 100 yr: silent");
        check(diagnose_lem_float_rounding(flat(1024.0f), 1e-4, 0.0, 100.0).too_small,
              "the same run at 1024 m, where the spacing doubles, is warned about");
        check(near(diagnose_lem_float_rounding(flat(-1000.0f), 1e-4, 0.0, 100.0).bound, a.bound),
              "depth below datum counts like elevation above it");

        const auto b = diagnose_lem_float_rounding(flat(1000.0f), 1e-4, 0.0, 10.0);
        check(b.too_small && !b.warning.empty(), "10 yr at 1000 m is warned about");
        check(!diagnose_lem_float_rounding(flat(1000.0f), 1e-4, 0.0, b.minimum_dt_yr * 1.0001).too_small
              && diagnose_lem_float_rounding(flat(1000.0f), 1e-4, 0.0, b.minimum_dt_yr * 0.9999).too_small,
              "the suggested timestep is the smallest that passes ("
              + std::to_string(b.minimum_dt_yr) + " yr)");
        check(near(diagnose_lem_float_rounding(flat(1000.0f), 0.0, 1e-4, 10.0).bound, b.bound)
              && near(diagnose_lem_float_rounding(flat(1000.0f), 5e-5, 5e-5, 10.0).bound, b.bound),
              "base-level fall counts like uplift, and the two add");
        check(!diagnose_lem_float_rounding(flat(1000.0f), 0.0, 0.0, 1.0).too_small,
              "no uplift or base-level fall: nothing to compare with, so silent");

        std::vector<float> mz(NR * NC, 10.0f);
        std::vector<std::uint8_t> mm(NR * NC, 1);
        mz[5] = 8000.0f; mm[5] = 0;
        mz[6] = std::nanf("");
        const lsdtt_raster_cpu m(std::move(mz), std::move(mm), meta());
        check(diagnose_lem_float_rounding(m, 1e-4, 0.0, 100.0).max_abs_elevation_m == 10.0,
              "masked and non-finite cells are ignored");

        // Monitor.
        lsdtt_lem_rounding_monitor mon(100);
        const lsdtt_raster_cpu hi = flat(1000.0f);
        check(mon.update(hi, 1e-4, 0.0, 10.0), "monitor warns on the first bad step");
        int again = 0;
        for (int i = 0; i < 1000; ++i) again += mon.update(hi, 1e-4, 0.0, 10.0) ? 1 : 0;
        check(again == 0, "and stays quiet while nothing changes");
        check(mon.n_scans() == 11, "scanning the surface only every 100 steps (got "
              + std::to_string(mon.n_scans()) + " scans in 1001 steps)");
        check(!mon.update(hi, 1e-4, 0.0, 9.0), "a slightly shorter step does not warn again");
        check(mon.update(hi, 5e-5, 0.0, 9.0), "half the uplift rate does");
        int halvings = 0;
        double dt = 9.0;
        for (int i = 0; i < 8; ++i) { dt *= 0.5; halvings += mon.update(hi, 5e-5, 0.0, dt) ? 1 : 0; }
        check(halvings == 2, "eight successive halvings of the step warn twice (got "
              + std::to_string(halvings) + ")");
        check(!mon.update(hi, 1e-2, 0.0, 5.0), "a faster uplift that passes does not");

        lsdtt_lem_rounding_monitor rise(100);
        check(!rise.update(flat(1000.0f), 1e-4, 0.0, 100.0), "silent while the surface is low");
        int warned_at = 0;
        for (int i = 1; i <= 200 && !warned_at; ++i)
            if (rise.update(flat(1500.0f), 1e-4, 0.0, 100.0)) warned_at = i;
        check(warned_at == 100, "and warns at the next scan once it has risen (step "
              + std::to_string(warned_at) + ")");
    }

    std::cout << "\n-- D8: the bound describes run_lem_step --\n";
    {
        // Pure uplift of the interior, no erosion: rounding alone decides the result.
        auto uplifted = [](float z, float U, float dt, int steps)
        {
            lsdtt_raster_cpu s(std::vector<float>(NR * NC, z),
                               std::vector<std::uint8_t>(NR * NC, 1), meta());
            lsdtt_lem_options o;
            o.timestep = dt; o.uplift_rate = U; o.enable_d8_fluvial_erosion = false;
            o.boundary_conditions = "oooo"; o.n_threads = 1;
            const auto flats = build_boundary_flats(s, o.boundary_conditions);
            for (int i = 0; i < steps; ++i) s = run_lem_step(s, o, flats).first;
            const std::size_t mid = static_cast<std::size_t>(NR / 2) * NC + NC / 2;
            return (static_cast<double>(s.get_data()[mid]) - z)
                 / (static_cast<double>(U) * dt * steps);
        };
        const lsdtt_raster_cpu at3000(std::vector<float>(NR * NC, 3000.0f),
                                      std::vector<std::uint8_t>(NR * NC, 1), meta());
        const auto bad  = diagnose_lem_float_rounding(at3000, 1e-4, 0.0, 1.0);
        const auto good = diagnose_lem_float_rounding(at3000, 1e-4, 0.0, 1000.0);
        const double f_bad = uplifted(3000.0f, 1e-4f, 1.0f, 200);
        const double f_good = uplifted(3000.0f, 1e-4f, 1000.0f, 20);
        std::cout << "     3000 m, 1e-4 m/yr: dt 1 yr gives " << 100 * f_bad
                  << "% of the uplift (bound " << 100 * bad.bound << "%); dt 1000 yr gives "
                  << 100 * f_good << "% (bound " << 100 * good.bound << "%)\n";
        check(f_bad == 0.0 && bad.bound >= 1.0, "uplift vanishes entirely where the bound exceeds 100%");
        check(bad.warning.find("may not register") != std::string::npos, "and the warning says so");
        check(std::fabs(f_good - 1.0) <= good.bound && !good.too_small,
              "a passing timestep stays within its bound");
    }

    std::cout << "\n=====================================================\n"
              << " " << (g_checks - g_failures) << " / " << g_checks
              << " checks passed\n"
              << "=====================================================\n";
    return g_failures == 0 ? 0 : 1;
}
