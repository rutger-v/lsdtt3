// test_potential_lithology.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Rutger Vervoordeldonk
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// The stratigraphic potential field and the units cut from it
// (lsdtt_potential_lithology_cpu, lsdtt_potential_stratigraphy_cpu):
//   * planar steps against the closed form z0 + n . (p - p0), overturned too
//   * upright folds against the closed-form horizon; z0 has no effect on them
//   * inclined folds: exact round trips, the crest of the reference horizon,
//     limb dips measured on the deformed horizon, overturning
//   * composition: a fold then a tilt is the fold rotated; order matters
//   * the grid is north-up (row 0 is the north edge)
//   * periodic checks, with their hints
//   * units: contacts go to the younger unit, validation, the CSV readers
//   * the rock frame (cumulative uplift)
//
// Usage: lsdtt-test-potential-lithology <work_dir>

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "lsdtt_potential_lithology_cpu.hpp"
#include "lsdtt_potential_stratigraphy_cpu.hpp"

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

bool near(double a, double b, double tol = 1e-9) { return std::fabs(a - b) <= tol; }

constexpr double k_pi = 3.14159265358979323846;
double rad(double d) { return d * k_pi / 180.0; }

// True if f() throws std::exception whose message contains `needle`.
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

std::string write_file(const std::string& dir, const std::string& name, const std::string& text)
{
    const std::string path = dir + "/" + name;
    std::ofstream(path) << text;
    return path;
}

lsdtt_raster_meta grid(int nr, int nc, double dx, double x_min = 1000.0, double y_min = 2000.0)
{
    lsdtt_raster_meta m;
    m.n_rows = nr;
    m.n_cols = nc;
    m.cell_size = dx;
    m.x_min = x_min;
    m.y_min = y_min;
    m.no_data_value = -9999.0;
    return m;
}

// Sample points spread through a block.
std::vector<std::array<double, 3>> sample_points()
{
    std::vector<std::array<double, 3>> pts;
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 5; ++j)
            for (int k = 0; k < 4; ++k)
                pts.push_back({-310.0 + 137.0 * i, -170.0 + 91.0 * j, -60.0 + 43.0 * k});
    return pts;
}

// -----------------------------------------------------------------------------
void test_flat_and_planar()
{
    std::cout << "Flat layers and planar steps\n";
    lsdtt_potential_field flat;
    check(flat.evaluate(12.0, -5.0, 37.5) == 37.5, "no steps: phi = z");

    double worst = 0.0, worst_trip = 0.0;
    for (double dip : {0.0, 17.0, 45.0, 90.0})
        for (double dd : {0.0, 63.0, 180.0, 291.0})
            for (bool ov : {false, true})
            {
                lsdtt_phi_planar p;
                p.dip = dip; p.dip_direction = dd; p.overturned = ov;
                p.x0 = 40.0; p.y0 = -25.0; p.z0 = 7.0;
                const lsdtt_potential_field f({p});
                const auto n = p.normal();
                for (const auto& q : sample_points())
                {
                    const double expect = p.z0 + n[0] * (q[0] - p.x0) + n[1] * (q[1] - p.y0) +
                                          n[2] * (q[2] - p.z0);
                    worst = std::max(worst, std::fabs(f.evaluate(q[0], q[1], q[2]) - expect));
                    double x = q[0], y = q[1], z = q[2];
                    f.restore(x, y, z);
                    f.deform(x, y, z);
                    worst_trip = std::max({worst_trip, std::fabs(x - q[0]), std::fabs(y - q[1]),
                                           std::fabs(z - q[2])});
                }
            }
    check(worst < 1e-9, "planar: phi = z0 + n.(p - p0) for every dip, direction, overturned "
                        "(max err " + std::to_string(worst) + ")");
    check(worst_trip < 1e-9, "planar: deform(restore(p)) = p");

    lsdtt_phi_planar east;
    east.dip = 90.0; east.dip_direction = 90.0;
    check(near(lsdtt_potential_field({east}).evaluate(5.0, 3.0, 1.0), 5.0),
          "vertical beds dipping east young east: phi = x");
    lsdtt_phi_planar north;
    north.dip = 30.0; north.dip_direction = 0.0;
    const lsdtt_potential_field fn({north});
    check(fn.evaluate(0.0, 100.0, 0.0) > fn.evaluate(0.0, 0.0, 0.0),
          "beds dipping north: younger strata to the north at equal elevation");
    north.overturned = true;
    const lsdtt_potential_field fo({north});
    check(fo.evaluate(0.0, 0.0, 10.0) < fo.evaluate(0.0, 0.0, 0.0),
          "overturned beds young downwards");

    lsdtt_phi_planar bad;
    bad.dip = 95.0;
    check(throws_with([&] { lsdtt_potential_field f({bad}); }, "dip must be between 0 and 90"),
          "dip outside [0, 90] is refused");
}

// -----------------------------------------------------------------------------
void test_upright_fold()
{
    std::cout << "Upright folds\n";
    lsdtt_phi_folded f;
    f.amplitude = 30.0; f.wavelength = 400.0; f.trend = 35.0; f.plunge = 8.0;
    f.x0 = 20.0; f.y0 = -10.0; f.z0 = 0.0;
    const lsdtt_potential_field field({f});
    const double k = 2.0 * k_pi / f.wavelength;

    double worst = 0.0;
    for (double L : {-50.0, 0.0, 12.5, 80.0})
        for (const auto& q : sample_points())
        {
            double across, along;
            f.axis_coordinates(q[0], q[1], across, along);
            const double z = L + f.amplitude * std::cos(k * across) - along * std::tan(rad(f.plunge));
            worst = std::max(worst, std::fabs(field.evaluate(q[0], q[1], z) - L));
        }
    check(worst < 1e-9, "every horizon is z = L + A cos(k across) - along tan(plunge)");

    lsdtt_phi_folded shifted = f;
    shifted.z0 = 123.0;
    const lsdtt_potential_field field2({shifted});
    double diff = 0.0;
    for (const auto& q : sample_points())
        diff = std::max(diff, std::fabs(field.evaluate(q[0], q[1], q[2]) -
                                        field2.evaluate(q[0], q[1], q[2])));
    check(diff < 1e-9, "z0 has no effect on an upright fold");

    check(near(f.limb_dips().first, std::atan(2.0 * k_pi * 30.0 / 400.0) * 180.0 / k_pi) &&
              near(f.limb_dips().first, f.limb_dips().second),
          "upright limbs both dip atan(2 pi A / wavelength)");

    lsdtt_phi_folded bad = f;
    bad.wavelength = 0.0;
    check(throws_with([&] { lsdtt_potential_field g({bad}); }, "wavelength must be > 0"),
          "wavelength 0 is refused");
    bad = f; bad.amplitude = -1.0;
    check(throws_with([&] { lsdtt_potential_field g({bad}); }, "amplitude must be >= 0"),
          "negative amplitude is refused");
    bad = f; bad.axial_dip = 0.0;
    check(throws_with([&] { lsdtt_potential_field g({bad}); }, "axial_dip must be in (0, 90]"),
          "axial_dip 0 is refused");
}

// -----------------------------------------------------------------------------
// The dip (degrees, 0-180 measured from horizontal in the profile plane) of the
// horizon phi = L of a fold with trend 90 (axes east-west, across = -y), traced
// by deforming a flat line.
std::pair<double, double> traced_limb_dips(const lsdtt_phi_folded& f, double L)
{
    lsdtt_potential_field field({f});
    double gentle = 0.0, steep = 0.0;
    const int n = 4000;
    double py = 0.0, pz = 0.0;
    for (int i = 0; i <= n; ++i)
    {
        double x = 0.0, y = -f.wavelength + 2.0 * f.wavelength * i / n, z = L;
        field.deform(x, y, z);
        if (i > 0)
        {
            // direction of travel along the horizon in the (y, z) profile
            const double dy = y - py, dz = z - pz;
            const double ang = std::atan2(std::fabs(dz), dy) * 180.0 / k_pi;   // 0-180
            // The axial surface dips south, so the fold verges north: the
            // north limb (falling as we travel north) is the steep forelimb.
            if (dz < 0.0) steep  = std::max(steep, ang);
            else          gentle = std::max(gentle, ang);
        }
        py = y; pz = z;
    }
    return {gentle, steep};
}

void test_inclined_fold()
{
    std::cout << "Inclined folds\n";
    lsdtt_phi_folded f;
    f.amplitude = 40.0; f.wavelength = 500.0; f.trend = 90.0; f.axial_dip = 60.0;
    f.x0 = 0.0; f.y0 = 0.0; f.z0 = 10.0;
    const lsdtt_potential_field field({f});

    double worst = 0.0;
    for (const auto& q : sample_points())
    {
        double x = q[0], y = q[1], z = q[2];
        field.restore(x, y, z);
        field.deform(x, y, z);
        worst = std::max({worst, std::fabs(x - q[0]), std::fabs(y - q[1]), std::fabs(z - q[2])});
        x = q[0]; y = q[1]; z = q[2];
        field.deform(x, y, z);
        field.restore(x, y, z);
        worst = std::max({worst, std::fabs(x - q[0]), std::fabs(y - q[1]), std::fabs(z - q[2])});
    }
    check(worst < 1e-9, "restore and deform are exact inverses");

    check(near(field.evaluate(0.0, 0.0, f.z0 + f.amplitude), f.z0),
          "the horizon phi = z0 has its crest at (x0, y0, z0 + A)");
    // Along the horizon phi = z0, the crest at y = 0 is the highest point.
    bool crest_highest = true;
    for (double y : {-60.0, -20.0, 20.0, 60.0})
    {
        double x = 0.0, yy = y, z = f.z0;
        // a point on the flat layer at height z0, deformed, with the same u as y
        field.deform(x, yy, z);
        if (z > f.z0 + f.amplitude + 1e-9) crest_highest = false;
    }
    check(crest_highest, "no point of the horizon phi = z0 is above its crest");

    // Axial surface dips south (to the right of trend 90): deeper horizons have
    // their crests further south (smaller y).
    auto crest_y = [&](double L)
    {
        double best_z = -1e300, best_y = 0.0;
        for (int i = -2000; i <= 2000; ++i)
        {
            double x = 0.0, y = 0.25 * i, z = L;
            field.deform(x, y, z);
            if (z > best_z) { best_z = z; best_y = y; }
        }
        return best_y;
    };
    check(crest_y(f.z0 - 100.0) < crest_y(f.z0) - 10.0,
          "deeper crests lie in the dip direction of the axial surface (south)");

    const auto expect = f.limb_dips();
    const auto traced = traced_limb_dips(f, f.z0);
    check(std::fabs(traced.first - expect.first) < 0.2 && std::fabs(traced.second - expect.second) < 0.2,
          "limb dips match limb_dips() (" + std::to_string(traced.first) + ", " +
              std::to_string(traced.second) + " vs " + std::to_string(expect.first) + ", " +
              std::to_string(expect.second) + ")");
    check(!f.overturned(), "a c < 1: forelimb not overturned");

    lsdtt_phi_folded tight = f;
    tight.amplitude = 100.0; tight.axial_dip = 35.0;
    check(tight.overturned() && tight.limb_dips().second > 90.0,
          "a c > 1: forelimb overturned (steep limb > 90)");
    const auto tight_traced = traced_limb_dips(tight, tight.z0);
    check(tight_traced.second > 90.0, "an overturned forelimb is overturned when traced");
}

// -----------------------------------------------------------------------------
void test_composition()
{
    std::cout << "Composition of steps\n";
    lsdtt_phi_folded fold;
    fold.amplitude = 25.0; fold.wavelength = 300.0; fold.trend = 0.0; fold.axial_dip = 70.0;
    fold.z0 = 5.0;
    lsdtt_phi_planar tilt;
    tilt.dip = 20.0; tilt.dip_direction = 120.0; tilt.x0 = 50.0; tilt.y0 = -30.0; tilt.z0 = 0.0;

    const lsdtt_potential_field fold_only({fold});
    const lsdtt_potential_field tilted_fold({fold, tilt});
    const lsdtt_potential_field folded_tilt({tilt, fold});

    // A tilted fold is the fold carried by the rotation: phi at the rotated
    // point equals the fold's phi at the original point.
    double worst = 0.0;
    for (const auto& q : sample_points())
    {
        double x = q[0], y = q[1], z = q[2];
        tilt.deform(x, y, z);
        worst = std::max(worst, std::fabs(tilted_fold.evaluate(x, y, z) -
                                          fold_only.evaluate(q[0], q[1], q[2])));
    }
    check(worst < 1e-9, "[folded, planar] is the fold rotated by the tilt");

    double diff = 0.0;
    for (const auto& q : sample_points())
        diff = std::max(diff, std::fabs(tilted_fold.evaluate(q[0], q[1], q[2]) -
                                        folded_tilt.evaluate(q[0], q[1], q[2])));
    check(diff > 1.0, "order matters: [planar, folded] differs from [folded, planar]");

    // [planar, folded]: fold of dipping beds = the fold undone, then the plane.
    lsdtt_potential_field plane({tilt});
    worst = 0.0;
    for (const auto& q : sample_points())
    {
        double x = q[0], y = q[1], z = q[2];
        fold.restore(x, y, z);
        worst = std::max(worst, std::fabs(folded_tilt.evaluate(q[0], q[1], q[2]) -
                                          plane.evaluate(x, y, z)));
    }
    check(worst < 1e-9, "[planar, folded] evaluates the dipping beds at the unfolded point");

    // Two upright folds (dome and basin): horizons add.
    lsdtt_phi_folded a, b;
    a.amplitude = 20.0; a.wavelength = 400.0; a.trend = 90.0;
    b.amplitude = 10.0; b.wavelength = 250.0; b.trend = 0.0;
    const lsdtt_potential_field dome({a, b});
    worst = 0.0;
    for (const auto& q : sample_points())
    {
        double ac_a, al_a, ac_b, al_b;
        a.axis_coordinates(q[0], q[1], ac_a, al_a);
        b.axis_coordinates(q[0], q[1], ac_b, al_b);
        const double h = 20.0 * std::cos(2 * k_pi * ac_a / 400.0) +
                         10.0 * std::cos(2 * k_pi * ac_b / 250.0);
        worst = std::max(worst, std::fabs(dome.evaluate(q[0], q[1], q[2]) - (q[2] - h)));
    }
    check(worst < 1e-9, "two upright folds: the horizons are the sum of the two folds");
}

// -----------------------------------------------------------------------------
void test_grid()
{
    std::cout << "Grid queries\n";
    const auto m = grid(4, 5, 10.0);
    check(near(lsdtt_cell_centre_y(m, 0), 2000.0 + 35.0) && near(lsdtt_cell_centre_y(m, 3), 2005.0),
          "row 0 is the northern edge");
    check(near(lsdtt_cell_centre_x(m, 0), 1005.0), "column 0 is the western edge");

    lsdtt_phi_planar p;
    p.dip = 45.0; p.dip_direction = 0.0;   // dips north: younger to the north
    const lsdtt_potential_field f({p});
    std::vector<double> z(20, 0.0);
    std::vector<std::uint8_t> mask(20, 1);
    mask[7] = 0;
    const auto phi = f.evaluate_on_grid(m, z, mask, 1);
    check(phi[0] > phi[15], "beds dipping north: the north row (row 0) is younger");
    check(std::isnan(phi[7]), "masked cells are NaN");
    bool same = true;
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 5; ++c)
            if (r * 5 + c != 7 &&
                phi[r * 5 + c] != f.evaluate(lsdtt_cell_centre_x(m, c), lsdtt_cell_centre_y(m, r), 0.0))
                same = false;
    check(same, "evaluate_on_grid equals evaluate at the cell centres");
    const auto phi4 = f.evaluate_on_grid(m, z, mask, 4);
    bool threads_same = true;
    for (std::size_t i = 0; i < phi.size(); ++i)
        if (!(phi[i] == phi4[i] || (std::isnan(phi[i]) && std::isnan(phi4[i])))) threads_same = false;
    check(threads_same, "identical for 1 and 4 threads");
    check(throws_with([&] { (void)f.evaluate_on_grid(m, std::vector<double>(3), {}, 1); },
                      "3 elevations"),
          "wrong-sized elevations are refused");
}

// -----------------------------------------------------------------------------
void test_periodic()
{
    std::cout << "Periodic checks\n";
    const auto m = grid(30, 40, 10.0);    // 400 m west-east, 300 m north-south

    lsdtt_phi_folded ns;                   // axes north-south: across = x
    ns.amplitude = 20.0; ns.wavelength = 200.0; ns.trend = 0.0; ns.x0 = 1000.0;
    check(!throws_with([&] { lsdtt_potential_field({ns}).check_periodic("opop", m, -100, 100); }, ""),
          "N-S folds with wavelength dividing the width: periodic in x");
    ns.wavelength = 150.0;
    check(throws_with([&] { lsdtt_potential_field({ns}).check_periodic("opop", m, -100, 100); },
                      "wavelength must divide 400"),
          "a wavelength that does not divide the width is refused, with a hint");
    check(!throws_with([&] { lsdtt_potential_field({ns}).check_periodic("oooo", m, -100, 100); }, ""),
          "no periodic axis: nothing to check");

    lsdtt_phi_planar east;
    east.dip = 10.0; east.dip_direction = 90.0;
    check(throws_with([&] { lsdtt_potential_field({east}).check_periodic("opop", m, -100, 100); },
                      "west-east"),
          "beds dipping east are refused on a periodic x axis");
    lsdtt_phi_planar north;
    north.dip = 10.0; north.dip_direction = 0.0;
    check(!throws_with([&] { lsdtt_potential_field({north}).check_periodic("opop", m, -100, 100); }, ""),
          "beds striking east-west fit a periodic x axis");
    check(throws_with([&] { lsdtt_potential_field({north}).check_periodic("popo", m, -100, 100); },
                      "north-south"),
          "but not a periodic y axis");

    ns.wavelength = 200.0;
    check(!throws_with([&] { lsdtt_potential_field({ns, north}).check_periodic("opop", m, -100, 100); }, ""),
          "N-S folds tilted about an E-W axis stay periodic in x");
    lsdtt_phi_folded plunging = ns;
    plunging.plunge = 5.0; plunging.trend = 90.0;
    check(throws_with([&] { lsdtt_potential_field({plunging}).check_periodic("opop", m, -100, 100); },
                      "plunge"),
          "a fold plunging along a periodic axis is refused");
}

// -----------------------------------------------------------------------------
void test_sequence(const std::string& dir)
{
    std::cout << "Units\n";
    const lsdtt_strat_sequence s({"basement", "A", "B", "cover"}, {20.0, 50.0, 60.0},
                                 {1e-6, 4e-6, 2e-6, 8e-6});
    check(s.unit_index(-1e9) == 0 && s.unit_index(19.999) == 0, "below the first contact: oldest");
    check(s.unit_index(20.0) == 1 && s.unit_index(60.0) == 3, "on a contact: the younger unit");
    check(s.unit_index(55.0) == 2 && s.unit_index(1e9) == 3, "between and above contacts");
    check(throws_with([&] { (void)s.unit_index(std::nan("")); }, "NaN"), "NaN phi is refused");
    const lsdtt_strat_sequence one({"only"}, {}, {3e-6});
    check(one.unit_index(-5.0) == 0 && one.unit_index(5.0) == 0, "a single unit fills everything");

    check(throws_with([] { lsdtt_strat_sequence({"a", "b", "c"}, {5.0, 5.0}, {1, 1, 1}); },
                      "must increase"), "equal levels are refused");
    check(throws_with([] { lsdtt_strat_sequence({"a", "b"}, {5.0}, {1, 0}); }, "K of unit 'b'"),
          "K <= 0 is refused");
    const lsdtt_strat_sequence repeated({"hard", "soft", "hard", "soft", "base"},
                                        {0.0, 10.0, 20.0, 30.0}, {1, 5, 1, 5, 2});
    check(repeated.unit_index(25.0) == 3 && repeated.names()[3] == "soft",
          "repeated names are allowed; each row is its own layer");
    check(repeated.distinct_names() == std::vector<std::string>({"hard", "soft", "base"}) &&
              repeated.name_codes() == std::vector<int>({0, 1, 0, 1, 2}),
          "layers that share a name share a name code (first-appearance order)");
    check(throws_with([] { lsdtt_strat_sequence({"a", ""}, {5.0}, {1, 1}); }, "name is empty"),
          "an empty name is refused");
    check(throws_with([] { lsdtt_strat_sequence({"a", "b"}, {}, {1, 1}); }, "1 contact levels"),
          "the wrong number of levels is refused");

    // Units CSV
    const auto good = load_strat_sequence_csv(write_file(dir, "units.csv",
        "name,top_level,K,D\nbasement,20,1e-6,0.005\nA,50,4e-6,0.01\ncover,,8e-6,0.02\n"));
    check(good.n_units() == 3 && good.names()[2] == "cover" && near(good.levels()[1], 50.0) &&
              good.has_diffusivity() && near(good.D()[1], 0.01),
          "units CSV: names, levels, K and D read in order");
    check(throws_with([&] { load_strat_sequence_csv(write_file(dir, "units_nod.csv",
              "name,top_level,K\nlower,0,1e-6\nupper,,2e-6\n")); }, "D"),
          "units CSV: the D column is required");
    check(throws_with([&] { load_strat_sequence_csv(write_file(dir, "units_blankd.csv",
              "name,top_level,K,D\nlower,0,1e-6,0.01\nupper,,2e-6,\n")); }, "D"),
          "units CSV: a blank D is refused");
    check(throws_with([&] { load_strat_sequence_csv(write_file(dir, "units_negd.csv",
              "name,top_level,K,D\nlower,0,1e-6,-0.01\nupper,,2e-6,0.01\n")); }, "D"),
          "units CSV: a negative D is refused");
    check(throws_with([&] { load_strat_sequence_csv(write_file(dir, "u1.csv",
              "name,top_level,K,D\nlower,0,1e-6,0.01\nupper,10,2e-6,0.01\n")); }, "leave its top_level blank"),
          "units CSV: a top_level on the youngest unit is refused");
    check(throws_with([&] { load_strat_sequence_csv(write_file(dir, "u2.csv",
              "name,top,K,D\nlower,0,1e-6,0.01\nupper,,2e-6,0.01\n")); }, "unknown column 'top'"),
          "units CSV: unknown columns are refused");
    check(throws_with([&] { load_strat_sequence_csv(write_file(dir, "u3.csv",
              "name,top_level,K,D\nlower,,1e-6,0.01\nupper,,2e-6,0.01\n")); }, "top_level"),
          "units CSV: a blank top_level below the youngest unit is refused");
    check(throws_with([&] { load_strat_sequence_csv(write_file(dir, "u4.csv",
              "name,top_level,K,D\nlower,30,1e-6,0.01\nmid,10,1e-6,0.01\nupper,,2e-6,0.01\n")); }, "must increase"),
          "units CSV: decreasing levels are refused");
}

// -----------------------------------------------------------------------------
void test_structure_csv(const std::string& dir)
{
    std::cout << "Structure CSV\n";
    const auto f = load_potential_field_csv(write_file(dir, "structure.csv",
        "step,type,name,dip,dip_direction,overturned,amplitude,wavelength,trend,plunge,axial_dip,x0,y0,z0\n"
        "1,folded,main folds,,,,30,400,90,,60,100,200,5\n"
        "2,planar,late tilt,15,180,false,,,,,,0,0,0\n"), 1000.0, 2000.0);
    check(f.n_steps() == 2, "two steps read");
    const auto& fold = std::get<lsdtt_phi_folded>(f.steps()[0]);
    const auto& tilt = std::get<lsdtt_phi_planar>(f.steps()[1]);
    check(near(fold.amplitude, 30.0) && near(fold.axial_dip, 60.0) && near(fold.x0, 1100.0) &&
              near(fold.y0, 2200.0) && near(fold.z0, 5.0) && near(fold.plunge, 0.0),
          "folded row: values, defaults, and the x/y offset");
    check(near(tilt.dip, 15.0) && near(tilt.dip_direction, 180.0) && !tilt.overturned &&
              near(tilt.x0, 1000.0),
          "planar row: values and offset");

    const auto empty = load_potential_field_csv(write_file(dir, "s_empty.csv", "type,dip\n"));
    check(empty.n_steps() == 0, "a header with no rows gives flat layers");

    check(throws_with([&] { load_potential_field_csv(write_file(dir, "s1.csv",
              "type,dip,ampltude\nplanar,10,\n")); }, "unknown column 'ampltude'"),
          "a misspelt column is refused");
    check(throws_with([&] { load_potential_field_csv(write_file(dir, "s2.csv",
              "type,dip,amplitude,wavelength\nplanar,10,5,\n")); }, "amplitude does not apply"),
          "a folded parameter on a planar row is refused");
    check(throws_with([&] { load_potential_field_csv(write_file(dir, "s3.csv",
              "type,amplitude\nfolded,10\n")); }, "wavelength"),
          "a folded row without wavelength is refused");
    check(throws_with([&] { load_potential_field_csv(write_file(dir, "s4.csv",
              "type,dip\ntilted,10\n")); }, "type must be planar or folded"),
          "an unknown type is refused");
    check(throws_with([&] { load_potential_field_csv(write_file(dir, "s5.csv",
              "step,type,dip\n2,planar,10\n1,planar,5\n")); }, "oldest first"),
          "steps out of order are refused");
    check(throws_with([&] { load_potential_field_csv(write_file(dir, "s6.csv",
              "type,dip\nplanar,120\n")); }, "dip must be between 0 and 90"),
          "an invalid step names the row and the parameter");
    check(throws_with([&] { load_potential_field_csv(write_file(dir, "s7.csv",
              "type,dip,overturned\nplanar,10,maybe\n")); }, "overturned must be true or false"),
          "overturned must be a boolean");
}

// -----------------------------------------------------------------------------
void test_stratigraphy_and_rock_frame()
{
    std::cout << "Stratigraphy on a grid and the rock frame\n";
    const auto m = grid(3, 3, 10.0, 0.0, 0.0);
    const lsdtt_potential_stratigraphy strat(
        lsdtt_potential_field(),
        lsdtt_strat_sequence({"low", "mid", "high"}, {0.0, 10.0}, {1e-6, 5e-6, 9e-6}, {0.1, 0.2, 0.3}));
    std::vector<double> z = {-5, 0, 5, 10, 15, -20, 9.99, 10, 0};
    std::vector<std::uint8_t> mask(9, 1);
    mask[8] = 0;
    const auto units = strat.unit_on_grid(m, z, mask, 1);
    check(units == std::vector<int>({0, 1, 1, 2, 2, 0, 1, 2, -1}), "units on a grid; masked = -1");
    const auto K = strat.erodibility_on_grid(m, z, mask, 1);
    check(K[0] == 1e-6f && K[3] == 9e-6f && K[8] == 0.0f, "K on a grid; masked = 0");
    const auto D = strat.diffusivity_on_grid(m, z, mask, 1);
    check(D[1] == 0.2f, "D on a grid");
    const lsdtt_potential_stratigraphy noD(lsdtt_potential_field(),
                                           lsdtt_strat_sequence({"a"}, {}, {1e-6}));
    check(throws_with([&] { (void)noD.diffusivity_on_grid(m, z, mask, 1); }, "no D values"),
          "D query without D values is refused");

    lsdtt_raster_cpu surface(std::vector<float>(9, 100.0f), std::vector<std::uint8_t>(mask), m);
    lsdtt_rock_frame frame(9);
    for (int step = 0; step < 1000; ++step) frame.add_uplift(1e-4, 100.0, mask);
    check(near(frame.cumulative_uplift()[0], 10.0, 1e-9) && frame.cumulative_uplift()[8] == 0.0,
          "1000 steps of 1e-4 m/yr x 100 yr: Uc = 10 m on valid pixels, 0 on masked");
    const auto zr = frame.rock_elevation(surface);
    check(near(zr[0], 90.0, 1e-9), "rock elevation = zeta - Uc");
    std::vector<float> rate(9, 2e-4f);
    frame.add_uplift(rate, 50.0, mask);
    check(near(frame.cumulative_uplift()[4], 10.0 + double(2e-4f) * 50.0, 1e-9),
          "per-pixel uplift rates add too");
    const auto f32 = frame.uplift_as_float(mask, -9999.0f);
    check(f32[8] == -9999.0f, "masked cells get nodata when written");
}
} // namespace

// -----------------------------------------------------------------------------
void test_sections()
{
    std::cout << "Cross-sections\n";
    // 4 rows x 5 columns of 10 m cells, lower-left corner (1000, 2000).
    const auto m = grid(4, 5, 10.0);

    const auto sx = lsdtt_section_at_x(m, 1027.0);
    check(sx.axis == 'x' && sx.index == 2 && near(sx.coordinate, 1025.0),
          "x section snaps to the column containing x, at its centre");
    check(sx.cells == std::vector<std::size_t>({17, 12, 7, 2}) && near(sx.along.front(), 2005.0) &&
              near(sx.along.back(), 2035.0),
          "x section runs south to north (bottom row first)");
    check(lsdtt_section_at_x(m, 1050.0).index == 4 && lsdtt_section_at_x(m, 1000.0).index == 0,
          "x on the grid's outer edges belongs to the edge columns");
    const auto sy = lsdtt_section_at_y(m, 2001.0);
    check(sy.axis == 'y' && sy.index == 3 && near(sy.coordinate, 2005.0) &&
              sy.cells == std::vector<std::size_t>({15, 16, 17, 18, 19}) && near(sy.along[1], 1015.0),
          "y section: the southernmost row, west to east");
    check(lsdtt_section_at_y(m, 2040.0).index == 0, "y on the northern edge belongs to row 0");
    check(throws_with([&] { (void)lsdtt_section_at_x(m, 999.0); }, "outside the grid") &&
              throws_with([&] { (void)lsdtt_section_at_y(m, 2040.5); }, "outside the grid"),
          "coordinates outside the grid are refused");

    // Flat strata (phi = z): contacts at 0 and 10. Surface and uplift vary along
    // the section; one cell is masked.
    const lsdtt_potential_stratigraphy flat(
        lsdtt_potential_field(),
        lsdtt_strat_sequence({"low", "mid", "high"}, {0.0, 10.0}, {1e-6, 2e-6, 3e-6}, {0.1, 0.1, 0.1}));
    std::vector<float> surface(20, 0.0f);
    std::vector<double> uplift(20, 0.0);
    std::vector<std::uint8_t> mask(20, 1);
    surface[17] = 14.0f;                     // section cell 0
    surface[12] = 14.0f; uplift[12] = 5.0;   // section cell 1: rock raised 5 m
    surface[7] = 3.0f;                       // section cell 2
    mask[2] = 0;                             // section cell 3
    // Bins of 2 m from -4 to 16: 10 rows, centres 15, 13, ..., -3 (top first).
    const auto u = flat.unit_on_section(m, sx, surface, uplift, mask, -4.0, 2.0, 10, 1);
    auto at = [&](int k, int j) { return u[static_cast<std::size_t>(k) * 4 + static_cast<std::size_t>(j)]; };
    check(at(0, 0) == -1 && at(1, 0) == 2 && at(2, 0) == 2 && at(3, 0) == 1 && at(7, 0) == 1 &&
              at(8, 0) == 0 && at(9, 0) == 0,
          "air above the surface; units by bin centre (contact at z = 0 goes to the younger unit)");
    // Rows k = 1, 5, 6 sample z = 13, 5, 3: rock from z = 8, 0, -2 at t = 0.
    check(at(1, 1) == 1 && at(5, 1) == 1 && at(6, 1) == 0,
          "uplift shifts the column: z = 13 is rock from z = 8 at t = 0");
    // Surface at 3: the bin centred on 3 is rock, the one on 5 is air.
    check(at(5, 2) == -1 && at(6, 2) == 1 && at(7, 2) == 1 && at(8, 2) == 0,
          "a low surface leaves more air");
    bool masked_empty = true;
    for (int k = 0; k < 10; ++k) masked_empty = masked_empty && at(k, 3) == -1;
    check(masked_empty, "a masked column is empty");

    // Folded geology: every section cell equals a direct unit_at query, and the
    // y section agrees with the x section where they cross.
    lsdtt_potential_field folded;
    lsdtt_phi_folded f;
    f.amplitude = 6.0; f.wavelength = 30.0; f.trend = 0.0; f.axial_dip = 70.0;
    f.x0 = 1010.0; f.y0 = 2000.0; f.z0 = 0.0;
    folded.add_step(f);
    const lsdtt_potential_stratigraphy geo(
        folded, lsdtt_strat_sequence({"a", "b", "a", "b"}, {-6.0, -2.0, 2.0}, {1, 2, 1, 2}, {1, 1, 1, 1}));
    std::vector<float> z2(20);
    std::vector<double> uc2(20);
    for (std::size_t i = 0; i < 20; ++i) { z2[i] = 4.0f + static_cast<float>(i % 7); uc2[i] = 0.25 * (i % 3); }
    const auto ufold = geo.unit_on_section(m, sx, z2, uc2, {}, -10.0, 0.5, 50, 2);
    bool all = true;
    for (int j = 0; j < 4; ++j)
        for (int k = 0; k < 50; ++k)
        {
            const std::size_t cell = sx.cells[static_cast<std::size_t>(j)];
            const double zc = -10.0 + (50 - k - 0.5) * 0.5;
            const int r = static_cast<int>(cell / 5), c = static_cast<int>(cell % 5);
            const int expect = zc > z2[cell] ? -1
                : geo.unit_at(lsdtt_cell_centre_x(m, c), lsdtt_cell_centre_y(m, r), zc - uc2[cell]);
            all = all && ufold[static_cast<std::size_t>(k) * 4 + static_cast<std::size_t>(j)] == expect;
        }
    check(all, "folded geology: every section cell is the unit at its centre, less the uplift");
    const auto sy2 = lsdtt_section_at_y(m, 2025.0);   // row 1, crossing column 2 at cell 7
    const auto uy = geo.unit_on_section(m, sy2, z2, uc2, {}, -10.0, 0.5, 50, 1);
    bool cross = true;
    for (int k = 0; k < 50; ++k) cross = cross && uy[static_cast<std::size_t>(k) * 5 + 2] == ufold[static_cast<std::size_t>(k) * 4 + 2];
    check(cross, "crossing x and y sections agree on their shared column");

    check(throws_with([&] { (void)flat.unit_on_section(m, sx, surface, uplift, mask, 0.0, 0.0, 10); }, "dz") &&
              throws_with([&] { (void)flat.unit_on_section(m, sx, std::vector<float>(3), uplift, mask, 0.0, 1.0, 10); },
                          "on the grid"),
          "bad dz and wrong-sized inputs are refused");
}

int main(int argc, char* argv[])
{
    const std::string dir = argc > 1 ? argv[1] : "potential_lithology_work";
    std::filesystem::create_directories(dir);

    test_flat_and_planar();
    test_upright_fold();
    test_inclined_fold();
    test_composition();
    test_grid();
    test_periodic();
    test_sequence(dir);
    test_structure_csv(dir);
    test_stratigraphy_and_rock_frame();
    test_sections();

    std::cout << "\n" << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}
