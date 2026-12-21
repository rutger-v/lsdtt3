// test_nested_extrema.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Tests for the nested 3-point dilation primitive
// (src/utils/lsdtt_nested_extrema.hpp).
//
// Modes (argv[1]):
//
//   brute_force  every requested radius of a planned chain equals a brute-force
//                (2 delta + 1)^2 window max, min and byte-OR, BITWISE, on random
//                fields with nodata (-inf / +inf substituted, a 0/1 byte field
//                OR-ed). Square, non-square and narrow grids (axes shorter than
//                the window), all four mismatch-free periodic combinations, and
//                radius sequences with ratio <= 3 plus ones that start above 1
//                or jump further (the planner inserts intermediate steps).
//                Non-periodic reference = window truncated to the domain;
//                periodic reference = indices modulo n.
//   threads      1, 3 and 4 threads give bitwise-identical fields.
//   invalid      mismatched periodic strings, bad codes and lengths, steps
//                that are not exact, bad radius lists and size mismatches all
//                throw std::invalid_argument.
//
// Usage: lsdtt-test-nested-extrema <brute_force|threads|invalid>
// Prints one line per failed check and a final "RESULT: PASS|FAIL".
// -----------------------------------------------------------------------------

#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/utils/lsdtt_nested_extrema.hpp"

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

struct test_field
{
    int n_rows = 0;
    int n_cols = 0;
    std::vector<float>        z;      // nodata as NaN
    std::vector<std::uint8_t> nodata; // 1 = nodata
};

// Values quantised to 0.25 in [-10, 10] so that ties are common; about 5% nodata.
test_field make_field(int n_rows, int n_cols, unsigned seed)
{
    test_field f;
    f.n_rows = n_rows;
    f.n_cols = n_cols;
    const std::size_t n = static_cast<std::size_t>(n_rows) * n_cols;
    f.z.resize(n);
    f.nodata.resize(n);
    std::mt19937 rng(seed);
    std::uniform_int_distribution<int> value(-40, 40);
    std::uniform_int_distribution<int> pct(0, 99);
    for (std::size_t i = 0; i < n; ++i)
    {
        f.nodata[i] = (pct(rng) < 5) ? 1 : 0;
        f.z[i] = static_cast<float>(value(rng)) * 0.25f;
    }
    return f;
}

std::vector<float> max_input(const test_field& f)
{
    std::vector<float> v(f.z);
    for (std::size_t i = 0; i < v.size(); ++i)
        if (f.nodata[i]) v[i] = -std::numeric_limits<float>::infinity();
    return v;
}

std::vector<float> min_input(const test_field& f)
{
    std::vector<float> v(f.z);
    for (std::size_t i = 0; i < v.size(); ++i)
        if (f.nodata[i]) v[i] = std::numeric_limits<float>::infinity();
    return v;
}

// Brute-force window reference. Written from the definition, independently of
// the stepping code: non-periodic axes skip out-of-range cells (window
// truncated to the domain), periodic axes take indices modulo n.
template <typename T, typename Combine>
std::vector<T> brute_force(const std::vector<T>& in, int n_rows, int n_cols,
                           int radius, bool periodic_rows, bool periodic_cols,
                           Combine combine)
{
    std::vector<T> out(in.size());
    for (int r = 0; r < n_rows; ++r)
    {
        for (int c = 0; c < n_cols; ++c)
        {
            bool have = false;
            T acc = T();
            for (int a = -radius; a <= radius; ++a)
            {
                int rr = r + a;
                if (periodic_rows)
                    rr = ((rr % n_rows) + n_rows) % n_rows;
                else if (rr < 0 || rr >= n_rows)
                    continue;
                for (int b = -radius; b <= radius; ++b)
                {
                    int cc = c + b;
                    if (periodic_cols)
                        cc = ((cc % n_cols) + n_cols) % n_cols;
                    else if (cc < 0 || cc >= n_cols)
                        continue;
                    const T v = in[static_cast<std::size_t>(rr) * n_cols + cc];
                    acc = have ? combine(acc, v) : v;
                    have = true;
                }
            }
            out[static_cast<std::size_t>(r) * n_cols + c] = acc;
        }
    }
    return out;
}

template <typename T>
bool bitwise_equal(const std::vector<T>& a, const std::vector<T>& b)
{
    return a.size() == b.size() &&
           std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0;
}

std::string seq_name(const std::vector<int>& radii)
{
    std::string s = "{";
    for (std::size_t i = 0; i < radii.size(); ++i)
        s += (i ? "," : "") + std::to_string(radii[i]);
    return s + "}";
}

const char* k_wrap_strings[4] = {"oooo", "popo", "opop", "pppp"};

// -----------------------------------------------------------------------------
// brute_force
// -----------------------------------------------------------------------------
void run_brute_force()
{
    const std::vector<std::vector<int>> sequences = {
        {1, 2, 3, 4, 5, 7, 11, 16},   // the Hölder default
        {1, 3, 9},                    // ratio exactly 3
        {1, 2, 4, 8, 16},             // ratio 2
        {2, 5, 13},                   // starts above 1
        {4, 6, 10},                   // starts above 1, needs 0 -> 1 -> 4
        {13},                         // single radius, 0 -> 1 -> 4 -> 13
        {3, 20},                      // a jump of ratio > 3 (intermediate steps)
    };
    const std::vector<std::pair<int, int>> sizes = {
        {40, 29}, {17, 17}, {6, 33}, {31, 5}, {3, 2}, {1, 7}, {9, 1}, {1, 1}};

    const auto max_op = [](float a, float b) { return (b > a) ? b : a; };
    const auto min_op = [](float a, float b) { return (b < a) ? b : a; };
    const auto or_op  = [](std::uint8_t a, std::uint8_t b)
                        { return static_cast<std::uint8_t>(a | b); };

    unsigned seed = 1;
    for (const auto& size : sizes)
    {
        for (const char* bc : k_wrap_strings)
        {
            const nested_extrema_wrap wrap =
                nested_extrema_wrap_from_boundary_conditions(bc);
            for (const auto& radii : sequences)
            {
                const test_field f = make_field(size.first, size.second, seed++);
                std::vector<float> hi = max_input(f);
                std::vector<float> lo = min_input(f);
                std::vector<std::uint8_t> nd = f.nodata;
                const std::vector<float> hi0 = hi;
                const std::vector<float> lo0 = lo;
                const std::vector<std::uint8_t> nd0 = nd;
                std::vector<float> scratch_f;
                std::vector<std::uint8_t> scratch_b;

                const std::string tag = std::to_string(size.first) + "x" +
                    std::to_string(size.second) + " " + bc + " " + seq_name(radii);

                for (const nested_extrema_step& s : plan_nested_extrema_steps(radii))
                {
                    nested_max_step(hi, scratch_f, f.n_rows, f.n_cols,
                                    s.from_radius, s.to_radius, wrap, 2);
                    nested_min_step(lo, scratch_f, f.n_rows, f.n_cols,
                                    s.from_radius, s.to_radius, wrap, 2);
                    nested_or_step(nd, scratch_b, f.n_rows, f.n_cols,
                                   s.from_radius, s.to_radius, wrap, 2);
                    if (s.requested_index < 0) continue;

                    const int r = s.to_radius;
                    check(bitwise_equal(hi, brute_force(hi0, f.n_rows, f.n_cols, r,
                              wrap.periodic_rows, wrap.periodic_cols, max_op)),
                          "max " + tag + " radius " + std::to_string(r));
                    check(bitwise_equal(lo, brute_force(lo0, f.n_rows, f.n_cols, r,
                              wrap.periodic_rows, wrap.periodic_cols, min_op)),
                          "min " + tag + " radius " + std::to_string(r));
                    check(bitwise_equal(nd, brute_force(nd0, f.n_rows, f.n_cols, r,
                              wrap.periodic_rows, wrap.periodic_cols, or_op)),
                          "or " + tag + " radius " + std::to_string(r));
                }
            }
        }
    }

    // The planner itself: requested radii are visited in order, intermediate
    // steps are flagged, every step is exact.
    for (const auto& radii : sequences)
    {
        int last_requested = -1;
        int current = 0;
        bool exact = true;
        for (const nested_extrema_step& s : plan_nested_extrema_steps(radii))
        {
            exact = exact && s.from_radius == current &&
                    nested_extrema_step_is_exact(s.from_radius, s.to_radius);
            current = s.to_radius;
            if (s.requested_index >= 0)
            {
                check(s.requested_index == last_requested + 1 &&
                      radii[s.requested_index] == s.to_radius,
                      "planner visits requested radii in order " + seq_name(radii));
                last_requested = s.requested_index;
            }
        }
        check(exact, "planner chain is contiguous and exact " + seq_name(radii));
        check(last_requested + 1 == static_cast<int>(radii.size()),
              "planner visits every requested radius " + seq_name(radii));
    }
    {
        const std::vector<nested_extrema_step> p = plan_nested_extrema_steps({13});
        check(p.size() == 3 && p[0].to_radius == 1 && p[1].to_radius == 4 &&
              p[2].to_radius == 13 && p[0].requested_index == -1 &&
              p[1].requested_index == -1 && p[2].requested_index == 0,
              "plan {13} is 0 -> 1 -> 4 -> 13");
        const std::vector<nested_extrema_step> q =
            plan_nested_extrema_steps({1, 2, 3, 4, 5, 7, 11, 16});
        check(q.size() == 8, "default radii need no intermediate steps");
    }
}

// -----------------------------------------------------------------------------
// threads
// -----------------------------------------------------------------------------
void run_threads()
{
    const std::vector<int> radii = {1, 2, 3, 4, 5, 7, 11, 16};
    const std::vector<std::pair<int, int>> sizes = {{301, 257}, {64, 1000}, {2, 513}};
    unsigned seed = 101;
    for (const auto& size : sizes)
    {
        for (const char* bc : k_wrap_strings)
        {
            const nested_extrema_wrap wrap =
                nested_extrema_wrap_from_boundary_conditions(bc);
            const test_field f = make_field(size.first, size.second, seed++);

            std::vector<std::vector<float>> hi_by;
            std::vector<std::vector<float>> lo_by;
            std::vector<std::vector<std::uint8_t>> nd_by;
            for (int threads : {1, 3, 4})
            {
                std::vector<float> hi = max_input(f);
                std::vector<float> lo = min_input(f);
                std::vector<std::uint8_t> nd = f.nodata;
                std::vector<float> sf;
                std::vector<std::uint8_t> sb;
                for (const nested_extrema_step& s : plan_nested_extrema_steps(radii))
                {
                    nested_max_step(hi, sf, f.n_rows, f.n_cols,
                                    s.from_radius, s.to_radius, wrap, threads);
                    nested_min_step(lo, sf, f.n_rows, f.n_cols,
                                    s.from_radius, s.to_radius, wrap, threads);
                    nested_or_step(nd, sb, f.n_rows, f.n_cols,
                                   s.from_radius, s.to_radius, wrap, threads);
                }
                hi_by.push_back(hi);
                lo_by.push_back(lo);
                nd_by.push_back(nd);
            }
            const std::string tag = std::to_string(size.first) + "x" +
                                    std::to_string(size.second) + " " + bc;
            for (std::size_t t = 1; t < hi_by.size(); ++t)
            {
                check(bitwise_equal(hi_by[0], hi_by[t]), "max thread invariance " + tag);
                check(bitwise_equal(lo_by[0], lo_by[t]), "min thread invariance " + tag);
                check(bitwise_equal(nd_by[0], nd_by[t]), "or thread invariance " + tag);
            }
        }
    }
}

// -----------------------------------------------------------------------------
// invalid
// -----------------------------------------------------------------------------
template <typename F>
void expect_throw(F f, const std::string& what)
{
    bool threw = false;
    try
    {
        f();
    }
    catch (const std::invalid_argument& e)
    {
        threw = true;
        std::cout << "  ok (" << what << "): " << e.what() << "\n";
    }
    catch (...)
    {
    }
    check(threw, "expected std::invalid_argument: " + what);
}

void run_invalid()
{
    // Periodic mismatches, bad codes, bad lengths.
    for (const char* bc : {"pooo", "oopo", "opoo", "ooop", "ppop", "pppo"})
        expect_throw([bc] { (void)nested_extrema_wrap_from_boundary_conditions(bc); },
                     std::string("periodic mismatch ") + bc);
    expect_throw([] { (void)nested_extrema_wrap_from_boundary_conditions("oxoo"); },
                 "bad code");
    expect_throw([] { (void)nested_extrema_wrap_from_boundary_conditions("ooo"); },
                 "short string");
    expect_throw([] { (void)nested_extrema_wrap_from_boundary_conditions("ooooo"); },
                 "long string");
    {
        const nested_extrema_wrap w = nested_extrema_wrap_from_boundary_conditions("PoPo");
        check(w.periodic_rows && !w.periodic_cols, "upper-case PoPo folds to periodic rows");
    }

    // Steps that are not exact, or go nowhere.
    const nested_extrema_wrap w;
    std::vector<float> field(20, 0.0f);
    std::vector<float> scratch;
    std::vector<std::uint8_t> bytes(20, 0);
    std::vector<std::uint8_t> bscratch;
    expect_throw([&] { nested_max_step(field, scratch, 4, 5, 0, 2, w, 1); },
                 "max step 0 -> 2 (D = 2 > 1)");
    expect_throw([&] { nested_min_step(field, scratch, 4, 5, 1, 5, w, 1); },
                 "min step 1 -> 5 (D = 4 > 3)");
    expect_throw([&] { nested_or_step(bytes, bscratch, 4, 5, 4, 14, w, 1); },
                 "or step 4 -> 14 (D = 10 > 9)");
    expect_throw([&] { nested_max_step(field, scratch, 4, 5, 3, 3, w, 1); },
                 "max step 3 -> 3 (D = 0)");
    expect_throw([&] { nested_max_step(field, scratch, 4, 5, -1, 0, w, 1); },
                 "negative from_radius");
    expect_throw([&] { nested_max_step(field, scratch, 4, 4, 0, 1, w, 1); },
                 "field size mismatch");
    expect_throw([&] { nested_max_step(field, scratch, 0, 5, 0, 1, w, 1); },
                 "zero rows");

    // Exact limits do not throw.
    bool ok = true;
    try
    {
        nested_max_step(field, scratch, 4, 5, 0, 1, w, 1);
        nested_max_step(field, scratch, 4, 5, 1, 4, w, 1);
        nested_max_step(field, scratch, 4, 5, 4, 13, w, 1);
    }
    catch (...)
    {
        ok = false;
    }
    check(ok, "steps at the exact limit D = 2 delta + 1 are accepted");

    // Bad radius lists.
    expect_throw([] { (void)plan_nested_extrema_steps({}); }, "empty radii");
    expect_throw([] { (void)plan_nested_extrema_steps({0, 1}); }, "radius 0");
    expect_throw([] { (void)plan_nested_extrema_steps({2, 2}); }, "repeated radius");
    expect_throw([] { (void)plan_nested_extrema_steps({3, 2}); }, "decreasing radii");
}

} // namespace

int main(int argc, char* argv[])
{
    const std::string mode = (argc > 1) ? argv[1] : "";
    if (mode == "brute_force")      run_brute_force();
    else if (mode == "threads")     run_threads();
    else if (mode == "invalid")     run_invalid();
    else
    {
        std::cerr << "Usage: lsdtt-test-nested-extrema <brute_force|threads|invalid>\n";
        return 2;
    }

    std::cout << mode << ": " << (g_checks - g_failures) << " / " << g_checks
              << " checks passed\n";
    std::cout << "RESULT: " << (g_failures == 0 ? "PASS" : "FAIL") << "\n";
    return g_failures == 0 ? 0 : 1;
}
