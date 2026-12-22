// test_channel_link_bearing_periodic.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Rutger Vervoordeldonk
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Channel-link bearings, fitted segments and junction angles under periodic
// boundary conditions.
//
// The bug: a link was traced as the cell centres of its pixels, so where the
// flow wrapped a periodic edge the coordinates jumped by the domain width. The
// orthogonal fit of the link's direction then followed the jump: such a link
// was reported as running along the periodic axis (bearing ~90 or ~270), with
// a length of about the domain width and a linearity of ~1, and every junction
// with that link as an arm got the wrong angles.
//
// The fix: consecutive nodes of a link are D8 neighbours, so a row or column
// step of more than one cell can only be a wrap; it is undone, and the link is
// fitted on coordinates continuous across the edge.
//
//   B1  the fixture exercises the case: links cross the periodic edge, and
//       which links cross changes when the seam is moved
//   B2  every link's length is consistent with its node count (no step is
//       longer than a diagonal), and no link is anywhere near a domain width
//   B3  METAMORPHIC: rolling the DEM columns moves the seam, not the
//       landscape, so the sets of link bearings, link lengths and junction
//       angles are unchanged. This is the check the bug failed
//   B4  the fitted segment lies along the fitted direction, points
//       downstream, and is no longer than the link
//   B5  write_channel_link_fit_lines_csv writes the documented header and one
//       row per fitted link, with crosses_periodic_edge set for wrapped links
//   B6  a non-periodic grid gives no crossing links
//
// Usage: lsdtt-test-channel-link-bearing-periodic <out_dir>
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_channel_network_analysis_cpu.hpp"
#include "../../src/cpu/lsdtt_flowinfo_cpu.hpp"
#include "../../src/cpu/lsdtt_junction_network_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"

namespace
{

int g_checks   = 0;
int g_failures = 0;

void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok) { ++g_failures; std::cout << "  FAIL: " << what << "\n"; }
    else     { std::cout << "  ok  : " << what << "\n"; }
}

constexpr double kCell = 10.0;
constexpr int    kRows = 60;
constexpr int    kCols = 60;

// A valley draining south whose axis migrates across the columns with row, so
// that flow crosses the east-west seam in the middle of links. The
// cross-valley distance is periodic; the small column term breaks ties.
std::vector<float> valley_heights()
{
    std::vector<float> z(static_cast<std::size_t>(kRows) * kCols);
    for (int r = 0; r < kRows; ++r)
        for (int c = 0; c < kCols; ++c)
        {
            const double axis = std::fmod(0.5 * kCols + 1.0 * r, static_cast<double>(kCols));
            double d = std::fabs(c - axis);
            d = std::min(d, kCols - d);
            z[static_cast<std::size_t>(r) * kCols + c] =
                static_cast<float>(400.0 - 1.0 * r + 0.8 * d + 1e-3 * c);
        }
    return z;
}

// The same surface with its columns rolled east by `shift`: on a grid that is
// periodic east-west this is the same landscape with the seam moved.
std::vector<float> rolled(const std::vector<float>& z, int shift)
{
    std::vector<float> out(z.size());
    for (int r = 0; r < kRows; ++r)
        for (int c = 0; c < kCols; ++c)
            out[static_cast<std::size_t>(r) * kCols + (c + shift) % kCols] =
                z[static_cast<std::size_t>(r) * kCols + c];
    return out;
}

struct analysis
{
    std::vector<lsdtt::lsdtt_channel_link_bearing> links;
    std::vector<lsdtt::lsdtt_junction_angle_record> junctions;
};

analysis analyse(const std::vector<float>& z, const std::string& bc)
{
    using namespace lsdtt;
    lsdtt_raster_meta meta;
    meta.n_rows = kRows; meta.n_cols = kCols; meta.cell_size = kCell;
    meta.x_min = 0.0; meta.y_min = 0.0; meta.no_data_value = -9999.0;
    const lsdtt_raster_cpu dem(std::vector<float>(z),
                               std::vector<std::uint8_t>(z.size(), 1u), meta);

    lsdtt_flowinfo_options fi;
    fi.boundary_conditions = bc;
    const lsdtt_flowinfo flow(dem.get_data_array(), dem.get_mask_array(), dem.get_meta(), fi);

    // Sources: channel pixels (contributing pixels >= threshold) with no
    // channel donor.
    const double threshold = 12.0;
    std::vector<double> ones(z.size(), 1.0);
    const std::vector<double> n = flow.accumulate(ones);
    std::vector<int> has_channel_donor(z.size(), 0);
    for (std::size_t i = 0; i < z.size(); ++i)
    {
        const std::int64_t rec = flow.receiver_of_unchecked(static_cast<std::int64_t>(i));
        if (n[i] >= threshold && rec >= 0) has_channel_donor[static_cast<std::size_t>(rec)] = 1;
    }
    std::vector<std::int64_t> sources;
    for (std::size_t i = 0; i < z.size(); ++i)
        if (n[i] >= threshold && !has_channel_donor[i]) sources.push_back(static_cast<std::int64_t>(i));

    const lsdtt_junction_network_cpu net(flow, sources);
    analysis a;
    a.links = calculate_channel_link_bearings(flow, net);
    a.junctions = calculate_junction_angles(flow, net);
    return a;
}

std::vector<double> sorted_values(const analysis& a, int what)
{
    std::vector<double> v;
    if (what < 2)
    {
        for (const auto& r : a.links)
            if (!r.empty() && std::isfinite(r.bearing_deg))
                v.push_back(what == 0 ? r.bearing_deg : r.total_length_metres);
    }
    else
    {
        for (const auto& r : a.junctions)
            if (!r.empty() && std::isfinite(r.donor_opening_angle_deg))
                v.push_back(what == 2 ? r.donor_opening_angle_deg : std::max(r.donor_1_receiver_angle_deg, r.donor_2_receiver_angle_deg));
    }
    std::sort(v.begin(), v.end());
    return v;
}

double max_abs_difference(const std::vector<double>& a, const std::vector<double>& b)
{
    if (a.size() != b.size()) return std::numeric_limits<double>::infinity();
    double m = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) m = std::max(m, std::fabs(a[i] - b[i]));
    return m;
}

int n_crossing(const analysis& a)
{
    int k = 0;
    for (const auto& r : a.links)
        if (!r.empty() && r.crosses_periodic_edge) ++k;
    return k;
}

}  // namespace


int main(int argc, char** argv)
{
    using namespace lsdtt;
    const std::string out_dir = (argc > 1) ? argv[1] : ".";

    std::cout << "=====================================================\n"
              << " channel-link bearings under periodic boundaries\n"
              << "=====================================================\n";

    const std::vector<float> z = valley_heights();
    const analysis base = analyse(z, "opop");
    const std::vector<int> shifts = {kCols / 3, kCols / 2, kCols - 7};
    std::vector<analysis> rolls;
    for (int s : shifts) rolls.push_back(analyse(rolled(z, s), "opop"));

    std::cout << "\n[B1] the fixture crosses the seam\n";
    const int n_base = n_crossing(base);
    std::cout << "  links " << base.links.size() << ", junctions " << base.junctions.size()
              << ", crossing the seam " << n_base << "\n";
    check(base.links.size() >= 10, "the network has at least 10 links");
    check(n_base >= 1, "at least one link crosses the periodic edge");
    bool changes = false;
    for (std::size_t k = 0; k < rolls.size(); ++k)
    {
        std::cout << "  roll " << shifts[k] << ": crossing " << n_crossing(rolls[k]) << "\n";
        changes = changes || n_crossing(rolls[k]) != n_base;
    }
    check(changes, "moving the seam changes how many links cross it");

    std::cout << "\n[B2] link lengths are consistent with node counts\n";
    {
        const double diag = std::sqrt(2.0) * kCell + 1e-9;
        bool consistent = true;
        double longest = 0.0;
        for (const auto& r : base.links)
        {
            if (r.empty()) continue;
            longest = std::max(longest, r.total_length_metres);
            if (r.total_length_metres > (static_cast<double>(r.n_nodes_total) - 1.0) * diag)
                consistent = false;
        }
        check(consistent, "every link length <= (nodes - 1) x diagonal");
        check(longest < 0.5 * kCols * kCell, "no link is anywhere near a domain width");
    }

    std::cout << "\n[B3] rolling the columns does not change the statistics\n";
    for (std::size_t k = 0; k < rolls.size(); ++k)
    {
        const std::string tag = " (roll " + std::to_string(shifts[k]) + ")";
        check(max_abs_difference(sorted_values(base, 0), sorted_values(rolls[k], 0)) < 1e-6,
              "same set of link bearings" + tag);
        check(max_abs_difference(sorted_values(base, 1), sorted_values(rolls[k], 1)) < 1e-6,
              "same set of link lengths" + tag);
        check(max_abs_difference(sorted_values(base, 2), sorted_values(rolls[k], 2)) < 1e-6,
              "same set of junction angles" + tag);
        check(max_abs_difference(sorted_values(base, 3), sorted_values(rolls[k], 3)) < 1e-6,
              "same set of larger bending angles" + tag);
    }

    std::cout << "\n[B4] fitted segments\n";
    {
        bool along = true, downstream = true, short_enough = true, finite = true;
        for (const auto& r : base.links)
        {
            if (r.empty() || !std::isfinite(r.bearing_deg)) continue;
            if (!std::isfinite(r.fit_x0) || !std::isfinite(r.fit_y1)) { finite = false; continue; }
            const double sx = r.fit_x1 - r.fit_x0, sy = r.fit_y1 - r.fit_y0;
            const double len = std::hypot(sx, sy);
            if (std::fabs(sx * r.direction_y - sy * r.direction_x) > 1e-6 * std::max(1.0, len)) along = false;
            if (sx * r.direction_x + sy * r.direction_y < -1e-9) downstream = false;
            if (len > r.total_length_metres + 1e-6) short_enough = false;
        }
        check(finite, "every fitted link has a finite segment");
        check(along, "segments lie along the fitted direction");
        check(downstream, "segments run from the upstream to the downstream end");
        check(short_enough, "no segment is longer than its link");
    }

    std::cout << "\n[B5] write_channel_link_fit_lines_csv\n";
    {
        const std::string path = out_dir + "/channel_link_fit_lines.csv";
        write_channel_link_fit_lines_csv(base.links, path);
        std::ifstream in(path);
        std::string header, line;
        std::getline(in, header);
        check(header == "upstream_junction,downstream_junction,stream_order,n_nodes_used,"
                        "bearing_deg,fit_linearity,x0,y0,x1,y1,crosses_periodic_edge",
              "documented header");
        std::size_t rows = 0;
        int crossing = 0;
        while (std::getline(in, line))
        {
            if (line.empty()) continue;
            ++rows;
            crossing += line.back() == '1' ? 1 : 0;
        }
        std::size_t fitted = 0;
        for (const auto& r : base.links)
            if (!r.empty() && std::isfinite(r.fit_x0)) ++fitted;
        check(rows == fitted, "one row per fitted link");
        check(crossing == n_base, "crosses_periodic_edge marks exactly the wrapped links");
    }

    std::cout << "\n[B6] a non-periodic grid has no crossing links\n";
    check(n_crossing(analyse(z, "oooo")) == 0, "no link crosses an edge with oooo");

    std::cout << "\n" << (g_checks - g_failures) << "/" << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}
