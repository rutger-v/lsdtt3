// lsdtt_cosmo_storage_attribution_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header for the detection limit, the readings and the posterior.

#include "lsdtt_cosmo_storage_attribution_cpu.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace lsdtt
{
namespace cosmo_storage
{

namespace
{

bool member_finite(double a, double b) { return std::isfinite(a) && std::isfinite(b); }

// Checks an ensemble's shape and returns its count of non-finite members.
std::size_t check_ensemble(const ProcessEnsemble& e)
{
    const std::string who = "attribution: process '" + e.name + "': ";
    if (e.a.empty() && e.b.empty()) throw std::invalid_argument(who + "empty ensemble");
    if (e.a.size() != e.b.size())
        throw std::invalid_argument(who + "a and b sizes differ (" + std::to_string(e.a.size()) + " vs " +
                                    std::to_string(e.b.size()) + ")");
    std::size_t n_bad = 0;
    for (std::size_t k = 0; k < e.a.size(); ++k)
        if (!member_finite(e.a[k], e.b[k])) ++n_bad;
    if (n_bad == e.a.size()) throw std::invalid_argument(who + "no member has finite a and b");
    return n_bad;
}

} // namespace

double AttributionLimits::be10_limit() const { return sigma_be10 + buffer; }

double AttributionLimits::ratio_limit() const
{
    return std::sqrt(sigma_be10 * sigma_be10 + sigma_c14 * sigma_c14) + buffer;
}

void AttributionLimits::validate() const
{
    if (!std::isfinite(sigma_be10) || sigma_be10 < 0.0)
        throw std::invalid_argument("attribution: sigma_be10 must be finite and >= 0");
    if (!std::isfinite(sigma_c14) || sigma_c14 < 0.0)
        throw std::invalid_argument("attribution: sigma_c14 must be finite and >= 0");
    if (!std::isfinite(buffer) || buffer < 0.0)
        throw std::invalid_argument("attribution: buffer must be finite and >= 0");
    if (!(be10_limit() > 0.0)) throw std::invalid_argument("attribution: the Be-10 limit is zero");
    if (!(ratio_limit() > 0.0)) throw std::invalid_argument("attribution: the ratio limit is zero");
}

const char* attribution_reading_name(AttributionReading reading)
{
    switch (reading)
    {
        case AttributionReading::pair: return "pair";
        case AttributionReading::be10_only: return "be10_only";
        case AttributionReading::ratio_only: return "ratio_only";
    }
    return "unknown";
}

bool cosmo_storage_member_within(double a, double b, double o_a, double o_b, double L_a, double L_b,
                                 AttributionReading reading)
{
    if (!member_finite(a, b)) return false;
    // Every reading uses the normalised-squared form, so that the pair and
    // Be-10-only readings agree to the last bit when b == o_b.
    const double xa = (a - o_a) / L_a;
    const double xb = (b - o_b) / L_b;
    switch (reading)
    {
        case AttributionReading::pair: return xa * xa + xb * xb <= 1.0;
        case AttributionReading::be10_only: return xa * xa <= 1.0;
        case AttributionReading::ratio_only: return xb * xb <= 1.0;
    }
    return false;
}

AttributionResult cosmo_storage_attribute(double o_a, double o_b, const std::vector<ProcessEnsemble>& ensembles,
                                          const AttributionLimits& limits, AttributionReading reading)
{
    if (ensembles.empty()) throw std::invalid_argument("attribution: no process ensembles");
    limits.validate();
    const bool uses_a = reading != AttributionReading::ratio_only;
    const bool uses_b = reading != AttributionReading::be10_only;
    if ((uses_a && !std::isfinite(o_a)) || (uses_b && !std::isfinite(o_b)))
        throw std::invalid_argument("attribution: the observation must be finite in the coordinates the reading uses");

    double prior_sum = 0.0;
    for (const ProcessEnsemble& e : ensembles)
    {
        if (!std::isfinite(e.prior) || e.prior < 0.0)
            throw std::invalid_argument("attribution: process '" + e.name + "': prior must be finite and >= 0");
        prior_sum += e.prior;
    }
    if (!(prior_sum > 0.0)) throw std::invalid_argument("attribution: all priors are zero");

    AttributionResult res;
    res.o_a = o_a;
    res.o_b = o_b;
    res.reading = reading;
    res.L_a = limits.be10_limit();
    res.L_b = limits.ratio_limit();
    res.processes.reserve(ensembles.size());

    double weighted_sum = 0.0;
    for (const ProcessEnsemble& e : ensembles)
    {
        ProcessAttribution pa;
        pa.name = e.name;
        pa.prior = e.prior;
        pa.prior_normalised = e.prior / prior_sum;
        pa.n_excluded = check_ensemble(e);
        pa.n_members = e.a.size() - pa.n_excluded;
        for (std::size_t k = 0; k < e.a.size(); ++k)
        {
            const double a = e.a[k], b = e.b[k];
            if (!member_finite(a, b)) continue;
            if (cosmo_storage_member_within(a, b, o_a, o_b, res.L_a, res.L_b, reading))
                ++pa.n_within;
        }
        pa.f = static_cast<double>(pa.n_within) / static_cast<double>(pa.n_members);
        weighted_sum += e.prior * pa.f;
        res.processes.push_back(pa);
    }

    if (weighted_sum > 0.0)
    {
        for (std::size_t p = 0; p < ensembles.size(); ++p)
            res.processes[p].posterior = ensembles[p].prior * res.processes[p].f / weighted_sum;
    }
    else
    {
        res.no_process_produces = true;
        for (ProcessAttribution& pa : res.processes) pa.posterior = std::numeric_limits<double>::quiet_NaN();
    }
    return res;
}

DetectableFraction cosmo_storage_detectable_fraction(const ProcessEnsemble& ensemble,
                                                     const AttributionLimits& limits,
                                                     AttributionReading reading)
{
    limits.validate();
    DetectableFraction d;
    d.n_excluded = check_ensemble(ensemble);
    d.n_members = ensemble.a.size() - d.n_excluded;
    const double L_a = limits.be10_limit(), L_b = limits.ratio_limit();
    for (std::size_t k = 0; k < ensemble.a.size(); ++k)
    {
        const double a = ensemble.a[k], b = ensemble.b[k];
        if (!member_finite(a, b)) continue;
        if (!cosmo_storage_member_within(a, b, 0.0, 0.0, L_a, L_b, reading)) ++d.n_detectable;
    }
    d.fraction = static_cast<double>(d.n_detectable) / static_cast<double>(d.n_members);
    return d;
}

std::vector<AttributionGridRow> cosmo_storage_attribute_grid(const AttributionGrid& grid,
                                                             const std::vector<ProcessEnsemble>& ensembles,
                                                             const AttributionLimits& limits,
                                                             AttributionReading reading)
{
    if (grid.n_a < 1 || grid.n_b < 1) throw std::invalid_argument("attribution grid: n_a and n_b must be >= 1");
    if (!std::isfinite(grid.a_min) || !std::isfinite(grid.a_max) || !std::isfinite(grid.b_min) ||
        !std::isfinite(grid.b_max))
        throw std::invalid_argument("attribution grid: bounds must be finite");
    if (grid.a_max < grid.a_min || grid.b_max < grid.b_min)
        throw std::invalid_argument("attribution grid: a maximum is below its minimum");

    auto node = [](double lo, double hi, int n, int i) {
        return n == 1 ? lo : lo + static_cast<double>(i) * (hi - lo) / static_cast<double>(n - 1);
    };

    std::vector<AttributionGridRow> rows;
    rows.reserve(static_cast<std::size_t>(grid.n_a) * static_cast<std::size_t>(grid.n_b));
    for (int ib = 0; ib < grid.n_b; ++ib)
        for (int ia = 0; ia < grid.n_a; ++ia)
        {
            AttributionGridRow row;
            row.i_a = ia;
            row.i_b = ib;
            row.result = cosmo_storage_attribute(node(grid.a_min, grid.a_max, grid.n_a, ia),
                                                 node(grid.b_min, grid.b_max, grid.n_b, ib), ensembles, limits,
                                                 reading);
            rows.push_back(std::move(row));
        }
    return rows;
}

} // namespace cosmo_storage
} // namespace lsdtt
