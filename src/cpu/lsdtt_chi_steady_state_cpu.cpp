// lsdtt_chi_steady_state_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// See lsdtt_chi_steady_state_cpu.hpp.
// -----------------------------------------------------------------------------

#include "lsdtt_chi_steady_state_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

#include "../utils/lsdtt_regression.hpp"
#include "lsdtt_chi_data_maps_cpu.hpp"
#include "lsdtt_chi_extraction_cpu.hpp"

namespace lsdtt
{

namespace
{

std::string num(double v)
{
    if (!std::isfinite(v)) return "";
    std::ostringstream o;
    o << std::setprecision(10) << v;
    return o.str();
}

std::ofstream open_csv(const std::string& filename)
{
    std::ofstream out(filename);
    if (!out) throw std::runtime_error("cannot open " + filename + " for writing");
    return out;
}

// A status string safe for one CSV field.
std::string csv_safe(std::string s)
{
    for (char& c : s)
        if (c == ',' || c == '\n' || c == '\r' || c == '"') c = ';';
    return s;
}

// The m/n values the sweep runs: ascending, duplicates removed.
std::vector<double> sorted_sweep(const std::vector<double>& in)
{
    std::vector<double> v = in;
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    return v;
}

// Chi and DEM elevation of every channel node of one extraction. Returns false
// (and leaves a status) when a DEM value is not finite.
bool channel_chi_and_z(const lsdtt_chi_basin_result& c, const std::vector<float>& dem,
                       std::vector<double>& chi, std::vector<double>& z, std::string& status)
{
    const std::size_t n = c.flats.size();
    chi.resize(n);
    z.resize(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        chi[i] = static_cast<double>(c.chi[i]);
        const float zi = dem[static_cast<std::size_t>(c.flats[i])];
        if (!std::isfinite(zi))
        {
            status = "dem_not_finite_at_channel_node";
            return false;
        }
        z[i] = static_cast<double>(zi);
    }
    return true;
}

// 1 on the trunk: from the outlet upstream, the donor channel node with the
// most contributing pixels (ties: the lower flat index).
std::vector<std::uint8_t> trunk_mask(const lsdtt_flow_base& flow, const lsdtt_chi_basin_result& c)
{
    std::vector<std::uint8_t> out(c.flats.size(), 0);
    std::unordered_map<std::int64_t, std::size_t> main_donor;   // receiver flat -> donor index
    std::size_t at = c.flats.size();
    for (std::size_t i = 0; i < c.flats.size(); ++i)
    {
        if (c.flats[i] == c.outlet_flat) { at = i; continue; }
        const auto ins = main_donor.emplace(c.receiver_flats[i], i);
        if (ins.second) continue;
        std::size_t& best = ins.first->second;
        const std::uint64_t a = flow.s_vector_size(c.flats[i]), b = flow.s_vector_size(c.flats[best]);
        if (a > b || (a == b && c.flats[i] < c.flats[best])) best = i;
    }
    while (at < c.flats.size())
    {
        out[at] = 1;
        const auto it = main_donor.find(c.flats[at]);
        if (it == main_donor.end()) break;
        at = it->second;
    }
    return out;
}

} // namespace

// -----------------------------------------------------------------------------
// options
// -----------------------------------------------------------------------------
std::vector<double> chi_steady_state_default_m_over_n_values()
{
    // (100 + 25 i) / 1000: the nearest double to each sweep value, so 0.45 and
    // 0.5 compare equal to the literals.
    std::vector<double> v;
    for (int i = 0; i <= 36; ++i) v.push_back(static_cast<double>(100 + 25 * i) / 1000.0);
    return v;
}

void validate_chi_steady_state_options(const lsdtt_chi_steady_state_options& o)
{
    if (o.m_over_n_values.empty())
        throw std::invalid_argument("chi steady state: the m/n list is empty");
    for (const double mn : o.m_over_n_values)
        if (!std::isfinite(mn) || mn <= 0.0)
            throw std::invalid_argument("chi steady state: every m/n must be finite and > 0");
    if (!std::isfinite(o.A_0) || o.A_0 <= 0.0)
        throw std::invalid_argument("chi steady state: A_0 must be > 0");
    if (!std::isfinite(o.near_best_tolerance) || o.near_best_tolerance < 0.0)
        throw std::invalid_argument("chi steady state: near_best_tolerance must be >= 0");
    if (!std::isfinite(o.upper_network_fraction) || o.upper_network_fraction < 0.0 ||
        o.upper_network_fraction >= 1.0)
        throw std::invalid_argument("chi steady state: upper_network_fraction must be in [0, 1)");
    if (!std::isfinite(o.reference_m_over_n) || o.reference_m_over_n <= 0.0)
        throw std::invalid_argument("chi steady state: reference_m_over_n must be > 0");
    if (o.misfit_bins < 3)
        throw std::invalid_argument("chi steady state: misfit_bins must be >= 3");
}

// -----------------------------------------------------------------------------
// pure fit
// -----------------------------------------------------------------------------
std::vector<std::uint8_t> chi_upper_network_mask(
    const std::vector<double>&       chi,
    const std::vector<std::uint8_t>& mask,
    double                           fraction)
{
    if (!mask.empty() && mask.size() != chi.size())
        throw std::invalid_argument("chi_upper_network_mask: mask and chi sizes differ");
    if (!std::isfinite(fraction) || fraction < 0.0 || fraction >= 1.0)
        throw std::invalid_argument("chi_upper_network_mask: fraction must be in [0, 1)");
    std::vector<std::uint8_t> out(chi.size(), 0);
    bool any = false;
    double chi_max = 0.0;
    for (std::size_t i = 0; i < chi.size(); ++i)
    {
        if (!mask.empty() && !mask[i]) continue;
        if (!any || chi[i] > chi_max) chi_max = chi[i];
        any = true;
    }
    if (!any) return out;
    const double cut = fraction * chi_max;
    for (std::size_t i = 0; i < chi.size(); ++i)
        if ((mask.empty() || mask[i]) && chi[i] > cut) out[i] = 1;
    return out;
}

lsdtt_chi_linearity_fit fit_chi_linearity(
    const std::vector<double>&       chi,
    const std::vector<double>&       z,
    double                           z_outlet,
    const std::vector<std::uint8_t>& mask,
    double                           upper_network_fraction)
{
    if (chi.size() != z.size())
        throw std::invalid_argument("fit_chi_linearity: chi and z sizes differ");
    if (!mask.empty() && mask.size() != chi.size())
        throw std::invalid_argument("fit_chi_linearity: mask and chi sizes differ");

    lsdtt_chi_linearity_fit f;
    std::vector<double> x, dz, zz;
    x.reserve(chi.size());
    dz.reserve(chi.size());
    zz.reserve(chi.size());
    for (std::size_t i = 0; i < chi.size(); ++i)
    {
        if (!mask.empty() && !mask[i]) continue;
        x.push_back(chi[i]);
        dz.push_back(z[i] - z_outlet);
        zz.push_back(z[i]);
    }
    const std::vector<std::uint8_t> upper = chi_upper_network_mask(chi, mask, upper_network_fraction);
    f.n_nodes = x.size();
    if (x.empty()) return f;
    f.chi_max = *std::max_element(x.begin(), x.end());
    f.relief = *std::max_element(dz.begin(), dz.end());

    const lsdtt_origin_regression_result o = compute_linear_regression_through_origin(x, dz);
    if (o.has_finite_slope)
    {
        f.k_sn_linear = o.slope;
        f.r2_linear = o.r_squared;
        f.rmse_linear = o.rmse;
        f.max_abs_residual_linear = o.max_abs_residual;
    }

    const lsdtt_linear_regression_result r = compute_linear_regression(x, zz);
    if (r.has_finite_slope)
    {
        f.k_sn_free_intercept = r.slope;
        f.intercept_free_intercept = r.intercept;
        f.r2_free_intercept = r.r_squared;
    }

    std::vector<double> xu, zu;
    for (std::size_t i = 0; i < chi.size(); ++i)
    {
        if (!upper[i]) continue;
        xu.push_back(chi[i]);
        zu.push_back(z[i]);
    }
    f.n_nodes_upper = xu.size();
    const lsdtt_linear_regression_result u = compute_linear_regression(xu, zu);
    if (u.has_finite_slope)
    {
        f.k_sn_upper = u.slope;
        f.r2_linear_upper = u.r_squared;
    }
    return f;
}

lsdtt_chi_misfit_shape compute_chi_misfit_shape(
    const std::vector<double>&       chi,
    const std::vector<double>&       residual,
    const std::vector<std::uint8_t>& is_trunk,
    int                              n_bins)
{
    if (residual.size() != chi.size() || (!is_trunk.empty() && is_trunk.size() != chi.size()))
        throw std::invalid_argument("compute_chi_misfit_shape: chi, residual and trunk sizes differ");
    if (n_bins < 3) throw std::invalid_argument("compute_chi_misfit_shape: at least 3 bins are needed");

    lsdtt_chi_misfit_shape out;
    if (chi.empty()) return out;
    const double chi_max = *std::max_element(chi.begin(), chi.end());
    if (!(chi_max > 0.0)) return out;

    std::vector<lsdtt_chi_misfit_bin> all(static_cast<std::size_t>(n_bins));
    std::vector<double> sum(all.size(), 0.0), sum_trunk(all.size(), 0.0);
    double total = 0.0;
    for (std::size_t i = 0; i < chi.size(); ++i)
    {
        const int b = std::clamp(static_cast<int>(chi[i] / chi_max * n_bins), 0, n_bins - 1);
        const auto k = static_cast<std::size_t>(b);
        ++all[k].n_nodes;
        sum[k] += residual[i];
        total += residual[i];
        if (!is_trunk.empty() && is_trunk[i])
        {
            ++all[k].n_trunk_nodes;
            sum_trunk[k] += residual[i];
        }
    }
    for (std::size_t k = 0; k < all.size(); ++k)
    {
        if (all[k].n_nodes == 0) continue;
        all[k].bin = static_cast<int>(k);
        all[k].chi_centre = (static_cast<double>(k) + 0.5) * chi_max / n_bins;
        all[k].mean_residual = sum[k] / static_cast<double>(all[k].n_nodes);
        if (all[k].n_trunk_nodes > 0)
            all[k].mean_residual_trunk = sum_trunk[k] / static_cast<double>(all[k].n_trunk_nodes);
        out.bins.push_back(all[k]);
    }

    auto centred_durbin_watson = [](std::vector<double> m)
    {
        if (m.size() < 3) return k_chi_ss_nan;
        double mean = 0.0;
        for (const double v : m) mean += v;
        mean /= static_cast<double>(m.size());
        for (double& v : m) v -= mean;
        return compute_durbin_watson(m);
    };
    std::vector<double> m, mt;
    for (const auto& b : out.bins)
    {
        m.push_back(b.mean_residual);
        if (b.n_trunk_nodes > 0) mt.push_back(b.mean_residual_trunk);
    }
    out.durbin_watson = centred_durbin_watson(m);
    out.durbin_watson_trunk = centred_durbin_watson(mt);

    if (out.bins.size() >= 3)
    {
        const double mean = total / static_cast<double>(chi.size());
        double between = 0.0, all_ss = 0.0;
        for (const auto& b : out.bins)
            between += static_cast<double>(b.n_nodes) * (b.mean_residual - mean) * (b.mean_residual - mean);
        for (const double r : residual) all_ss += (r - mean) * (r - mean);
        if (all_ss > 0.0) out.bend_share = between / all_ss;
    }
    return out;
}

lsdtt_chi_mn_selection select_chi_best_m_over_n(
    const std::vector<double>& m_over_n,
    const std::vector<double>& r2,
    double                     near_best_tolerance)
{
    if (m_over_n.size() != r2.size())
        throw std::invalid_argument("select_chi_best_m_over_n: m/n and r2 sizes differ");
    lsdtt_chi_mn_selection s;
    for (std::size_t i = 0; i < r2.size(); ++i)
    {
        if (!std::isfinite(r2[i]) || !std::isfinite(m_over_n[i])) continue;
        if (s.best_index < 0 || r2[i] > s.r2_best || (r2[i] == s.r2_best && m_over_n[i] < s.mn_best))
        {
            s.best_index = static_cast<int>(i);
            s.r2_best = r2[i];
            s.mn_best = m_over_n[i];
        }
    }
    if (s.best_index < 0) return s;
    const double lo = *std::min_element(m_over_n.begin(), m_over_n.end());
    const double hi = *std::max_element(m_over_n.begin(), m_over_n.end());
    s.at_sweep_edge = (s.mn_best == lo || s.mn_best == hi);
    const double cut = s.r2_best - near_best_tolerance;
    for (std::size_t i = 0; i < r2.size(); ++i)
    {
        if (!std::isfinite(r2[i]) || !std::isfinite(m_over_n[i]) || r2[i] < cut) continue;
        if (s.n_near_best == 0 || m_over_n[i] < s.mn_near_best_min) s.mn_near_best_min = m_over_n[i];
        if (s.n_near_best == 0 || m_over_n[i] > s.mn_near_best_max) s.mn_near_best_max = m_over_n[i];
        ++s.n_near_best;
    }
    return s;
}

// -----------------------------------------------------------------------------
// basin level
// -----------------------------------------------------------------------------
lsdtt_chi_steady_state_result score_chi_steady_state_basin(
    const lsdtt_flow_base&                flow,
    const lsdtt_raster_cpu&               routed_dem,
    std::int64_t                          outlet_flat,
    int                                   threshold_contributing_pixels,
    const lsdtt_chi_steady_state_options& options,
    std::int32_t                          basin_index)
{
    validate_chi_steady_state_options(options);
    const std::vector<float>& dem = routed_dem.get_data();
    if (dem.size() != flow.full_grid_size())
        throw std::invalid_argument("score_chi_steady_state_basin: the DEM and flow grids differ in size");

    lsdtt_chi_steady_state_result out;
    lsdtt_chi_steady_state_basin_summary b;
    b.basin_index = basin_index;
    b.outlet_flat = outlet_flat;
    b.reference_m_over_n = options.reference_m_over_n;

    const std::vector<double> sweep = sorted_sweep(options.m_over_n_values);

    auto extract = [&](double mn)
    {
        lsdtt_chi_options co;
        co.m_over_n = mn;
        co.A_0 = options.A_0;
        return get_chi_from_outlet_zero_base_threshold(flow, outlet_flat, threshold_contributing_pixels, co);
    };
    // Chi + the two linear fits at one m/n; false (status set) on failure.
    std::vector<double> chi, z;
    auto fit_at = [&](double mn, lsdtt_chi_linearity_fit& f) -> bool
    {
        const lsdtt_chi_basin_result c = extract(mn);
        if (!channel_chi_and_z(c, dem, chi, z, b.status)) return false;
        f = fit_chi_linearity(chi, z, z.front(), {}, options.upper_network_fraction);
        return true;
    };

    // ---- the sweep (cheap: chi and two linear fits per m/n) ----------------
    try
    {
        const lsdtt_chi_basin_result first = extract(sweep.front());
        b.n_channel_nodes = static_cast<std::int64_t>(first.flats.size());
        std::unordered_set<std::int64_t> receivers(first.receiver_flats.begin(), first.receiver_flats.end());
        std::int32_t n_src = 0;
        for (const std::int64_t f : first.flats)
            if (!receivers.count(f)) ++n_src;
        b.n_sources = n_src;
        if (first.flats.size() < 2)
        {
            b.status = "too_few_channel_nodes";
            out.basins.push_back(b);
            return out;
        }

        for (const double mn : sweep)
        {
            lsdtt_chi_steady_state_sweep_row row;
            row.basin_index = basin_index;
            row.outlet_flat = outlet_flat;
            row.m_over_n = mn;
            if (!fit_at(mn, row.fit))
            {
                out.sweep.clear();
                out.basins.push_back(b);
                return out;
            }
            out.sweep.push_back(row);
        }
        b.z_outlet = z.front();
        b.channel_relief = out.sweep.front().fit.relief;

        // The reference m/n: from the sweep if it is in it, else one more
        // extraction. "In it" is within 1e-6, so a sweep built from float
        // parameters (0.4499999881 for 0.45) still matches.
        bool have_ref = false;
        for (const auto& row : out.sweep)
            if (!have_ref && std::fabs(row.m_over_n - options.reference_m_over_n) <= 1e-6)
            {
                b.r2_linear_at_reference_mn = row.fit.r2_linear;
                have_ref = true;
            }
        if (!have_ref)
        {
            lsdtt_chi_linearity_fit f;
            if (fit_at(options.reference_m_over_n, f)) b.r2_linear_at_reference_mn = f.r2_linear;
        }
    }
    catch (const std::exception& e)
    {
        b.status = csv_safe(std::string("chi_extraction_failed: ") + e.what());
        out.sweep.clear();
        out.basins.push_back(b);
        return out;
    }

    // ---- the best m/n, whole network and upper network ----------------------
    std::vector<double> mn, r2, r2u;
    for (const auto& row : out.sweep)
    {
        mn.push_back(row.m_over_n);
        r2.push_back(row.fit.r2_linear);
        r2u.push_back(row.fit.r2_linear_upper);
    }
    const lsdtt_chi_mn_selection s = select_chi_best_m_over_n(mn, r2, options.near_best_tolerance);
    if (s.best_index < 0)
    {
        b.status = "no_finite_r2";
        out.basins.push_back(b);
        return out;
    }
    const lsdtt_chi_linearity_fit& best = out.sweep[static_cast<std::size_t>(s.best_index)].fit;
    b.mn_best = s.mn_best;
    b.r2_linear_best = s.r2_best;
    b.ksn_best = best.k_sn_linear;
    b.rmse_linear_best = best.rmse_linear;
    b.mn_near_best_min = s.mn_near_best_min;
    b.mn_near_best_max = s.mn_near_best_max;
    b.n_mn_near_best = s.n_near_best;
    b.mn_at_sweep_edge = s.at_sweep_edge;
    b.r2_free_intercept_at_mn_best = best.r2_free_intercept;
    if (best.relief > 0.0)
    {
        b.nrmse_linear_best = best.rmse_linear / best.relief;
        b.max_abs_residual_over_relief = best.max_abs_residual_linear / best.relief;
    }
    const lsdtt_chi_mn_selection su = select_chi_best_m_over_n(mn, r2u, options.near_best_tolerance);
    if (su.best_index >= 0)
    {
        b.mn_best_upper = su.mn_best;
        b.r2_linear_best_upper = su.r2_best;
        b.ksn_best_upper = out.sweep[static_cast<std::size_t>(su.best_index)].fit.k_sn_upper;
        b.mn_upper_at_sweep_edge = su.at_sweep_edge;
    }

    // ---- the shape of the misfit at the best m/n ---------------------------
    {
        lsdtt_chi_steady_state_network n;
        n.basin_index = basin_index;
        n.outlet_flat = outlet_flat;
        n.m_over_n = s.mn_best;
        // The sweep already extracted this m/n and read these nodes, so
        // neither can fail here.
        const lsdtt_chi_basin_result c = extract(s.mn_best);
        (void)channel_chi_and_z(c, dem, n.chi, n.elevation, b.status);
        n.flats = c.flats;
        n.is_trunk = trunk_mask(flow, c);
        n.fitted_elevation.resize(n.chi.size());
        n.residual.resize(n.chi.size());
        for (std::size_t i = 0; i < n.chi.size(); ++i)
        {
            n.fitted_elevation[i] = b.z_outlet + b.ksn_best * n.chi[i];
            n.residual[i] = n.elevation[i] - n.fitted_elevation[i];
        }
        lsdtt_chi_misfit_shape shape =
            compute_chi_misfit_shape(n.chi, n.residual, n.is_trunk, options.misfit_bins);
        b.misfit_bins = static_cast<std::int32_t>(shape.bins.size());
        b.durbin_watson = shape.durbin_watson;
        b.durbin_watson_trunk = shape.durbin_watson_trunk;
        b.bend_share = shape.bend_share;
        if (options.keep_network_points)
        {
            n.bins = std::move(shape.bins);
            out.networks.push_back(std::move(n));
        }
    }

    out.basins.push_back(b);
    return out;
}

lsdtt_chi_steady_state_result score_chi_steady_state_basins(
    const lsdtt_flow_base&                flow,
    const lsdtt_raster_cpu&               routed_dem,
    const std::vector<std::int64_t>&      outlet_flats,
    int                                   threshold_contributing_pixels,
    const lsdtt_chi_steady_state_options& options)
{
    validate_chi_steady_state_options(options);
    lsdtt_chi_steady_state_result out;
    for (std::size_t i = 0; i < outlet_flats.size(); ++i)
    {
        lsdtt_chi_steady_state_result r = score_chi_steady_state_basin(
            flow, routed_dem, outlet_flats[i], threshold_contributing_pixels, options,
            static_cast<std::int32_t>(i));
        out.sweep.insert(out.sweep.end(), r.sweep.begin(), r.sweep.end());
        out.basins.insert(out.basins.end(), r.basins.begin(), r.basins.end());
        for (auto& n : r.networks) out.networks.push_back(std::move(n));
    }
    return out;
}

// -----------------------------------------------------------------------------
// CSV
// -----------------------------------------------------------------------------
std::string chi_steady_state_sweep_csv_columns()
{
    return "m_over_n,n_nodes,chi_max,relief,k_sn_linear,r2_linear,rmse_linear,"
           "max_abs_residual_linear,k_sn_free_intercept,intercept_free_intercept,r2_free_intercept,"
           "n_nodes_upper,k_sn_upper,r2_linear_upper";
}

void write_chi_steady_state_sweep_csv_fields(std::ostream& out, const lsdtt_chi_steady_state_sweep_row& r)
{
    const auto& f = r.fit;
    out << num(r.m_over_n) << ',' << f.n_nodes << ',' << num(f.chi_max) << ',' << num(f.relief) << ','
        << num(f.k_sn_linear) << ',' << num(f.r2_linear) << ',' << num(f.rmse_linear) << ','
        << num(f.max_abs_residual_linear) << ',' << num(f.k_sn_free_intercept) << ','
        << num(f.intercept_free_intercept) << ',' << num(f.r2_free_intercept) << ',' << f.n_nodes_upper << ','
        << num(f.k_sn_upper) << ',' << num(f.r2_linear_upper);
}

std::string chi_steady_state_summary_csv_columns()
{
    return "status,n_channel_nodes,n_sources,z_outlet,channel_relief,mn_best,"
           "r2_linear_best,ksn_best,rmse_linear_best,nrmse_linear_best,mn_near_best_min,mn_near_best_max,"
           "n_mn_near_best,mn_at_sweep_edge,reference_m_over_n,r2_linear_at_reference_mn,"
           "r2_free_intercept_at_mn_best,max_abs_residual_over_relief,mn_best_upper,r2_linear_best_upper,"
           "ksn_best_upper,mn_upper_at_sweep_edge,misfit_bins,durbin_watson,durbin_watson_trunk,bend_share";
}

void write_chi_steady_state_summary_csv_fields(std::ostream& out,
                                               const lsdtt_chi_steady_state_basin_summary& b)
{
    out << csv_safe(b.status) << ',' << b.n_channel_nodes << ',' << b.n_sources << ',' << num(b.z_outlet) << ','
        << num(b.channel_relief) << ',' << num(b.mn_best) << ',' << num(b.r2_linear_best) << ','
        << num(b.ksn_best) << ',' << num(b.rmse_linear_best) << ',' << num(b.nrmse_linear_best) << ','
        << num(b.mn_near_best_min) << ',' << num(b.mn_near_best_max) << ',' << b.n_mn_near_best << ','
        << (b.mn_at_sweep_edge ? 1 : 0) << ',' << num(b.reference_m_over_n) << ','
        << num(b.r2_linear_at_reference_mn) << ',' << num(b.r2_free_intercept_at_mn_best) << ','
        << num(b.max_abs_residual_over_relief) << ',' << num(b.mn_best_upper) << ','
        << num(b.r2_linear_best_upper) << ',' << num(b.ksn_best_upper) << ','
        << (b.mn_upper_at_sweep_edge ? 1 : 0) << ',' << b.misfit_bins << ',' << num(b.durbin_watson) << ','
        << num(b.durbin_watson_trunk) << ',' << num(b.bend_share);
}

std::string chi_steady_state_points_csv_columns()
{
    return "m_over_n,flat,chi,elevation,fitted_elevation,residual,is_trunk";
}

void write_chi_steady_state_points_csv_fields(std::ostream& out, const lsdtt_chi_steady_state_network& n,
                                              std::size_t i)
{
    out << num(n.m_over_n) << ',' << n.flats[i] << ',' << num(n.chi[i]) << ',' << num(n.elevation[i]) << ','
        << num(n.fitted_elevation[i]) << ',' << num(n.residual[i]) << ',' << (n.is_trunk[i] ? 1 : 0);
}

std::string chi_steady_state_misfit_bins_csv_columns()
{
    return "m_over_n,bin,chi_centre,n_nodes,mean_residual,n_trunk_nodes,mean_residual_trunk";
}

void write_chi_steady_state_misfit_bins_csv_fields(std::ostream& out, const lsdtt_chi_steady_state_network& n,
                                                   std::size_t i)
{
    const auto& b = n.bins[i];
    out << num(n.m_over_n) << ',' << b.bin << ',' << num(b.chi_centre) << ',' << b.n_nodes << ','
        << num(b.mean_residual) << ',' << b.n_trunk_nodes << ',' << num(b.mean_residual_trunk);
}

void write_chi_steady_state_sweep_csv(
    const std::string&                                    filename,
    const std::vector<lsdtt_chi_steady_state_sweep_row>&  rows)
{
    std::ofstream out = open_csv(filename);
    out << "basin_index,outlet_flat," << chi_steady_state_sweep_csv_columns() << '\n';
    for (const auto& r : rows)
    {
        out << r.basin_index << ',' << r.outlet_flat << ',';
        write_chi_steady_state_sweep_csv_fields(out, r);
        out << '\n';
    }
}

void write_chi_steady_state_summary_csv(
    const std::string&                                        filename,
    const std::vector<lsdtt_chi_steady_state_basin_summary>&  rows)
{
    std::ofstream out = open_csv(filename);
    out << "basin_index,outlet_flat," << chi_steady_state_summary_csv_columns() << '\n';
    for (const auto& b : rows)
    {
        out << b.basin_index << ',' << b.outlet_flat << ',';
        write_chi_steady_state_summary_csv_fields(out, b);
        out << '\n';
    }
}

} // namespace lsdtt
