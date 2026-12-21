// raster_holder.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Pointwise Hölder exponent and Hölder-conditioned hypsometry: the routines
// lsdtt-spectral-analysis (run_holder_exponent, run_holder_hypsometry) and
// lsdtt-basin-stats (run_holder_hypsometry) call.

#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <cpu/lsdtt_holder_exponent_cpu.hpp>
#include <cpu/lsdtt_holder_hypsometry_cpu.hpp>
#include <utils/lsdtt_string_utils.hpp>

#include "binding_common.hpp"

namespace lsdtt3_python {
namespace {

nb::object profile_frame(const lsdtt::lsdtt_holder_hypsometry_profile& p)
{
    std::vector<int> index;
    for (std::size_t b = 0; b < p.band_median.size(); ++b) index.push_back(static_cast<int>(b));
    nb::list single;
    for (const auto v : p.band_single_value) single.append(v != 0);
    nb::dict d;
    d["band_index"] = index;
    d["band_median"] = p.band_median;
    d["band_mean"] = p.band_mean;
    d["n_cells"] = p.band_n_cells;
    d["single_value"] = single;
    return nb::module_::import_("pandas").attr("DataFrame")(d);
}

void put_profile_stats(nb::dict& out, const std::string& prefix,
                       const lsdtt::lsdtt_holder_hypsometry_profile& p, bool valid)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    out[(prefix + "_residual_sd").c_str()] = valid ? p.residual_sd : nan;
    out[(prefix + "_residual_skewness").c_str()] = valid ? p.residual_skewness : nan;
    out[(prefix + "_residual_excess_kurtosis").c_str()] = valid ? p.residual_excess_kurtosis : nan;
    out[(prefix + "_theta").c_str()] = valid ? p.theta : nan;
}

} // namespace

lsdtt::lsdtt_holder_hypsometry_options holder_hypsometry_options(
    const std::string& normalisation, double min_percentile, double max_percentile,
    int n_bands, bool compute_profiles, bool compute_joint_histogram, int n_threads)
{
    lsdtt::lsdtt_holder_hypsometry_options o;
    o.normalisation_choice =
        lsdtt::holder_hypsometry_normalisation_from_name(lsdtt::to_lower_ascii(normalisation));
    o.min_percentile = min_percentile;
    o.max_percentile = max_percentile;
    o.n_bands = n_bands;
    o.compute_profiles = compute_profiles;
    o.compute_joint_histogram = compute_joint_histogram;
    o.n_threads = n_threads;
    lsdtt::validate_holder_hypsometry_options(o);
    return o;
}

nb::dict holder_hypsometry_summary(const lsdtt::lsdtt_holder_hypsometry_result& hy)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    nb::dict out;
    out["valid"] = hy.valid;
    out["message"] = hy.valid ? std::string() : hy.message;
    out["normalisation"] = lsdtt::holder_hypsometry_normalisation_name(hy.normalisation_choice);
    out["n_cells"] = hy.n_cells;
    out["n_excluded_dem_nodata"] = hy.n_excluded_z_invalid;
    out["n_excluded_alpha_nodata"] = hy.n_excluded_alpha_invalid;
    out["n_bands"] = hy.n_bands;
    out["n_bands_automatic"] = hy.n_bands_automatic;
    out["z_lower_bound"] = hy.z_lower_bound;
    out["z_upper_bound"] = hy.z_upper_bound;
    out["alpha_lower_bound"] = hy.alpha_lower_bound;
    out["alpha_upper_bound"] = hy.alpha_upper_bound;
    out["I_hyp"] = hy.valid ? hy.I_hyp : nan;
    out["I_alpha"] = hy.valid ? hy.I_alpha : nan;
    put_profile_stats(out, "hyp", hy.hyp_given_alpha, hy.valid);
    put_profile_stats(out, "alpha", hy.alpha_given_z, hy.valid);
    out["n_single_value_alpha_bands"] = hy.hyp_given_alpha.n_single_value_bands;
    out["n_single_value_z_bands"] = hy.alpha_given_z.n_single_value_bands;
    return out;
}

namespace {

nb::dict holder_exponent(const Raster& dem, const std::string& estimator,
                         int min_window_radius_pixels, int max_window_radius_pixels,
                         double min_window_radius_metres, double max_window_radius_metres,
                         int n_window_scales, int min_valid_scales,
                         double min_oscillation_metres, const std::string& boundary_conditions,
                         bool compute_fit_r2, bool compute_planar_mask, int n_threads)
{
    lsdtt::lsdtt_holder_exponent_options o;
    o.estimator_choice = lsdtt::holder_estimator_from_name(lsdtt::to_lower_ascii(estimator));
    o.min_window_radius_pixels = min_window_radius_pixels;
    o.max_window_radius_pixels = max_window_radius_pixels;
    o.n_window_scales = n_window_scales;
    o.min_valid_scales = min_valid_scales;
    o.min_oscillation_metres = min_oscillation_metres;
    o.boundary_conditions = boundary_conditions;
    o.compute_fit_r2 = compute_fit_r2;
    o.compute_below_floor_mask = compute_planar_mask;
    o.n_threads = n_threads;
    // The same order of checks as lsdtt-spectral-analysis and lsdtt-basin-stats:
    // the metre radii (both set or both unset), then the options, then the
    // metre-to-pixel conversion, which needs the DEM's cell size.
    const bool in_metres = lsdtt::validate_holder_window_radius_metres_options(
        o.min_window_radius_pixels, o.max_window_radius_pixels, o.n_window_scales,
        min_window_radius_metres, max_window_radius_metres);
    (void)lsdtt::validate_holder_exponent_options(o);
    if (in_metres)
    {
        o.window_radii_pixels = lsdtt::holder_window_radii_from_metres(
            min_window_radius_metres, max_window_radius_metres, o.n_window_scales,
            lsdtt::holder_cell_size_metres(dem.native().get_meta()));
        (void)lsdtt::validate_holder_exponent_options(o);
    }
    auto r = lsdtt::compute_holder_exponent(dem.native(), o);
    nb::dict out;
    out["holder_exponent"] = Raster(std::move(r.holder_exponent));
    out["fit_r2"] = compute_fit_r2 ? nb::cast(Raster(std::move(r.fit_r2))) : nb::none();
    out["planar_mask"] = compute_planar_mask ? nb::cast(Raster(std::move(r.below_floor_mask))) : nb::none();
    out["estimator"] = lsdtt::holder_estimator_name(o.estimator_choice);
    out["window_radii_pixels"] = r.diagnostics.radii_pixels;
    out["n_alpha_cells"] = r.diagnostics.n_alpha_cells;
    out["n_planar_cells"] = r.diagnostics.n_below_floor_cells;
    return out;
}

nb::dict holder_hypsometry(const Raster& dem, const Raster& alpha, const std::string& normalisation,
                           double min_percentile, double max_percentile, int n_bands,
                           bool compute_joint_histogram, int n_threads)
{
    const auto o = holder_hypsometry_options(normalisation, min_percentile, max_percentile,
                                             n_bands, true, compute_joint_histogram, n_threads);
    const auto hy = lsdtt::compute_holder_hypsometry(dem.native(), alpha.native(), {}, o);
    nb::dict out = holder_hypsometry_summary(hy);
    out["hyp_given_alpha"] = profile_frame(hy.hyp_given_alpha);
    out["alpha_given_z"] = profile_frame(hy.alpha_given_z);
    if (compute_joint_histogram && hy.joint_histogram_bins > 0)
    {
        const std::size_t nbin = static_cast<std::size_t>(hy.joint_histogram_bins);
        std::vector<int> ia_v, iz_v;
        std::vector<double> al, au, zl, zu;
        std::vector<std::int64_t> n;
        for (std::size_t ia = 0; ia < nbin; ++ia)
            for (std::size_t iz = 0; iz < nbin; ++iz)
            {
                ia_v.push_back(static_cast<int>(ia)); iz_v.push_back(static_cast<int>(iz));
                al.push_back(hy.joint_alpha_edges[ia]); au.push_back(hy.joint_alpha_edges[ia + 1]);
                zl.push_back(hy.joint_z_edges[iz]); zu.push_back(hy.joint_z_edges[iz + 1]);
                n.push_back(hy.joint_counts[ia * nbin + iz]);
            }
        nb::dict d;
        d["alpha_bin_index"] = ia_v; d["z_bin_index"] = iz_v;
        d["alpha_star_lower"] = al; d["alpha_star_upper"] = au;
        d["z_star_lower"] = zl; d["z_star_upper"] = zu; d["n_cells"] = n;
        out["joint_histogram"] = nb::module_::import_("pandas").attr("DataFrame")(d);
    }
    else
    {
        out["joint_histogram"] = nb::none();
    }
    return out;
}

} // namespace

void bind_raster_holder(nb::module_& m)
{
    m.def("holder_exponent", &holder_exponent, nb::arg("dem"),
        nb::arg("estimator") = "oscillation",
        nb::arg("min_window_radius_pixels") = 1, nb::arg("max_window_radius_pixels") = 16,
        nb::arg("min_window_radius_metres") = 0.0, nb::arg("max_window_radius_metres") = 0.0,
        nb::arg("n_window_scales") = 8, nb::arg("min_valid_scales") = 4,
        nb::arg("min_oscillation_metres") = 1.0e-6, nb::arg("boundary_conditions") = "oooo",
        nb::arg("compute_fit_r2") = false, nb::arg("compute_planar_mask") = false,
        nb::arg("n_threads") = 0,
        R"doc(Pointwise Hölder exponent alpha of a DEM.

The routine of ``lsdtt-spectral-analysis`` ``run_holder_exponent`` and of
``lsdtt-basin-stats`` ``run_holder_hypsometry`` (after Keylock et al. 2020).
At each cell a local measure of variation in square windows of several
half-widths is regressed on window size in log-log space; the slope is alpha.

Parameters
----------
dem : Raster
    Elevation raster (m) in a projected metre CRS.
estimator : {"oscillation", "second_difference"}, default="oscillation"
    Local measure: the elevation range (max - min) in the window, or the
    largest absolute second difference (CLI
    ``holder_estimator_algorithm_choice``).
min_window_radius_pixels, max_window_radius_pixels : int, default=1, 16
    Smallest and largest window half-width (the window is
    ``(2 r + 1) x (2 r + 1)``).
min_window_radius_metres, max_window_radius_metres : float, default=0.0
    Give the radii in metres instead; set both (> 0) and leave the pixel
    radii at their defaults. Converted with the DEM's x cell size.
n_window_scales : int, default=8
    Number of window sizes, spaced geometrically.
min_valid_scales : int, default=4
    Cells with fewer usable scales get no alpha (nodata).
min_oscillation_metres : float, default=1e-6
    A scale whose measure is below this is not usable (planar windows).
boundary_conditions : str, default="oooo"
    North/east/south/west; ``p`` wraps windows across that edge, any other
    character truncates them.
compute_fit_r2 : bool, default=False
    Also return the r² of each cell's fit.
compute_planar_mask : bool, default=False
    Also return a byte raster that is 1 where alpha is nodata because the
    windows were planar (below ``min_oscillation_metres``).
n_threads : int, default=0
    OpenMP thread count; 0 uses the runtime default.

Returns
-------
dict
    ``holder_exponent`` (Raster), ``fit_r2`` (Raster or None),
    ``planar_mask`` (Raster or None), ``estimator``,
    ``window_radii_pixels``, ``n_alpha_cells``, ``n_planar_cells``.
)doc");

    m.def("holder_hypsometry", &holder_hypsometry, nb::arg("dem"), nb::arg("alpha"),
        nb::arg("normalisation") = "percentile", nb::arg("min_percentile") = 1.0,
        nb::arg("max_percentile") = 99.0, nb::arg("n_bands") = 0,
        nb::arg("compute_joint_histogram") = false, nb::arg("n_threads") = 0,
        R"doc(Hölder-conditioned hypsometry over a whole DEM.

The routine of ``lsdtt-spectral-analysis`` ``run_holder_hypsometry``. Over
the cells with both an elevation and an alpha, z and alpha are normalised to
z* and alpha* in [0, 1] and split into equal-count bands. ``I_hyp`` is the
mean z*, ``I_alpha`` the mean alpha*; the profiles z* given alpha* and
alpha* given z* give the residual standard deviation, skewness, excess
kurtosis and slope theta. For per-basin values use
``BasinCollection.holder_hypsometry``.

Parameters
----------
dem : Raster
    Elevation (m).
alpha : Raster
    Hölder exponent on the same grid (``holder_exponent(dem)["holder_exponent"]``).
normalisation : {"percentile", "min_max"}, default="percentile"
    ``percentile`` clamps to the ``min_percentile`` and ``max_percentile``
    percentiles of the used cells; ``min_max`` uses the extremes (Keylock
    et al. 2020, eqs 1-2).
min_percentile, max_percentile : float, default=1.0, 99.0
    Bounds of the percentile normalisation.
n_bands : int, default=0
    Number of bands; 0 = N / 8000 clamped to 20..500 for N usable cells.
compute_joint_histogram : bool, default=False
    Also return the 50 x 50 joint histogram of (alpha*, z*).
n_threads : int, default=0
    OpenMP thread count; 0 uses the runtime default.

Returns
-------
dict
    Summary values (``valid``, ``message``, ``n_cells``, bounds,
    ``I_hyp``, ``I_alpha``, ``hyp_*`` and ``alpha_*`` profile statistics),
    ``hyp_given_alpha`` and ``alpha_given_z`` (pandas DataFrames, one row
    per band) and ``joint_histogram`` (DataFrame or None). An invalid
    result (too few cells, equal bounds) has ``valid`` False, the reason in
    ``message`` and NaN statistics.
)doc");
}

} // namespace lsdtt3_python
