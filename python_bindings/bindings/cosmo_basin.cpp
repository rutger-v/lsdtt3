#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <cpu/lsdtt_cosmo_raster_cpu.hpp>
#include <cpu/lsdtt_crn_diagnostics.hpp>
#include <cpu/lsdtt_flow_snapping_cpu.hpp>
#include <cpu/lsdtt_outlet_resolution_cpu.hpp>
#include <cpu/lsdtt_sample_basins_cpu.hpp>

#include "binding_common.hpp"

namespace lsdtt3_python {
namespace {

void require_flow_grid(const FlowInfo& flow, const Raster& raster, const char* name)
{
    const auto& a = flow.native().meta();
    const auto& b = raster.native().get_meta();
    if (a.n_rows != b.n_rows || a.n_cols != b.n_cols || a.cell_size != b.cell_size ||
        a.x_min != b.x_min || a.y_min != b.y_min)
        throw std::invalid_argument(std::string(name) + " must share the FlowInfo grid");
}

const lsdtt::lsdtt_raster_cpu& optional_or_uniform(const FlowInfo& flow, const Raster* supplied,
                                                    float value, lsdtt::lsdtt_raster_cpu& storage,
                                                    const char* name)
{
    if (supplied) {
        require_flow_grid(flow, *supplied, name);
        return supplied->native();
    }
    std::vector<float> data(flow.native().full_grid_size(), value);
    std::vector<std::uint8_t> mask(flow.native().mask_array().data(),
                                   flow.native().mask_array().data() + flow.native().full_grid_size());
    storage = lsdtt::lsdtt_raster_cpu(std::move(data), std::move(mask), flow.native().meta());
    return storage;
}

double x_from_col(const lsdtt::lsdtt_raster_meta& meta, int col)
{ return meta.x_min + (static_cast<double>(col) + 0.5) * meta.cell_size; }

double y_from_row(const lsdtt::lsdtt_raster_meta& meta, int row)
{ return meta.y_max() - (static_cast<double>(row) + 0.5) * meta.cell_size; }

nb::object crn_invert_basin_erosion(
    const FlowInfo& flow_owner, nb::object samples, const Raster& production_scaling,
    const std::string& concentration_column, const std::string& nuclide,
    const std::string& muon_scheme, int channel_threshold_pixels,
    const std::string& snapping_method, double snap_max_search_radius_metres,
    std::optional<int> snap_radius_pixels, bool keep_incomplete,
    const Raster* topographic_shielding, const Raster* snow_shielding,
    const Raster* self_shielding, double rock_density_kg_m3)
{
    if (channel_threshold_pixels < 1 || (snap_radius_pixels && *snap_radius_pixels < 0) || rock_density_kg_m3 <= 0.0)
        throw std::invalid_argument("channel_threshold_pixels must be positive, snap_radius_pixels non-negative, and rock_density_kg_m3 positive");
    // The snap options of lsdtt-cosmo-tool's sample_basin_snapping_method,
    // sample_basin_snap_max_search_radius_metres and the deprecated
    // sample_snap_max_search_radius_pixels: the same routine and defaults.
    const lsdtt::outlet_resolution_options snap_options = lsdtt::sample_basin_point_snap_options(
        snapping_method, snap_max_search_radius_metres, snap_radius_pixels ? *snap_radius_pixels : -1,
        flow_owner.native().cell_size(), static_cast<std::uint64_t>(channel_threshold_pixels));
    if (snap_radius_pixels)
        nb::module_::import_("warnings").attr("warn")(
            "snap_radius_pixels is deprecated; use snap_max_search_radius_metres (the radius in pixels is used as given)",
            nb::handle(PyExc_DeprecationWarning), 2);
    require_flow_grid(flow_owner, production_scaling, "production_scaling");

    nb::object geopandas = nb::module_::import_("geopandas");
    if (!nb::isinstance(samples, geopandas.attr("GeoDataFrame")))
        throw std::invalid_argument("samples must be a GeoDataFrame of Point geometries");
    nb::object result = samples.attr("copy")();
    const auto& meta = flow_owner.native().meta();
    if (!result.attr("crs").is_none() && !meta.crs_wkt.empty()) result = result.attr("to_crs")(meta.crs_wkt);
    if (result.attr("crs").is_none() && !meta.crs_wkt.empty())
        throw std::invalid_argument("samples must define a CRS when the flow grid has a CRS");
    if (!nb::cast<bool>(result.attr("columns").attr("__contains__")(concentration_column)))
        throw std::invalid_argument("samples is missing concentration column '" + concentration_column + "'");

    const std::size_t n = nb::cast<std::size_t>(result.attr("shape")[0]);
    nb::object geometry = result.attr("geometry");
    nb::object concentrations = result.attr("__getitem__")(concentration_column);
    lsdtt::lsdtt_raster_cpu topo, snow, self;
    const auto& topo_raster = optional_or_uniform(flow_owner, topographic_shielding, 1.0f, topo, "topographic_shielding");
    const auto& snow_raster = optional_or_uniform(flow_owner, snow_shielding, 0.0f, snow, "snow_shielding");
    const auto& self_raster = optional_or_uniform(flow_owner, self_shielding, 0.0f, self, "self_shielding");
    const double nan = std::numeric_limits<double>::quiet_NaN();
    // The shared sample-status vocabulary (outside_dem, snap_failed,
    // incomplete_basin, ok) after the binding's own input checks
    // (invalid_geometry, invalid_concentration); crn_status_detail says why.
    std::vector<std::string> status(n), detail(n);
    std::vector<int> input_row(n, -1), input_col(n, -1), snapped_row(n, -1), snapped_col(n, -1), search_radius(n, -1);
    std::vector<std::int64_t> outlet_flat(n, -1);
    std::vector<std::uint64_t> contributing_pixels(n, 0), basin_pixels(n, 0);
    std::vector<double> input_x(n, nan), input_y(n, nan), snapped_x(n, nan), snapped_y(n, nan);
    std::vector<double> erosion_rate(n, nan), erosion_rate_mm_kyr(n, nan), predicted_concentration(n, nan), basin_area_m2(n, nan);

    const auto& flow = flow_owner.native();
    for (std::size_t i = 0; i < n; ++i) {
        nb::object point = geometry.attr("iloc")[nb::int_(i)];  // by position, whatever the index
        if (point.is_none() || nb::cast<std::string>(point.attr("geom_type")) != "Point") { status[i] = "invalid_geometry"; continue; }
        input_x[i] = nb::cast<double>(point.attr("x")); input_y[i] = nb::cast<double>(point.attr("y"));
        const double measured = nb::cast<double>(concentrations.attr("iloc")[nb::int_(i)]);
        if (!std::isfinite(measured) || measured <= 0.0) { status[i] = "invalid_concentration"; continue; }
        // Off the grid is a status, not an exception (row_from_y throws there).
        const bool on_grid = input_x[i] >= meta.x_min && input_x[i] < meta.x_min + meta.n_cols * meta.cell_size &&
                             input_y[i] > meta.y_min && input_y[i] <= meta.y_max();
        if (on_grid) { input_row[i] = lsdtt::row_from_y(meta, input_y[i]); input_col[i] = lsdtt::col_from_x(meta, input_x[i]); }
        if (!on_grid || !flow.in_bounds(input_row[i], input_col[i]) || !flow.is_valid_cell(input_row[i], input_col[i])) {
            status[i] = "outside_dem";
            detail[i] = "the point is not on a valid cell of the flow grid (was outside_flow_grid)";
            continue;
        }
        lsdtt::lsdtt_input_point input;
        input.status = lsdtt::lsdtt_point_input_status::success;
        input.row = input_row[i]; input.col = input_col[i];
        const auto snapped = lsdtt::snap_outlet_points(flow, {input}, snap_options).front();
        if (snapped.status != lsdtt::lsdtt_snap_status::success) {
            status[i] = "snap_failed";
            detail[i] = "no channel pixel of >= " + std::to_string(channel_threshold_pixels) + " contributing pixels within "
                      + std::to_string(snap_options.square_snap.max_search_radius_pixels) + " pixels ("
                      + snap_options.snapping_method + "; was channel_not_found)";
            continue;
        }
        snapped_row[i] = snapped.snapped_row; snapped_col[i] = snapped.snapped_col; outlet_flat[i] = snapped.snapped_flat;
        contributing_pixels[i] = snapped.snapped_contributing_pixels; search_radius[i] = snapped.search_radius_pixels;
        snapped_x[i] = x_from_col(meta, snapped.snapped_col); snapped_y[i] = y_from_row(meta, snapped.snapped_row);
        const auto upslope = flow.upslope_nodes(snapped.snapped_flat);
        basin_pixels[i] = static_cast<std::uint64_t>(upslope.size());
        basin_area_m2[i] = static_cast<double>(upslope.size()) * meta.cell_size * meta.cell_size;
        // A basin cut by the grid edge or nodata is missing part of its
        // catchment: reported, not inverted (as lsdtt-cosmo-tool).
        if (!keep_incomplete && !lsdtt::sample_basin_is_complete(flow, snapped.snapped_flat)) {
            status[i] = "incomplete_basin";
            detail[i] = "the basin reaches the grid edge or nodata";
            continue;
        }
        erosion_rate[i] = lsdtt::calculate_eff_erate_from_conc(measured, nuclide, muon_scheme,
            production_scaling.native(), topo_raster, snow_raster, self_raster, flow,
            snapped.snapped_flat, predicted_concentration[i]);
        erosion_rate_mm_kyr[i] = erosion_rate[i] * 1.0e7 / rock_density_kg_m3;
        status[i] = "ok";
    }

    const auto assign = [&result](const char* name, const auto& values) { result.attr("__setitem__")(name, nb::cast(values)); };
    assign("crn_status", status); assign("crn_status_detail", detail); assign("input_x", input_x); assign("input_y", input_y); assign("input_row", input_row); assign("input_col", input_col);
    assign("snapped_row", snapped_row); assign("snapped_col", snapped_col); assign("snapped_x", snapped_x); assign("snapped_y", snapped_y); assign("outlet_flat", outlet_flat);
    assign("channel_contributing_pixels", contributing_pixels); assign("snap_radius_pixels", search_radius); assign("basin_pixels", basin_pixels); assign("basin_area_m2", basin_area_m2);
    assign("erosion_rate_g_cm2_yr", erosion_rate); assign("erosion_rate_mm_kyr", erosion_rate_mm_kyr); assign("predicted_concentration_atoms_g", predicted_concentration);
    return result;
}

nb::object crn_pair_diagnostics(
    nb::object samples, const std::string& mode, const std::string& nuclide_fast,
    const std::string& nuclide_slow, const std::string& concentration_fast_column,
    const std::string& concentration_slow_column, double total_scaling,
    const std::string& muon_scheme, double effective_erosion_rate_old_g_cm2_yr)
{
    if (mode != "burial" && mode != "step_change")
        throw std::invalid_argument("mode must be 'burial' or 'step_change'");
    if (total_scaling <= 0.0 || (mode == "step_change" && effective_erosion_rate_old_g_cm2_yr <= 0.0))
        throw std::invalid_argument("total_scaling and effective_erosion_rate_old_g_cm2_yr must be positive");
    nb::object geopandas = nb::module_::import_("geopandas");
    if (!nb::isinstance(samples, geopandas.attr("GeoDataFrame")))
        throw std::invalid_argument("samples must be a GeoDataFrame");
    nb::object result = samples.attr("copy")();
    const auto has_column = [&result](const std::string& column) {
        return nb::cast<bool>(result.attr("columns").attr("__contains__")(column));
    };
    if (!has_column(concentration_fast_column) || !has_column(concentration_slow_column))
        throw std::invalid_argument("samples is missing one or both concentration columns");

    const std::size_t n = nb::cast<std::size_t>(result.attr("shape")[0]);
    nb::object fast_values = result.attr("__getitem__")(concentration_fast_column);
    nb::object slow_values = result.attr("__getitem__")(concentration_slow_column);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<std::string> status(n);
    std::vector<double> fast(n, nan), slow(n, nan), rate(n, nan), age(n, nan);
    std::vector<double> predicted_fast(n, nan), predicted_slow(n, nan), measured_ratio(n, nan), steady_ratio(n, nan);
    std::vector<bool> burial_required(n, false);
    std::vector<int> n_brackets(n, 0);

    for (std::size_t i = 0; i < n; ++i) {
        fast[i] = nb::cast<double>(fast_values.attr("iloc")[nb::int_(i)]);  // by position, whatever the index
        slow[i] = nb::cast<double>(slow_values.attr("iloc")[nb::int_(i)]);
        if (!std::isfinite(fast[i]) || !std::isfinite(slow[i]) || fast[i] <= 0.0 || slow[i] <= 0.0) {
            status[i] = "invalid_concentration";
            continue;
        }
        if (mode == "burial") {
            const auto diagnostic = lsdtt::crn_burial_diagnostics_pair(
                nuclide_fast, nuclide_slow, fast[i], slow[i], total_scaling, muon_scheme);
            status[i] = lsdtt::crn_solve_status_token(diagnostic.status);
            rate[i] = diagnostic.erate_preburial_g_cm2_yr;
            age[i] = diagnostic.burial_age_yr;
            measured_ratio[i] = diagnostic.ratio_measured;
            steady_ratio[i] = diagnostic.ratio_ss_at_solution;
            burial_required[i] = diagnostic.burial_required;
        } else {
            const auto diagnostic = lsdtt::crn_invert_step_change_pair(
                nuclide_fast, nuclide_slow, fast[i], slow[i],
                effective_erosion_rate_old_g_cm2_yr, total_scaling, muon_scheme);
            status[i] = lsdtt::crn_solve_status_token(diagnostic.status);
            rate[i] = diagnostic.erate_new_g_cm2_yr;
            age[i] = diagnostic.time_since_change_yr;
            predicted_fast[i] = diagnostic.conc_fast_predicted;
            predicted_slow[i] = diagnostic.conc_slow_predicted;
            n_brackets[i] = diagnostic.n_brackets;
        }
    }

    const auto assign = [&result](const char* name, const auto& values) { result.attr("__setitem__")(name, nb::cast(values)); };
    assign("crn_pair_status", status); assign("crn_fast_concentration_atoms_g", fast); assign("crn_slow_concentration_atoms_g", slow);
    assign("crn_pair_erosion_rate_g_cm2_yr", rate); assign("crn_pair_time_yr", age);
    if (mode == "burial") {
        assign("crn_pair_measured_ratio", measured_ratio); assign("crn_pair_steady_state_ratio", steady_ratio);
        assign("crn_pair_burial_required", burial_required);
    } else {
        assign("crn_pair_fast_predicted_atoms_g", predicted_fast); assign("crn_pair_slow_predicted_atoms_g", predicted_slow);
        assign("crn_pair_n_brackets", n_brackets);
    }
    return result;
}

} // namespace

void bind_cosmo_basin(nb::module_& module)
{
    module.def("crn_invert_basin_erosion", &crn_invert_basin_erosion,
        nb::arg("flow"), nb::arg("samples"), nb::arg("production_scaling"), nb::arg("concentration_column") = "concentration",
        nb::arg("nuclide") = "Be10", nb::arg("muon_scheme") = "BraucherBorchers", nb::arg("channel_threshold_pixels") = 1000,
        nb::arg("snapping_method") = "reported_area", nb::arg("snap_max_search_radius_metres") = 300.0,
        nb::arg("snap_radius_pixels") = nb::none(), nb::arg("keep_incomplete") = false,
        nb::arg("topographic_shielding") = nb::none(), nb::arg("snow_shielding") = nb::none(),
        nb::arg("self_shielding") = nb::none(), nb::arg("rock_density_kg_m3") = 2650.0,
        R"doc(Invert basin-mean erosion rates from a point GeoDataFrame.

Points are projected to the flow-grid CRS, snapped to the channel network
meeting ``channel_threshold_pixels`` exactly as ``lsdtt-cosmo-tool`` snaps them
(the same routine and defaults), checked for basin completeness, then inverted
with the native CAIRN solver over each snapped outlet's exact upslope pixel
set. Failed rows remain in the returned GeoDataFrame and are identified by
``crn_status`` and ``crn_status_detail``.

Parameters
----------
flow : FlowInfo
    Flow topology of the (conditioned) DEM.
samples : geopandas.GeoDataFrame
    Point geometries of the river samples (any declared CRS; reprojected to
    the flow grid's CRS) with a concentration column.
production_scaling : Raster
    Production-scaling factor on the flow grid (``crn_production_scaling``).
concentration_column : str, default="concentration"
    Column of measured concentrations in atoms/g (positive).
nuclide : {"Be10", "Al26", "C14"}, default="Be10"
    Cosmogenic nuclide.
muon_scheme : str, default="BraucherBorchers"
    Muon production parameterisation: ``"Braucher"``,
    ``"BraucherBorchers"``, ``"Granger"``, ``"Schaller"`` or
    ``"newCRONUS"``.
channel_threshold_pixels : int, default=1000
    Samples snap to the nearest pixel with at least this many contributing
    pixels (positive).
snapping_method : str, default="reported_area"
    As ``sample_basin_snapping_method`` in ``lsdtt-cosmo-tool``:
    ``"reported_area"``, ``"expanding_square"``, ``"downstream"``,
    ``"largest_area"`` or ``"none"``. The search starts at the sample's own
    pixel. Samples have no reported area here, so ``"reported_area"`` is
    ``"expanding_square"`` (the nearest channel pixel).
snap_max_search_radius_metres : float, default=300.0
    Snapping search radius in metres (``sample_basin_snap_max_search_radius_metres``),
    converted to pixels with the cell size and rounded up.
snap_radius_pixels : int or None, default=None
    Deprecated: use ``snap_max_search_radius_metres``. When given, the radius
    in pixels is used as it is, with a ``DeprecationWarning``.
keep_incomplete : bool, default=False
    As ``sample_basin_keep_incomplete``: invert a sample whose basin reaches
    the grid edge or nodata. By default such a sample gets ``crn_status``
    ``"incomplete_basin"`` and is not inverted, since part of its catchment
    is outside the grid. Set True only when the grid is the whole problem,
    as for a synthetic landscape sampled at its outlet.
topographic_shielding : Raster or None, default=None
    Topographic shielding factor (dimensionless, 0-1; 1 = unshielded) on the
    same grid; None means 1 everywhere.
snow_shielding : Raster or None, default=None
    Snow shielding as an effective depth (g/cm^2); None means 0 (no snow).
self_shielding : Raster or None, default=None
    Self (sample-thickness) shielding as an effective depth (g/cm^2); None
    means 0 (surface sample).
rock_density_kg_m3 : float, default=2650.0
    Rock density (kg/m^3) used to convert to mm/kyr.

Returns
-------
geopandas.GeoDataFrame
    Copy of ``samples`` with columns ``crn_status`` (``"ok"``,
    ``"invalid_geometry"``, ``"invalid_concentration"``, ``"outside_dem"``,
    ``"snap_failed"`` or ``"incomplete_basin"``; ``"outside_dem"`` and
    ``"snap_failed"`` were ``"outside_flow_grid"`` and ``"channel_not_found"``),
    ``crn_status_detail`` (why, empty for ``"ok"``), ``input_x``,
    ``input_y``, ``input_row``, ``input_col``, ``snapped_row``,
    ``snapped_col``, ``snapped_x``, ``snapped_y``, ``outlet_flat``,
    ``channel_contributing_pixels``, ``snap_radius_pixels``,
    ``basin_pixels``, ``basin_area_m2``, ``erosion_rate_g_cm2_yr``,
    ``erosion_rate_mm_kyr``, ``predicted_concentration_atoms_g``.
)doc");
    module.def("crn_pair_diagnostics", &crn_pair_diagnostics,
        nb::arg("samples"), nb::arg("mode") = "burial", nb::arg("nuclide_fast") = "Al26",
        nb::arg("nuclide_slow") = "Be10", nb::arg("concentration_fast_column") = "Al26_CONC",
        nb::arg("concentration_slow_column") = "Be10_CONC", nb::arg("total_scaling") = 1.0,
        nb::arg("muon_scheme") = "BraucherBorchers", nb::arg("effective_erosion_rate_old_g_cm2_yr") = 0.01,
        R"doc(Apply native two-nuclide burial or step-change diagnostics to GeoDataFrame rows.

``mode='burial'`` reports pre-burial erosion, burial age and ratio diagnostics.
``mode='step_change'`` reports the new erosion rate, time since change, and
forward-predicted pair concentrations. Invalid rows remain in place and carry
``crn_pair_status='invalid_concentration'``.

Parameters
----------
samples : geopandas.GeoDataFrame
    Rows with two concentration columns (atoms/g).
mode : {"burial", "step_change"}, default="burial"
    Diagnostic to compute.
nuclide_fast, nuclide_slow : str, default="Al26", "Be10"
    Shorter- and longer-lived nuclides of the pair.
concentration_fast_column, concentration_slow_column : str
    Columns holding the two concentrations (atoms/g).
total_scaling : float, default=1.0
    Combined production scaling x shielding factor (dimensionless,
    positive).
muon_scheme : str, default="BraucherBorchers"
    Muon production parameterisation: ``"Braucher"``,
    ``"BraucherBorchers"``, ``"Granger"``, ``"Schaller"`` or
    ``"newCRONUS"``.
effective_erosion_rate_old_g_cm2_yr : float, default=0.01
    ``"step_change"`` only: erosion rate before the change (g/cm^2/yr).

Returns
-------
geopandas.GeoDataFrame
    Copy of ``samples`` with ``crn_pair_status``,
    ``crn_fast_concentration_atoms_g``, ``crn_slow_concentration_atoms_g``,
    ``crn_pair_erosion_rate_g_cm2_yr`` (pre-burial or new rate) and
    ``crn_pair_time_yr`` (burial age or time since change), plus
    ``crn_pair_measured_ratio``, ``crn_pair_steady_state_ratio``,
    ``crn_pair_burial_required`` (burial) or
    ``crn_pair_fast_predicted_atoms_g``, ``crn_pair_slow_predicted_atoms_g``,
    ``crn_pair_n_brackets`` (step change).
)doc");
}

} // namespace lsdtt3_python
