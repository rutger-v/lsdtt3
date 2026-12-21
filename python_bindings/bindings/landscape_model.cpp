#include <algorithm>
#include <cstdint>
#include <cmath>
#include <new>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <cpu/lsdtt_lem_cpu.hpp>
#include <cpu/lsdtt_lem_parameter_rasters_cpu.hpp>
#include <cpu/lsdtt_stream_power_cpu.hpp>

#include "binding_common.hpp"

namespace lsdtt3_python {
namespace {

std::string boundaries(const std::string& value)
{
    if (value.size() != 4)
        throw std::invalid_argument("boundary_conditions must contain four NESW codes");
    for (const char code : value)
        if (code != 'o' && code != 'n' && code != 'p' && code != 'b')
            throw std::invalid_argument("boundary_conditions use only 'o', 'n', 'p', or 'b'");
    if ((value[0] == 'p') != (value[2] == 'p') ||
        (value[1] == 'p') != (value[3] == 'p'))
        throw std::invalid_argument("periodic boundaries must occur in opposite pairs");
    return value;
}

void require_same_grid(const Raster& a, const Raster& b, const char* name)
{
    const auto& am = a.native().get_meta();
    const auto& bm = b.native().get_meta();
    if (am.n_rows != bm.n_rows || am.n_cols != bm.n_cols ||
        am.x_min != bm.x_min || am.y_min != bm.y_min ||
        am.cell_size != bm.cell_size || am.crs_wkt != bm.crs_wkt)
        throw std::invalid_argument(std::string(name) + " must share the initial DEM grid");
}

std::vector<std::int64_t> pixels_from_object(const Raster& dem, nb::object pixels,
                                              const char* name)
{
    if (pixels.is_none()) return {};
    nb::object numpy = nb::module_::import_("numpy");
    nb::object array = numpy.attr("asarray")(pixels, nb::arg("dtype") = "int64");
    if (nb::cast<std::size_t>(array.attr("size")) == 0) return {};
    if (nb::cast<int>(array.attr("ndim")) != 2)
        throw std::invalid_argument(std::string(name) + " must be an N x 2 array of (row, col)");
    const nb::tuple shape = nb::cast<nb::tuple>(array.attr("shape"));
    if (nb::cast<int>(shape[1]) != 2)
        throw std::invalid_argument(std::string(name) + " must be an N x 2 array of (row, col)");
    const auto& meta = dem.native().get_meta();
    const auto& mask = dem.native().get_mask();
    const auto values = nb::cast<std::vector<std::int64_t>>(array.attr("ravel")());
    std::vector<std::int64_t> result;
    result.reserve(values.size() / 2);
    for (std::size_t i = 0; i < values.size(); i += 2)
    {
        const auto row = values[i], col = values[i + 1];
        if (row < 0 || row >= meta.n_rows || col < 0 || col >= meta.n_cols)
            throw std::invalid_argument(std::string(name) + " contains a pixel outside the raster");
        const auto flat = row * static_cast<std::int64_t>(meta.n_cols) + col;
        if (!mask[static_cast<std::size_t>(flat)])
            throw std::invalid_argument(std::string(name) + " contains a nodata pixel");
        result.push_back(flat);
    }
    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());
    return result;
}

std::vector<std::int64_t> default_fixed_pixels(const Raster& dem, const std::string& bc)
{
    const auto& meta = dem.native().get_meta();
    const auto& mask = dem.native().get_mask();
    const bool fix_n = bc[0] == 'o' || bc[0] == 'b';
    const bool fix_e = bc[1] == 'o' || bc[1] == 'b';
    const bool fix_s = bc[2] == 'o' || bc[2] == 'b';
    const bool fix_w = bc[3] == 'o' || bc[3] == 'b';
    std::vector<std::int64_t> result;
    for (int row = 0; row < meta.n_rows; ++row)
        for (int col = 0; col < meta.n_cols; ++col)
        {
            const auto flat = static_cast<std::int64_t>(row) * meta.n_cols + col;
            if (!mask[static_cast<std::size_t>(flat)]) continue;
            bool fixed = false;
            for (int dr = -1; dr <= 1 && !fixed; ++dr)
                for (int dc = -1; dc <= 1; ++dc)
                {
                    if (dr == 0 && dc == 0) continue;
                    const int rr = row + dr, cc = col + dc;
                    if (rr < 0) fixed = fix_n;
                    else if (rr >= meta.n_rows) fixed = fix_s;
                    else if (cc < 0) fixed = fix_w;
                    else if (cc >= meta.n_cols) fixed = fix_e;
                    else if (!mask[static_cast<std::size_t>(rr) * meta.n_cols + cc])
                    {
                        if (dr < 0) fixed = fix_n;
                        else if (dr > 0) fixed = fix_s;
                        if (dc < 0) fixed = fixed || fix_w;
                        else if (dc > 0) fixed = fixed || fix_e;
                    }
                    if (fixed) break;
                }
            if (fixed) result.push_back(flat);
        }
    return result;
}

std::vector<std::uint8_t> binary_channel_mask(const Raster& dem, const Raster& channels)
{
    require_same_grid(dem, channels, "channel_mask");
    const auto& data = channels.native().get_data();
    const auto& valid = channels.native().get_mask();
    std::vector<std::uint8_t> result(data.size(), 0);
    for (std::size_t i = 0; i < data.size(); ++i)
    {
        if (!valid[i]) continue;
        if (!std::isfinite(data[i]) || (data[i] != 0.0f && data[i] != 1.0f))
            throw std::invalid_argument("channel_mask valid values must be exactly 0 or 1");
        result[i] = static_cast<std::uint8_t>(data[i]);
    }
    return result;
}


// The calibration a Python caller states for a K field. n is the model's own:
// only m and the area convention are exposed, so n is never "unstated".
lsdtt::lsdtt_lem_erodibility_field_options erodibility_options(
    float reference, float m, float n, nb::object stated_m, nb::object stated_convention)
{
    lsdtt::lsdtt_lem_erodibility_field_options o;
    o.reference_erodibility = reference;
    o.model_m_exponent = m;
    o.model_n_exponent = n;
    o.divide_area_by_dx = true;
    o.source_label = "erodibility_field";
    o.stated.n_exponent = n;
    if (!stated_m.is_none()) o.stated.m_exponent = nb::cast<float>(stated_m);
    if (!stated_convention.is_none())
        o.stated.area_convention =
            lsdtt::parse_erodibility_area_convention(nb::cast<std::string>(stated_convention));
    return o;
}

// A Raster strictly on the DEM grid, or a (n_rows, n_cols) array with NaN only
// on DEM nodata. Returns the validated field in the run's convention; the
// validator's warnings become Python UserWarnings.
std::vector<float> erodibility_field_from_object(const lsdtt::lsdtt_raster_cpu& dem,
                                                 nb::object field,
                                                 const lsdtt::lsdtt_lem_erodibility_field_options& o)
{
    lsdtt::lsdtt_lem_erodibility_field f;
    if (nb::isinstance<Raster>(field))
        f = lsdtt::validate_lem_erodibility_field(nb::cast<const Raster&>(field).native(), dem, o);
    else
    {
        nb::object numpy = nb::module_::import_("numpy");
        nb::object array = numpy.attr("asarray")(field, nb::arg("dtype") = "float32");
        const auto& meta = dem.get_meta();
        const nb::tuple shape = nb::cast<nb::tuple>(array.attr("shape"));
        if (nb::cast<int>(array.attr("ndim")) != 2 || nb::cast<int>(shape[0]) != meta.n_rows ||
            nb::cast<int>(shape[1]) != meta.n_cols)
            throw std::invalid_argument("erodibility_field must be a Raster on the DEM grid or a (" +
                                        std::to_string(meta.n_rows) + ", " +
                                        std::to_string(meta.n_cols) + ") array");
        const auto values = nb::cast<std::vector<float>>(array.attr("ravel")());
        std::vector<std::uint8_t> valid(values.size());
        for (std::size_t i = 0; i < values.size(); ++i) valid[i] = std::isnan(values[i]) ? 0 : 1;
        f = lsdtt::validate_lem_erodibility_values(values, valid, dem, o);
    }
    for (const auto& w : f.warnings)
        if (PyErr_WarnEx(PyExc_UserWarning, w.c_str(), 2) < 0) throw nb::python_error();
    return f.values;
}

class LandscapeStepResult
{
public:
    LandscapeStepResult(lsdtt::lsdtt_raster_cpu elevation, lsdtt::lsdtt_lem_step_stats stats,
                        int iteration, float time_years)
        : elevation_(std::move(elevation)), stats_(std::move(stats)), iteration_(iteration),
          time_years_(time_years) {}

    Raster elevation() const { return Raster(elevation_); }
    int iteration() const noexcept { return iteration_; }
    float time_years() const noexcept { return time_years_; }
    float delta_max_elevation() const noexcept { return stats_.delta_max_elevation; }
    float delta_mean_elevation() const noexcept { return stats_.delta_mean_elevation; }
    float max_local_elevation_change() const noexcept { return stats_.max_local_elevation_change; }
    float p999_local_elevation_change() const noexcept { return stats_.p999_local_elevation_change; }
    float mean_erosion_rate() const noexcept { return stats_.mean_erosion_rate; }
    float max_erosion_rate() const noexcept { return stats_.max_erosion_rate; }
    double fluvial_max_courant_number() const noexcept { return stats_.fluvial_max_courant_number; }
    int fluvial_n_substeps() const noexcept { return stats_.fluvial_n_substeps; }
    nb::object erosion_rate() const
    {
        if (stats_.erosion_rate.empty()) return nb::none();
        return nb::cast(Raster(lsdtt::lsdtt_raster_cpu(
            std::vector<float>(stats_.erosion_rate),
            std::vector<std::uint8_t>(elevation_.get_mask()), elevation_.get_meta())));
    }
private:
    lsdtt::lsdtt_raster_cpu elevation_;
    lsdtt::lsdtt_lem_step_stats stats_;
    int iteration_;
    float time_years_;
};

class LandscapeModel
{
public:
    LandscapeModel(const Raster& dem, float timestep, float erodibility, float m_exponent,
                   float n_exponent, float uplift_rate, float hillslope_diffusivity,
                   const std::string& hillslope_model, bool nonlinear_hillslopes,
                   float critical_hillslope_slope, float incision_threshold_area,
                   const std::string& coupling_regime, const std::string& boundary_conditions,
                   const std::string& fluvial_method, nb::object channel_mask,
                   bool hold_channel_mask_fixed, nb::object fixed_pixels, int n_threads,
                   float baselevel_fall_rate, double explicit_fv_r_match,
                   double explicit_fv_cfl_safety, double explicit_fv_nonlocal_fraction,
                   double explicit_fv_nonlocal_activation_ratio,
                   double explicit_fv_nonlocal_deposition_probability,
                   int explicit_fv_nonlocal_max_hops, nb::object erodibility_field,
                   nb::object erodibility_m_exponent, nb::object erodibility_area_convention,
                   const std::string& explicit_fv_integrator, int explicit_fv_rkl2_max_stages,
                   double explicit_fv_rkl2_error_tolerance_metres,
                   const std::string& hillslope_coupling_scheme,
                   const std::string& fluvial_incision_algorithm_choice, double fluvial_cfl_safety,
                   const std::string& fluvial_flux_limiter_algorithm_choice)
        : elevation_(dem.native())
    {
        if (!(erodibility > 0.0f))
            throw std::invalid_argument("erodibility must be > 0 (got " + std::to_string(erodibility) +
                                        "); K = 0 means no fluvial erosion -- use "
                                        "fluvial_method='none' instead");
        if (timestep <= 0.0f || uplift_rate < 0.0f ||
            hillslope_diffusivity < 0.0f || critical_hillslope_slope <= 0.0f ||
            incision_threshold_area < 0.0f)
            throw std::invalid_argument("timestep, critical_hillslope_slope must be positive; rates must be non-negative");
        const std::string bc = boundaries(boundary_conditions);
        if (fluvial_method != "d8" && fluvial_method != "dinf" && fluvial_method != "none")
            throw std::invalid_argument("fluvial_method must be 'd8', 'dinf', or 'none'");
        if (hillslope_model != "none" && hillslope_model != "auto" && hillslope_model != "linear" &&
            hillslope_model != "roering" && hillslope_model != "roering_implicit" &&
            hillslope_model != "linear_implicit" &&
            hillslope_model != "cidre" && hillslope_model != "adi" && hillslope_model != "roering_explicit_fv")
            throw std::invalid_argument("hillslope_model must be 'auto', 'none', 'linear_implicit', 'roering_explicit_fv', "
                                        "'roering_implicit', 'adi', 'cidre', 'linear' or 'roering'");
        // The same rule as lsdtt-lem: auto is linear_implicit, or roering_explicit_fv
        // for the nonlinear law.
        const std::string model = hillslope_model == "none" ? std::string("none")
            : lsdtt::resolve_hillslope_transport_model(hillslope_model, nonlinear_hillslopes);
        const lsdtt::explicit_fv_integrator integrator =
            lsdtt::parse_explicit_fv_integrator(explicit_fv_integrator);
        if (explicit_fv_rkl2_max_stages < 3 || !(explicit_fv_rkl2_error_tolerance_metres >= 0.0))
            throw std::invalid_argument("explicit_fv_rkl2_max_stages must be >= 3 and "
                                        "explicit_fv_rkl2_error_tolerance_metres >= 0");
        if (integrator == lsdtt::explicit_fv_integrator::rkl2 && model != "roering_explicit_fv")
            throw std::invalid_argument("explicit_fv_integrator 'rkl2' needs hillslope_model "
                                        "'roering_explicit_fv'");
        if (integrator == lsdtt::explicit_fv_integrator::rkl2 && explicit_fv_nonlocal_fraction > 0.0)
            throw std::invalid_argument("explicit_fv_integrator 'rkl2' is not available with "
                                        "nonlocal transport");
        if (baselevel_fall_rate < 0.0f || !(explicit_fv_r_match > 0.0 && explicit_fv_r_match < 1.0) ||
            !(explicit_fv_cfl_safety > 0.0 && explicit_fv_cfl_safety <= 1.0) ||
            !(explicit_fv_nonlocal_fraction >= 0.0 && explicit_fv_nonlocal_fraction <= 1.0) ||
            !(explicit_fv_nonlocal_activation_ratio >= 0.0 && explicit_fv_nonlocal_activation_ratio < 1.0) ||
            !(explicit_fv_nonlocal_deposition_probability > 0.0 && explicit_fv_nonlocal_deposition_probability <= 1.0) ||
            explicit_fv_nonlocal_max_hops < 1)
            throw std::invalid_argument("invalid base-level or explicit finite-volume hillslope controls");
        options_.timestep = timestep;
        options_.erodibility = erodibility;
        options_.m_exponent = m_exponent;
        options_.n_exponent = n_exponent;
        options_.uplift_rate = uplift_rate;
        options_.hillslope_diffusivity = hillslope_diffusivity;
        options_.hillslope_transport_model = model == "none" ? std::string("linear_implicit") : model;
        options_.enable_nonlinear_hillslopes = nonlinear_hillslopes;
        options_.critical_hillslope_slope = critical_hillslope_slope;
        options_.incision_threshold_area = incision_threshold_area;
        options_.baselevel_fall_rate = baselevel_fall_rate;
        options_.coupling_regime = lsdtt::parse_hillslope_coupling_regime(coupling_regime);
        options_.boundary_conditions = bc;
        options_.enable_d8_fluvial_erosion = fluvial_method == "d8";
        // Same names, values and refusals as lsdtt-lem.
        options_.fluvial_incision_algorithm_choice =
            lsdtt::parse_fluvial_incision_algorithm(fluvial_incision_algorithm_choice);
        options_.fluvial_flux_limiter = lsdtt::parse_flux_limiter(fluvial_flux_limiter_algorithm_choice);
        if (!(fluvial_cfl_safety > 0.0 && fluvial_cfl_safety <= 1.0))
            throw std::invalid_argument("fluvial_cfl_safety must be in (0, 1]");
        options_.fluvial_cfl_safety = fluvial_cfl_safety;
        if (options_.fluvial_incision_algorithm_choice == lsdtt::fluvial_incision_algorithm::tvd
            && fluvial_method == "dinf")
            throw std::invalid_argument("fluvial_incision_algorithm_choice 'tvd' needs fluvial_method 'd8' "
                                        "(D-infinity splits each knickpoint over two receivers)");
        options_.enable_dinf_fluvial_erosion = fluvial_method == "dinf";
        options_.enable_hillslope_transport = model != "none";
        options_.coupling_scheme = lsdtt::parse_hillslope_coupling_scheme(hillslope_coupling_scheme);
        if (options_.coupling_scheme == lsdtt::hillslope_coupling_scheme::source
            && model != "none" && model != "roering_explicit_fv"
            && !lsdtt::is_backward_euler_hillslope_model(model))
            throw std::invalid_argument("hillslope_coupling_scheme 'source' needs hillslope_model "
                                        "'roering_explicit_fv', 'roering_implicit' or 'linear_implicit'");
        options_.explicit_fv_time_integrator = integrator;
        options_.explicit_fv_rkl2_max_stages = explicit_fv_rkl2_max_stages;
        options_.explicit_fv_rkl2_error_tolerance_metres = explicit_fv_rkl2_error_tolerance_metres;
        options_.enable_uplift = uplift_rate != 0.0f;
        options_.n_threads = n_threads;
        options_.explicit_fv_r_match = explicit_fv_r_match;
        options_.explicit_fv_cfl_safety = explicit_fv_cfl_safety;
        options_.explicit_fv_nonlocal_fraction = explicit_fv_nonlocal_fraction;
        options_.explicit_fv_nonlocal_activation_ratio = explicit_fv_nonlocal_activation_ratio;
        options_.explicit_fv_nonlocal_deposition_probability = explicit_fv_nonlocal_deposition_probability;
        options_.explicit_fv_nonlocal_max_hops = explicit_fv_nonlocal_max_hops;
        if (!channel_mask.is_none())
        {
            const auto& channels = nb::cast<const Raster&>(channel_mask);
            options_.explicit_channel_mask = binary_channel_mask(dem, channels);
        }
        fixed_ = fixed_pixels.is_none() ? default_fixed_pixels(dem, bc)
                                        : pixels_from_object(dem, fixed_pixels, "fixed_pixels");
        if (hold_channel_mask_fixed)
            for (std::size_t i = 0; i < options_.explicit_channel_mask.size(); ++i)
                if (options_.explicit_channel_mask[i]) fixed_.push_back(static_cast<std::int64_t>(i));
        std::sort(fixed_.begin(), fixed_.end());
        fixed_.erase(std::unique(fixed_.begin(), fixed_.end()), fixed_.end());
        stated_m_ = erodibility_m_exponent;
        stated_convention_ = erodibility_area_convention;
        if (!erodibility_m_exponent.is_none() || !erodibility_area_convention.is_none())
            (void)erodibility_options(erodibility, m_exponent, n_exponent,
                                      erodibility_m_exponent, erodibility_area_convention);
        if (!erodibility_field.is_none()) set_erodibility_field(erodibility_field);
    }

    void set_erodibility_field(nb::object field)
    {
        if (field.is_none())
        {
            options_.erodibility_field.clear();
            return;
        }
        options_.erodibility_field = erodibility_field_from_object(
            elevation_, field,
            erodibility_options(options_.erodibility, options_.m_exponent, options_.n_exponent,
                                stated_m_, stated_convention_));
    }

    nb::object erodibility_field() const
    {
        if (options_.erodibility_field.empty()) return nb::none();
        std::vector<float> values = options_.erodibility_field;
        const auto& valid = elevation_.get_mask();
        const float nd = static_cast<float>(elevation_.get_meta().no_data_value);
        for (std::size_t i = 0; i < values.size(); ++i)
            if (!valid[i]) values[i] = nd;
        return nb::cast(Raster(lsdtt::lsdtt_raster_cpu(std::move(values),
            std::vector<std::uint8_t>(valid), elevation_.get_meta())));
    }

    Raster elevation() const { return Raster(elevation_); }
    int iteration() const noexcept { return iteration_; }
    float time_years() const noexcept { return time_years_; }
    std::string coupling_regime() const
    {
        return lsdtt::name_of(lsdtt::resolve_hillslope_coupling_regime(
            options_.coupling_regime, options_.incision_threshold_area,
            !options_.explicit_channel_mask.empty()));
    }
    std::string hillslope_model() const
    {
        return options_.enable_hillslope_transport ? options_.hillslope_transport_model : std::string("none");
    }
    std::string hillslope_coupling_scheme() const
    {
        if (!options_.enable_hillslope_transport) return "split";
        return lsdtt::name_of(lsdtt::resolve_hillslope_coupling_scheme(options_, false));
    }
    void set_forcing(float uplift_rate, float baselevel_fall_rate)
    {
        if (uplift_rate < 0.0f || baselevel_fall_rate < 0.0f)
            throw std::invalid_argument("uplift_rate and baselevel_fall_rate must be non-negative");
        options_.uplift_rate = uplift_rate;
        options_.baselevel_fall_rate = baselevel_fall_rate;
        options_.enable_uplift = uplift_rate != 0.0f;
    }
    Raster channel_mask() const
    {
        auto mask = lsdtt::compute_lem_channel_mask(elevation_, options_);
        std::vector<float> values(mask.begin(), mask.end());
        return Raster(lsdtt::lsdtt_raster_cpu(std::move(values),
            std::vector<std::uint8_t>(elevation_.get_mask()), elevation_.get_meta()));
    }
    LandscapeStepResult step(bool compute_erosion_rate = false)
    {
        options_.compute_erosion_rate_field = compute_erosion_rate;
        auto [next, stats] = lsdtt::run_lem_step(elevation_, options_, fixed_, &hillslope_ws_, &explicit_fv_ws_);
        elevation_ = std::move(next);
        ++iteration_;
        time_years_ += options_.timestep;
        return LandscapeStepResult(elevation_, std::move(stats), iteration_, time_years_);
    }
    LandscapeStepResult run(int n_steps, bool compute_erosion_rate = false)
    {
        if (n_steps <= 0) throw std::invalid_argument("n_steps must be positive");
        LandscapeStepResult result = step(compute_erosion_rate);
        for (int i = 1; i < n_steps; ++i) result = step(compute_erosion_rate);
        return result;
    }
private:
    lsdtt::lsdtt_raster_cpu elevation_;
    lsdtt::lsdtt_lem_options options_;
    std::vector<std::int64_t> fixed_;
    lsdtt::lsdtt_hillslope_newton_workspace hillslope_ws_;
    lsdtt::lsdtt_hillslope_explicit_fv_workspace explicit_fv_ws_;
    int iteration_ = 0;
    float time_years_ = 0.0f;
    nb::object stated_m_ = nb::none();
    nb::object stated_convention_ = nb::none();
};

#ifdef LSDTT_PYTHON_COMPATIBILITY_PROBE
class KeywordCompatibilityProbe
{
public:
    explicit KeywordCompatibilityProbe(int value) : value_(value) {}
    int value() const noexcept { return value_; }

private:
    int value_;
};
#endif

} // namespace

void bind_landscape_model(nb::module_& module)
{
#ifdef LSDTT_PYTHON_COMPATIBILITY_PROBE
    nb::class_<KeywordCompatibilityProbe>(module, "_KeywordCompatibilityProbe")
        .def("__init__", [](KeywordCompatibilityProbe* self, int canonical)
        {
            new (self) KeywordCompatibilityProbe(canonical);
        }, nb::arg("canonical"))
        .def("__init__", [](KeywordCompatibilityProbe* self, int legacy)
        {
            if (PyErr_WarnEx(
                    PyExc_DeprecationWarning,
                    "'legacy' is deprecated; use 'canonical'", 1) < 0)
                throw nb::python_error();
            new (self) KeywordCompatibilityProbe(legacy);
        }, nb::arg("legacy"))
        .def_prop_ro("value", &KeywordCompatibilityProbe::value);
#endif

    nb::class_<LandscapeStepResult>(module, "LandscapeStepResult", R"doc(
Diagnostics and surface produced by one or more landscape-evolution steps.

Authors
-------
B. Gailleton
)doc")
        .def_prop_ro("elevation", &LandscapeStepResult::elevation, "Elevation (m) after the step(s).")
        .def_prop_ro("iteration", &LandscapeStepResult::iteration, "Total number of steps the model has taken.")
        .def_prop_ro("time_years", &LandscapeStepResult::time_years, "Model time (years).")
        .def_prop_ro("delta_max_elevation", &LandscapeStepResult::delta_max_elevation, "Absolute change of the maximum elevation over the last step (m).")
        .def_prop_ro("delta_mean_elevation", &LandscapeStepResult::delta_mean_elevation, "Absolute change of the mean elevation over the last step (m).")
        .def_prop_ro("max_local_elevation_change", &LandscapeStepResult::max_local_elevation_change, "Largest absolute per-pixel elevation change over the last step (m).")
        .def_prop_ro("p999_local_elevation_change", &LandscapeStepResult::p999_local_elevation_change, "99.9th percentile of the absolute per-pixel elevation change (m); a robust steady-state measure.")
        .def_prop_ro("mean_erosion_rate", &LandscapeStepResult::mean_erosion_rate, "Mean erosion rate over the last step (m/yr, before uplift).")
        .def_prop_ro("max_erosion_rate", &LandscapeStepResult::max_erosion_rate, "Largest erosion rate over the last step (m/yr, before uplift).")
        .def_prop_ro("fluvial_max_courant_number", &LandscapeStepResult::fluvial_max_courant_number,
                     "Courant number C = c dt / L of the last D8 fluvial step (0 without one); "
                     "the implicit scheme spreads a knickpoint to about sqrt(dx (1 + C) X) after "
                     "travelling X.")
        .def_prop_ro("fluvial_n_substeps", &LandscapeStepResult::fluvial_n_substeps,
                     "Substeps the tvd fluvial scheme took in the last step (0 for implicit).")
        .def_prop_ro("erosion_rate", &LandscapeStepResult::erosion_rate, nb::sig("def erosion_rate(self) -> Raster | None"), "Per-pixel erosion rate Raster (m/yr, positive = erosion, uplift removed) if requested, else None.");

    nb::class_<LandscapeModel>(module, "LandscapeModel", R"doc(
Stateful coupled fluvial-incision and hillslope-transport landscape model.

The model owns its evolving elevation raster and reuses native hillslope solver
workspaces between calls to ``step`` or ``run``. Each step applies uplift,
stream-power fluvial incision ``E = K a**m S**n`` (``a = A / dx`` the
specific catchment area in m, ``S`` the gradient in m/m, ``E`` in m/yr) and
hillslope transport. Typical use::

    model = lsdtt3.LandscapeModel(dem, timestep_years=100, uplift_rate=1e-4)
    result = model.run(1000)          # 1000 steps of 100 years
    result.elevation.write("evolved.tif")

Parameters
----------
dem : Raster
    Initial, depression-conditioned elevation surface (m) in a projected
    metre CRS.
timestep_years : float, default=100.0
    Duration (years) of each call to ``step``.
erodibility : float, default=0.001
    Stream-power erodibility K (> 0), in the specific-area convention above;
    also the reference K for ``erodibility_field``.
m_exponent, n_exponent : float, default=0.45, 1.0
    Stream-power exponents on specific area and slope.
uplift_rate : float, default=0.0001
    Uniform rock uplift rate in m/yr.
hillslope_diffusivity : float, default=0.001
    Hillslope diffusivity D in m^2/yr.
hillslope_model : {"auto", "none", "linear_implicit", "roering_explicit_fv", "roering_implicit", "adi", "cidre", "linear", "roering"}, default="auto"
    Hillslope process model. ``auto`` is ``linear_implicit`` (linear diffusion
    by backward Euler), or ``roering_explicit_fv`` (the Roering et al. 1999 law
    by explicit finite volumes, ``rkl2`` integrator by default) when
    ``nonlinear_hillslopes`` is True. ``roering_implicit`` is the backward-Euler
    Roering solver, ``adi`` implicit linear diffusion, ``cidre`` Carretier et
    al. (2016); ``linear`` and ``roering`` are explicit solvers kept for
    testing. ``none`` disables hillslope transport. The same names as
    lsdtt-lem's ``hillslope_model``.
nonlinear_hillslopes : bool, default=False
    Use the Roering nonlinear flux law (lsdtt-lem ``enable_nonlinear_hillslopes``).
    It chooses the model under ``auto`` and the law for ``cidre``; models named
    after a law ignore it (``roering_*`` always nonlinear, ``linear_implicit``
    and ``adi`` always linear).
critical_hillslope_slope : float, default=0.8
    Critical gradient S_c (m/m) of the nonlinear flux law.
incision_threshold_specific_area : float, default=0.0
    Channel threshold in specific catchment area A/dx (metres); zero supports fully coupled runs.
incision_threshold_area : float, default=0.0
    Deprecated alias of ``incision_threshold_specific_area`` (emits a
    ``DeprecationWarning``).
coupling_regime : {"automatic", "coupled", "channels_as_boundaries"}, default="automatic"
    ``coupled``: hillslope and fluvial processes act everywhere, so valleys
    and drainage density emerge; ``channels_as_boundaries``: channel pixels
    (above the threshold or in ``channel_mask``) are fixed boundaries of the
    hillslope solve; ``automatic`` chooses ``channels_as_boundaries`` when a
    positive threshold or a channel mask is given, else ``coupled``.
boundary_conditions : str, default='oooo'
    Four NESW codes: ``o`` open, ``n`` no-flux, ``p`` periodic, ``b`` base
    level.
fluvial_method : {"d8", "dinf", "none"}, default="d8"
    Fluvial incision routing method, or ``none`` for hillslope-only evolution.
channel_mask : Raster or None, default=None
    Same-grid 0/1 imposed channel raster.
hold_channel_mask_fixed : bool, default=False
    Add imposed channel pixels to the fixed-elevation set.
fixed_pixels : array-like of int or None, default=None
    Explicit N x 2 ``(row, col)`` fixed-elevation cells. None uses the open
    and base-level edges.
n_threads : int, default=0
    OpenMP thread count; zero uses the runtime default.
baselevel_fall_rate : float, default=0.0
    Downward motion of fixed base-level cells in m/yr.
explicit_fv_r_match : float, default=0.99
    ``roering_explicit_fv`` only: slope ratio r = S / S_c (0 < r < 1) above which the
    nonlinear mobility ``1 / (1 - r**2)`` is continued linearly, avoiding
    the singularity at S_c.
explicit_fv_cfl_safety : float, default=0.9
    ``roering_explicit_fv`` only: stability safety factor on the substep (0 < f <= 1).
explicit_fv_nonlocal_fraction : float, default=0.0
    ``roering_explicit_fv`` only: fraction of near-critical excess flux moved
    non-locally (0 keeps the local solver exactly).
explicit_fv_nonlocal_activation_ratio : float, default=0.8
    ``roering_explicit_fv`` only: slope / S_c ratio (0-1) above which non-local
    transfer starts.
explicit_fv_nonlocal_deposition_probability : float, default=0.5
    ``roering_explicit_fv`` only: probability (0-1] that non-local material deposits at
    each hop.
explicit_fv_nonlocal_max_hops : int, default=4
    ``roering_explicit_fv`` only: largest number of cells non-local material travels.
erodibility_field : Raster or numpy.ndarray or None, default=None
    Per-pixel absolute erodibility K replacing ``erodibility`` in the fluvial
    step: a Raster strictly on the DEM grid or a ``(n_rows, n_cols)`` array
    (NaN only on DEM nodata). Every valid pixel needs a finite K > 0.
erodibility_m_exponent : float or None, default=None
    The m the field was calibrated for; a different m raises ``ValueError``.
erodibility_area_convention : {"map_area", "specific_area"} or None, default=None
    Area convention of the field; ``map_area`` K is converted by dx**m.
explicit_fv_integrator : {"auto", "ftcs", "rkl2"}, default="auto"
    ``roering_explicit_fv`` only: time integrator. ``ftcs`` forward Euler
    subcycled at its stability limit; ``rkl2`` second-order
    Runge-Kutta-Legendre super-time-stepping with error control (Meyer et al.
    2014); ``auto`` uses ``rkl2`` except where ``ftcs`` needs at most three
    substeps, and with nonlocal transport, where ``rkl2`` is not available.
explicit_fv_rkl2_max_stages : int, default=81
    ``rkl2`` only: most stages in one superstep (>= 3).
explicit_fv_rkl2_error_tolerance_metres : float, default=0.001
    ``rkl2`` only: largest estimated error of one superstep at any cell (m);
    0 disables error control.
hillslope_coupling_scheme : {"auto", "split", "source"}, default="auto"
    How uplift and incision reach the hillslope step. ``split``: rivers cut,
    then hillslopes respond. ``source``: uplift and incision enter the
    hillslope solve as a steady rate over the step (``roering_explicit_fv``,
    ``roering_implicit`` and ``linear_implicit`` only). ``auto``: ``source``
    where the model can take it, else ``split``.
fluvial_incision_algorithm_choice : {"implicit", "tvd"}, default="implicit"
    D8 fluvial scheme (lsdtt-lem names). ``implicit``: the Braun & Willett
    (2013) sweep, stable at any timestep but first order, so knickpoints spread
    to about sqrt(dx (1 + C) X) after travelling X (C is
    ``LandscapeStepResult.fluvial_max_courant_number``). ``tvd``: an explicit
    flux-limited scheme (after Campforts et al. 2017) in an
    erodibility-weighted chi coordinate, substepped within the timestep;
    knickpoints stay a few cells wide. Needs ``fluvial_method='d8'``.
fluvial_cfl_safety : float, default=0.9
    ``tvd`` only: Courant number of each substep, in (0, 1].
fluvial_flux_limiter_algorithm_choice : {"van_leer", "minmod", "mc", "superbee", "upwind"}, default="van_leer"
    ``tvd`` only: the flux limiter; ``upwind`` is first order.

Authors
-------
B. Gailleton
)doc")
        .def(nb::init<const Raster&, float, float, float, float, float, float,
                      const std::string&, bool, float, float, const std::string&,
                      const std::string&, const std::string&, nb::object, bool,
                      nb::object, int, float, double, double, double, double, double, int,
                      nb::object, nb::object, nb::object, const std::string&, int, double,
                      const std::string&, const std::string&, double, const std::string&>(),
             nb::arg("dem"), nb::arg("timestep_years") = 100.0f,
             nb::arg("erodibility") = 1.0e-3f, nb::arg("m_exponent") = 0.45f,
             nb::arg("n_exponent") = 1.0f, nb::arg("uplift_rate") = 1.0e-4f,
             nb::arg("hillslope_diffusivity") = 1.0e-3f,
             nb::arg("hillslope_model") = "auto", nb::arg("nonlinear_hillslopes") = false,
              nb::arg("critical_hillslope_slope") = 0.8f,
              nb::arg("incision_threshold_specific_area") = 0.0f,
             nb::arg("coupling_regime") = "automatic", nb::arg("boundary_conditions") = "oooo",
             nb::arg("fluvial_method") = "d8", nb::arg("channel_mask") = nb::none(),
             nb::arg("hold_channel_mask_fixed") = false, nb::arg("fixed_pixels") = nb::none(),
             nb::arg("n_threads") = 0, nb::arg("baselevel_fall_rate") = 0.0f,
             nb::arg("explicit_fv_r_match") = 0.99, nb::arg("explicit_fv_cfl_safety") = 0.9,
             nb::arg("explicit_fv_nonlocal_fraction") = 0.0,
             nb::arg("explicit_fv_nonlocal_activation_ratio") = 0.8,
             nb::arg("explicit_fv_nonlocal_deposition_probability") = 0.5,
             nb::arg("explicit_fv_nonlocal_max_hops") = 4,
             nb::arg("erodibility_field") = nb::none(),
             nb::arg("erodibility_m_exponent") = nb::none(),
             nb::arg("erodibility_area_convention") = nb::none(),
             nb::arg("explicit_fv_integrator") = "auto", nb::arg("explicit_fv_rkl2_max_stages") = 81,
             nb::arg("explicit_fv_rkl2_error_tolerance_metres") = 1.0e-3,
             nb::arg("hillslope_coupling_scheme") = "auto",
             nb::arg("fluvial_incision_algorithm_choice") = "implicit",
             nb::arg("fluvial_cfl_safety") = 0.9,
             nb::arg("fluvial_flux_limiter_algorithm_choice") = "van_leer", R"doc(
Create a coupled landscape-evolution model from an in-memory DEM.

Parameters
----------
dem : Raster
    Initial, depression-conditioned elevation surface.
timestep_years : float, optional
    Duration of each call to ``step``.
erodibility, m_exponent, n_exponent : float, optional
    Stream-power incision parameters. ``erodibility`` must be > 0; it is also the
    reference K for ``erodibility_field``.
uplift_rate, hillslope_diffusivity : float, optional
    Uniform uplift in m yr⁻¹ and hillslope diffusivity in m² yr⁻¹.
hillslope_model : {"auto", "none", "linear_implicit", "roering_explicit_fv", "roering_implicit", "adi", "cidre", "linear", "roering"}, optional
    Hillslope process model (lsdtt-lem names). ``auto`` is ``linear_implicit``, or
    ``roering_explicit_fv`` when ``nonlinear_hillslopes``. ``none`` disables hillslope transport.
nonlinear_hillslopes, critical_hillslope_slope : bool, float, optional
    Roering nonlinear-flux controls; models named after a law ignore the flag.
incision_threshold_specific_area : float, optional
    Channel threshold in specific catchment area A/dx (metres); zero supports fully coupled runs.
coupling_regime : {"automatic", "coupled", "channels_as_boundaries"}, optional
    Whether hillslope channels emerge or are imposed.
boundary_conditions : str, optional
    Four NESW open, no-flux, periodic, or base-level codes.
fluvial_method : {"d8", "dinf", "none"}, optional
    Fluvial incision routing method, or ``none`` for hillslope-only evolution.
channel_mask : Raster, optional
    Same-grid binary imposed channel raster.
hold_channel_mask_fixed : bool, optional
    Add imposed channel pixels to the fixed-elevation set.
fixed_pixels : array-like of int, optional
    Explicit N-by-2 ``(row, col)`` fixed-elevation cells. Defaults to open/base-level edges.
n_threads : int, optional
    OpenMP thread count; zero uses the runtime default.
baselevel_fall_rate : float, optional
    Downward motion of fixed base-level cells in m yr⁻¹.
explicit_fv_r_match, explicit_fv_cfl_safety, explicit_fv_nonlocal_fraction : float, optional
    Explicit finite-volume calibration, stability, and optional nonlocal-transfer controls.
erodibility_field : Raster or numpy.ndarray, optional
    Per-pixel absolute erodibility K replacing ``erodibility`` in the fluvial step: a
    Raster strictly on the DEM grid or a ``(n_rows, n_cols)`` array (NaN only on DEM
    nodata). Every valid pixel needs a finite K > 0.
erodibility_m_exponent : float, optional
    The m the field was calibrated for; a different m raises ``ValueError``.
erodibility_area_convention : {"map_area", "specific_area"}, optional
    Area convention of the field; ``map_area`` K is converted by dx**m.
explicit_fv_integrator, explicit_fv_rkl2_max_stages, explicit_fv_rkl2_error_tolerance_metres : str, int, float, optional
    Time integration of ``roering_explicit_fv``: ``auto`` (rkl2 where available), ``ftcs`` or ``rkl2``,
    with the rkl2 stage limit and error tolerance (m).
hillslope_coupling_scheme : {"auto", "split", "source"}, optional
    How uplift and incision reach the hillslope step.
fluvial_incision_algorithm_choice, fluvial_cfl_safety, fluvial_flux_limiter_algorithm_choice : str, float, str, optional
    D8 fluvial scheme (``implicit`` or ``tvd``), and the substep Courant number and limiter of ``tvd``.

Returns
-------
LandscapeModel
    Ready-to-step evolving model.

Authors
-------
B. Gailleton
)doc")
        .def("__init__", [](LandscapeModel* self, const Raster& dem,
              float timestep, float erodibility, float m_exponent, float n_exponent,
              float uplift_rate, float hillslope_diffusivity,
              const std::string& hillslope_model, bool nonlinear_hillslopes,
              float critical_hillslope_slope, float incision_threshold_area,
              const std::string& coupling_regime, const std::string& boundary_conditions,
              const std::string& fluvial_method, nb::object channel_mask,
              bool hold_channel_mask_fixed, nb::object fixed_pixels, int n_threads,
              float baselevel_fall_rate, double explicit_fv_r_match,
              double explicit_fv_cfl_safety, double explicit_fv_nonlocal_fraction,
              double explicit_fv_nonlocal_activation_ratio,
              double explicit_fv_nonlocal_deposition_probability,
              int explicit_fv_nonlocal_max_hops, nb::object erodibility_field,
              nb::object erodibility_m_exponent, nb::object erodibility_area_convention,
              const std::string& explicit_fv_integrator, int explicit_fv_rkl2_max_stages,
              double explicit_fv_rkl2_error_tolerance_metres,
              const std::string& hillslope_coupling_scheme,
              const std::string& fluvial_incision_algorithm_choice, double fluvial_cfl_safety,
              const std::string& fluvial_flux_limiter_algorithm_choice)
        {
            if (PyErr_WarnEx(PyExc_DeprecationWarning,
                    "'incision_threshold_area' is deprecated; use "
                    "'incision_threshold_specific_area'", 1) < 0)
                throw nb::python_error();
            new (self) LandscapeModel(
                dem, timestep, erodibility, m_exponent, n_exponent, uplift_rate,
                hillslope_diffusivity, hillslope_model, nonlinear_hillslopes,
                critical_hillslope_slope, incision_threshold_area, coupling_regime,
                boundary_conditions, fluvial_method, channel_mask,
                hold_channel_mask_fixed, fixed_pixels, n_threads,
                baselevel_fall_rate, explicit_fv_r_match, explicit_fv_cfl_safety,
                explicit_fv_nonlocal_fraction, explicit_fv_nonlocal_activation_ratio,
                explicit_fv_nonlocal_deposition_probability, explicit_fv_nonlocal_max_hops,
                erodibility_field, erodibility_m_exponent, erodibility_area_convention,
                explicit_fv_integrator, explicit_fv_rkl2_max_stages,
                explicit_fv_rkl2_error_tolerance_metres, hillslope_coupling_scheme,
                fluvial_incision_algorithm_choice, fluvial_cfl_safety,
                fluvial_flux_limiter_algorithm_choice);
        }, nb::arg("dem"), nb::arg("timestep_years") = 100.0f,
           nb::arg("erodibility") = 1.0e-3f, nb::arg("m_exponent") = 0.45f,
           nb::arg("n_exponent") = 1.0f, nb::arg("uplift_rate") = 1.0e-4f,
           nb::arg("hillslope_diffusivity") = 1.0e-3f,
           nb::arg("hillslope_model") = "auto", nb::arg("nonlinear_hillslopes") = false,
           nb::arg("critical_hillslope_slope") = 0.8f,
           nb::arg("incision_threshold_area") = 0.0f,
           nb::arg("coupling_regime") = "automatic", nb::arg("boundary_conditions") = "oooo",
           nb::arg("fluvial_method") = "d8", nb::arg("channel_mask") = nb::none(),
           nb::arg("hold_channel_mask_fixed") = false, nb::arg("fixed_pixels") = nb::none(),
           nb::arg("n_threads") = 0, nb::arg("baselevel_fall_rate") = 0.0f,
           nb::arg("explicit_fv_r_match") = 0.99, nb::arg("explicit_fv_cfl_safety") = 0.9,
           nb::arg("explicit_fv_nonlocal_fraction") = 0.0,
           nb::arg("explicit_fv_nonlocal_activation_ratio") = 0.8,
           nb::arg("explicit_fv_nonlocal_deposition_probability") = 0.5,
           nb::arg("explicit_fv_nonlocal_max_hops") = 4,
           nb::arg("erodibility_field") = nb::none(),
           nb::arg("erodibility_m_exponent") = nb::none(),
           nb::arg("erodibility_area_convention") = nb::none(),
           nb::arg("explicit_fv_integrator") = "auto", nb::arg("explicit_fv_rkl2_max_stages") = 81,
           nb::arg("explicit_fv_rkl2_error_tolerance_metres") = 1.0e-3,
           nb::arg("hillslope_coupling_scheme") = "auto",
           nb::arg("fluvial_incision_algorithm_choice") = "implicit",
           nb::arg("fluvial_cfl_safety") = 0.9,
           nb::arg("fluvial_flux_limiter_algorithm_choice") = "van_leer")
        .def_prop_ro("elevation", &LandscapeModel::elevation, "Current elevation Raster (m).")
        .def_prop_ro("erodibility_field", &LandscapeModel::erodibility_field,
                     "The per-pixel erodibility in use (run convention), or None.")
        .def("set_erodibility_field", &LandscapeModel::set_erodibility_field,
             nb::arg("field").none(), R"doc(
Replace the per-pixel erodibility used by subsequent steps.

Parameters
----------
field : Raster, numpy.ndarray or None
    Absolute K strictly on the model grid (Raster), or a ``(n_rows, n_cols)`` array
    with NaN only on DEM nodata; ``None`` returns to the scalar ``erodibility``.
    Every valid pixel needs a finite K > 0.

Returns
-------
None

Authors
-------
B. Gailleton
)doc")
        .def_prop_ro("iteration", &LandscapeModel::iteration, "Number of steps taken so far.")
        .def_prop_ro("time_years", &LandscapeModel::time_years, "Model time (years).")
        .def_prop_ro("coupling_regime", &LandscapeModel::coupling_regime,
                     "Resolved coupling experiment: coupled or channels_as_boundaries.")
        .def_prop_ro("hillslope_model", &LandscapeModel::hillslope_model,
                     "Name of the hillslope model in use (auto resolved), or 'none'.")
        .def_prop_ro("hillslope_coupling_scheme", &LandscapeModel::hillslope_coupling_scheme,
                     "Resolved hillslope coupling scheme: split or source.")
        .def("set_forcing", &LandscapeModel::set_forcing,
             nb::arg("uplift_rate"), nb::arg("baselevel_fall_rate") = 0.0f, R"doc(
Change the uniform tectonic/base-level forcing used by subsequent steps.

Parameters
----------
uplift_rate, baselevel_fall_rate : float
    Non-negative uplift and fixed-base-level lowering rates in m yr⁻¹.

Returns
-------
None

Authors
-------
B. Gailleton
)doc")
        .def("channel_mask", &LandscapeModel::channel_mask, R"doc(
Return the imposed or currently threshold-derived channel mask.

Returns
-------
Raster
    Binary channel raster on the current model grid.

Authors
-------
B. Gailleton
)doc")
        .def("step", &LandscapeModel::step, nb::arg("compute_erosion_rate") = false, R"doc(
Advance the coupled model by one configured timestep.

Parameters
----------
compute_erosion_rate : bool, optional
    Include a per-pixel, signed erosion-rate raster in the result.

Returns
-------
LandscapeStepResult
    Updated surface and diagnostics.

Authors
-------
B. Gailleton
)doc")
        .def("run", &LandscapeModel::run, nb::arg("n_steps"),
             nb::arg("compute_erosion_rate") = false, R"doc(
Advance the coupled model repeatedly and return the final step result.

Parameters
----------
n_steps : int
    Number of timesteps to execute.
compute_erosion_rate : bool, optional
    Include a per-pixel, signed erosion-rate raster for the final step.

Returns
-------
LandscapeStepResult
    Final surface and diagnostics.

Authors
-------
B. Gailleton
)doc");
}

} // namespace lsdtt3_python
