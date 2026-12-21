#include <cstdint>
#include <cctype>
#include <cstring>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <cpl_vsi.h>
#include <gdal_utils.h>
#include <gdal_priv.h>
#include <ogr_spatialref.h>

#include <core/lsdtt_data_loader.hpp>
#include <core/lsdtt_raster_meta.hpp>
#include <cpu/lsdtt_raster_algebra.hpp>
#include <cpu/lsdtt_raster_flow_preprocessing_cpu.hpp>
#include <cpu/lsdtt_raster_nodata_filling_cpu.hpp>
#include <cpu/lsdtt_raster_cpu.hpp>
#include <cpu/lsdtt_raster_surface_metrics_cpu.hpp>
#include <cpu/lsdtt_raster_mosaic_cpu.hpp>
#include <cpu/lsdtt_vector_rasterise_cpu.hpp>
#include <cpu/lsdtt_raster_fetch_void_fill_cpu.hpp>
#include <cpu/lsdtt_sea_mask_cpu.hpp>
#include <nanobind/stl/pair.h>


#include "binding_common.hpp"

namespace lsdtt3_python {
namespace {
Raster add_uniform_noise(const Raster& raster, std::uint64_t seed, float magnitude)
{
    if (magnitude < 0.0f)
    {
        throw std::invalid_argument("magnitude must be non-negative");
    }

    const lsdtt::lsdtt_raster_cpu& source = raster.native();
    std::vector<float> data = source.get_data();
    std::vector<std::uint8_t> mask = source.get_mask();
    std::mt19937_64 generator(seed);
    std::uniform_real_distribution<float> distribution(-magnitude, magnitude);

    for (std::size_t i = 0; i < data.size(); ++i)
    {
        if (mask[i] != 0)
        {
            data[i] += distribution(generator);
        }
    }

    return Raster(lsdtt::lsdtt_raster_cpu(
        std::move(data), std::move(mask), source.get_meta()
    ));
}

Raster set_nodata_rectangle(
    const Raster& raster,
    int row_start,
    int row_stop,
    int col_start,
    int col_stop)
{
    const lsdtt::lsdtt_raster_cpu& source = raster.native();
    const auto& meta = source.get_meta();
    if (row_start < 0 || row_stop > meta.n_rows || row_start >= row_stop ||
        col_start < 0 || col_stop > meta.n_cols || col_start >= col_stop)
    {
        throw std::invalid_argument(
            "rectangle must be non-empty and lie within the raster"
        );
    }

    std::vector<float> data = source.get_data();
    std::vector<std::uint8_t> mask = source.get_mask();
    const float nodata = static_cast<float>(meta.no_data_value);
    for (int row = row_start; row < row_stop; ++row)
    {
        for (int col = col_start; col < col_stop; ++col)
        {
            const std::size_t index = static_cast<std::size_t>(row) * meta.n_cols + col;
            data[index] = nodata;
            mask[index] = 0;
        }
    }

    return Raster(lsdtt::lsdtt_raster_cpu(
        std::move(data), std::move(mask), meta
    ));
}

Raster fill_interior_nodata(
    const Raster& raster,
    const std::string& method,
    int max_iter,
    float tolerance,
    int n_threads)
{
    lsdtt::nodata_fill_method fill_method;
    if (method == "laplacian")
    {
        fill_method = lsdtt::nodata_fill_method::laplacian;
    }
    else if (method == "iterative")
    {
        fill_method = lsdtt::nodata_fill_method::iterative_weighted_average;
    }
    else
    {
        throw std::invalid_argument(
            "method must be 'laplacian' or 'iterative'"
        );
    }

    if (max_iter <= 0)
    {
        throw std::invalid_argument("max_iter must be positive");
    }
    if (tolerance <= 0.0f)
    {
        throw std::invalid_argument("tolerance must be positive");
    }

    return Raster(lsdtt::fill_interior_nodata(
        raster.native(), fill_method, max_iter, tolerance, n_threads
    ));
}

Raster clip_to_maximum_rectangle(const Raster& raster)
{
    return Raster(lsdtt::clip_to_maximum_rectangle(raster.native()));
}

Raster mask_to_nodata(const Raster& raster, float threshold, bool below)
{
    return Raster(lsdtt::mask_to_nodata_using_threshold(
        raster.native(), threshold, below
    ));
}

Raster threshold_above(const Raster& raster, float threshold)
{
    return Raster(lsdtt::algebra::raster_binary_true_above_threshold(
        raster.native(), threshold
    ));
}

Raster threshold_below(const Raster& raster, float threshold)
{
    return Raster(lsdtt::algebra::raster_binary_true_below_threshold(
        raster.native(), threshold
    ));
}

Raster invert_binary_mask(const Raster& raster)
{
    return Raster(lsdtt::algebra::invert_binary_mask(raster.native()));
}

Raster mask_by_binary(const Raster& values, const Raster& keep_mask)
{
    return Raster(lsdtt::algebra::raster_mask_by_binary_keep(
        values.native(), keep_mask.native()
    ));
}

Raster add(const Raster& a, const Raster& b)
{
    return Raster(lsdtt::algebra::raster_add(a.native(), b.native()));
}

Raster subtract(const Raster& a, const Raster& b)
{
    return Raster(lsdtt::algebra::raster_subtract(a.native(), b.native()));
}

Raster multiply(const Raster& a, const Raster& b)
{
    return Raster(lsdtt::algebra::raster_multiply(a.native(), b.native()));
}

Raster absolute(const Raster& raster)
{
    return Raster(lsdtt::algebra::raster_abs(raster.native()));
}

Raster divide(const Raster& a, const Raster& b)
{
    return Raster(lsdtt::algebra::raster_divide(a.native(), b.native()));
}

Raster scale(const Raster& raster, float factor)
{
    return Raster(lsdtt::algebra::raster_scale(raster.native(), factor));
}

Raster normalize_unit_interval(const Raster& raster)
{
    return Raster(lsdtt::algebra::raster_normalise_unit_interval(raster.native()));
}

// ---- fill_raster_voids (the fill stage of lsdtt-raster-preprocessing) ----
class VoidFillResult
{
public:
    explicit VoidFillResult(lsdtt::lsdtt_void_fill_stage_result r) : r_(std::move(r)) {}
    const lsdtt::lsdtt_void_fill_stage_result& native() const noexcept { return r_; }

    Raster filled() const { return Raster(r_.fill.filled); }
    Raster code() const
    {
        const auto& meta = r_.fill.filled.get_meta();
        const std::size_t n = static_cast<std::size_t>(r_.fill.code.n_rows()) *
                              static_cast<std::size_t>(r_.fill.code.n_cols());
        std::vector<float> data(n, 255.0f);
        std::vector<std::uint8_t> mask(n, 0);
        const std::uint8_t* c = r_.fill.code.data();
        for (std::size_t i = 0; i < n; ++i)
        {
            data[i] = static_cast<float>(c[i]);
            mask[i] = c[i] == 255 ? 0 : 1;
        }
        auto code_meta = meta;
        code_meta.no_data_value = 255.0;
        return Raster(lsdtt::lsdtt_raster_cpu(std::move(data), std::move(mask), code_meta));
    }

private:
    lsdtt::lsdtt_void_fill_stage_result r_;
};

VoidFillResult fill_raster_voids(
    const Raster& raster, nb::object secondary, const std::string& nodata_fill_method_choice,
    const std::string& nodata_fill_scope_choice, double nodata_fill_sea_tolerance_metres,
    double nodata_fill_min_elevation, const std::string& sea_mask_fname,
    const std::string& sea_mask_layer, const std::string& sea_mask_side_choice,
    double sea_mask_max_distance_metres, const std::string& resampling_method,
    bool nodata_fill_allow_datum_mismatch, int nodata_fill_max_iter, int n_threads)
{
    lsdtt::lsdtt_void_fill_stage_options o;
    o.fill.method = nodata_fill_method_choice;
    o.fill.scope = nodata_fill_scope_choice;
    o.fill.sea_tolerance_metres = nodata_fill_sea_tolerance_metres;
    if (nodata_fill_min_elevation != -9999.0)
        o.fill.min_elevation = nodata_fill_min_elevation;
    o.fill.max_iter = nodata_fill_max_iter;
    o.fill.n_threads = n_threads;
    o.resampling = resampling_method;
    o.allow_datum_mismatch = nodata_fill_allow_datum_mismatch;
    if (nodata_fill_max_iter <= 0) throw std::invalid_argument("nodata_fill_max_iter must be positive");

    // The secondary: a file path, or a Raster staged in /vsimem.
    static std::uint64_t counter = 0;
    std::string secondary_path, secondary_label, staged;
    if (!secondary.is_none())
    {
        if (nb::isinstance<Raster>(secondary))
        {
            staged = "/vsimem/lsdtt3-void-fill-secondary-" + std::to_string(++counter) + ".tif";
            nb::cast<const Raster&>(secondary).write(staged, "gtiff");
            secondary_path = staged;
            secondary_label = "secondary raster";
        }
        else
        {
            secondary_path = nb::cast<std::string>(nb::str(secondary));
            secondary_label = secondary_path;
        }
    }
    struct unstage { std::string p; ~unstage() { if (!p.empty()) VSIUnlink(p.c_str()); } } guard{staged};

    const std::string option_error = lsdtt::check_void_fill_options(
        o.fill, !secondary_path.empty(), "secondary");
    if (!option_error.empty()) throw std::invalid_argument(option_error);

    // The sea from a vector: its sea side is sea, every other cell land.
    const lsdtt::lsdtt_raster_cpu& dem = raster.native();
    std::vector<std::string> notes;
    lsdtt::lsdtt_sea_land_masks masks;
    const bool have_vector = !sea_mask_fname.empty();
    if (have_vector)
    {
        lsdtt::sea_mask_options so;
        so.side = lsdtt::parse_sea_side_choice(sea_mask_side_choice, "sea_mask_side_choice");
        so.max_distance_metres = sea_mask_max_distance_metres;
        masks = lsdtt::sea_and_land_from_vector(dem, sea_mask_fname, sea_mask_layer, so, notes);
        if (nodata_fill_min_elevation != -9999.0)
        {
            if (PyErr_WarnEx(PyExc_UserWarning, "nodata_fill_min_elevation is ignored: "
                             "sea_mask_fname decides the sea (every other void is land)", 2) < 0)
                throw nb::python_error();
            o.fill.min_elevation = std::numeric_limits<double>::quiet_NaN();
        }
    }

    lsdtt::lsdtt_void_fill_stage_result r = lsdtt::fill_raster_voids(
        dem, "", secondary_path, secondary_label,
        have_vector && masks.n_sea > 0 ? &masks.sea : nullptr,
        have_vector ? &masks.land : nullptr, o);
    for (const auto& n : notes) r.notes.push_back(n);
    for (const auto& w : r.warnings)
        if (PyErr_WarnEx(PyExc_UserWarning, w.c_str(), 2) < 0) throw nb::python_error();
    if (!r.ok) throw std::runtime_error(r.message);
    return VoidFillResult(std::move(r));
}
} // namespace

void bind_raster_basic_ops(nb::module_& m)
{
    nb::class_<VoidFillResult>(m, "VoidFillResult", R"doc(
Result of :func:`fill_raster_voids` (and the fill stage of
lsdtt-fetch-raster / lsdtt-raster-preprocessing): the filled raster, what was
done to each cell, and the counts.
)doc")
        .def_prop_ro("filled", &VoidFillResult::filled, "The filled raster (a new Raster).")
        .def_prop_ro("code", &VoidFillResult::code, R"doc(
What the fill did per cell, as a Raster (nodata 255): 0 valid in the input,
1 filled by laplacian or iterative_weighted_average, 2 secondary + delta
(delta_surface), 3 secondary pasted in (secondary_direct), 4 left nodata,
5 flat_minimum, 6 sea.
)doc")
        .def_prop_ro("n_void", [](const VoidFillResult& r) { return r.native().fill.n_void; },
                     "Nodata cells in the input.")
        .def_prop_ro("n_filled_algorithmic", [](const VoidFillResult& r) { return r.native().fill.n_filled_algorithmic; },
                     "Cells filled by laplacian or iterative_weighted_average (code 1).")
        .def_prop_ro("n_filled_secondary", [](const VoidFillResult& r) { return r.native().fill.n_filled_secondary; },
                     "Cells filled from the secondary (codes 2 and 3).")
        .def_prop_ro("n_flat_minimum", [](const VoidFillResult& r) { return r.native().fill.n_flat_minimum; },
                     "Cells filled by flat_minimum (code 5).")
        .def_prop_ro("n_left", [](const VoidFillResult& r) { return r.native().fill.n_left; },
                     "Void cells left nodata (code 4).")
        .def_prop_ro("n_sea", [](const VoidFillResult& r) { return r.native().fill.n_sea; },
                     "Void cells classed as sea and left nodata (code 6).")
        .def_prop_ro("void_percent", [](const VoidFillResult& r) { return r.native().void_percent; },
                     "Voids as a percentage of all cells.")
        .def_prop_ro("filled_percent", [](const VoidFillResult& r) { return r.native().filled_percent; },
                     "Filled cells as a percentage of the voids.")
        .def_prop_ro("left_percent", [](const VoidFillResult& r) { return r.native().left_percent; },
                     "Cells left nodata as a percentage of the voids.")
        .def_prop_ro("sea_percent", [](const VoidFillResult& r) { return r.native().sea_percent; },
                     "Sea cells as a percentage of the voids.")
        .def_prop_ro("n_rim_rejected", [](const VoidFillResult& r) { return r.native().fill.n_rim_rejected; },
                     "delta_surface: rim cells whose delta was rejected as an outlier (solved for, not fixed).")
        .def_prop_ro("rim_delta_median", [](const VoidFillResult& r) { return r.native().fill.rim_delta_median; },
                     "delta_surface: median of the accepted rim deltas (primary - secondary, m).")
        .def_prop_ro("solver_iterations", [](const VoidFillResult& r) { return r.native().fill.solver_iterations; },
                     "Conjugate-gradient iterations of the main solve.")
        .def_prop_ro("summary", [](const VoidFillResult& r) { return r.native().message; },
                     "One-line summary, as the CLIs print.")
        .def_prop_ro("notes", [](const VoidFillResult& r) { return r.native().notes; },
                     "Information lines (the sea vector read, and the side used).")
        .def_prop_ro("provenance", [](const VoidFillResult& r) {
                nb::dict d;
                for (const auto& kv : r.native().provenance) d[kv.first.c_str()] = kv.second;
                return d;
            }, "The LSDTT_NODATA_FILL_* metadata items the CLIs write, as a dict.")
        .def("__repr__", [](const VoidFillResult& r) {
                return "VoidFillResult(" + r.native().message + ")";
            });

    m.def("fill_raster_voids", &fill_raster_voids, nb::arg("raster"),
        nb::arg("secondary") = nb::none(), nb::kw_only(),
        nb::arg("nodata_fill_method_choice") = "laplacian",
        nb::arg("nodata_fill_scope_choice") = "interior",
        nb::arg("nodata_fill_sea_tolerance_metres") = 0.5,
        nb::arg("nodata_fill_min_elevation") = -9999.0,
        nb::arg("sea_mask_fname") = "", nb::arg("sea_mask_layer") = "",
        nb::arg("sea_mask_side_choice") = "auto",
        nb::arg("sea_mask_max_distance_metres") = 500.0,
        nb::arg("resampling_method") = "cubic",
        nb::arg("nodata_fill_allow_datum_mismatch") = false,
        nb::arg("nodata_fill_max_iter") = 10000, nb::arg("n_threads") = 0, R"doc(
Fill the nodata voids of a DEM, optionally from a second DEM.

The fill stage of lsdtt-raster-preprocessing (``interior_nodata_method:
fill``), through the same C++ routine (``fill_raster_voids``) and with its
parameter names. The sea is never filled, and land below sea level is never
removed: see the "Filling holes in a DEM" page of the documentation.

Parameters
----------
raster : Raster
    The DEM to fill (the primary).
secondary : Raster, str or None, default=None
    A second DEM to fill from: a Raster (for example from :func:`fetch_dem`)
    or a raster file path. Any CRS and cell size: it is warped onto the
    primary's grid in memory with ``resampling_method``, and cells whose
    kernel touches its nodata or edge are not used, so give it a margin
    beyond the primary. Needed by ``delta_surface``, ``secondary_direct`` and
    scope ``all``. Both DEMs must be on the same vertical datum (this is not
    checked for in-memory rasters).
nodata_fill_method_choice : str, keyword-only, default="laplacian"
    ``laplacian`` (a smooth membrane from each void's rim),
    ``iterative_weighted_average``, ``delta_surface`` (the secondary's shape,
    offset by the primary - secondary difference measured on a 2-pixel ring
    round each void, with 3-MAD outliers in a moving 500 m window rejected,
    and interpolated across the void; after Grohman, Kroenung and Strebeck,
    2006), ``secondary_direct`` (the secondary pasted in), or
    ``flat_minimum`` (each void at its lowest rim elevation). With
    ``delta_surface`` and ``secondary_direct``, interior voids the secondary
    also misses are filled by ``laplacian``.
nodata_fill_scope_choice : {"interior", "all"}, keyword-only, default="interior"
    ``interior``: only voids not joined to the raster edge through nodata.
    ``all``: voids touching the edge too (a river leaving the DEM); needs
    ``delta_surface`` or ``secondary_direct`` and a secondary.
nodata_fill_sea_tolerance_metres : float, keyword-only, default=0.5
    The about-0 m sea rule, used when neither ``sea_mask_fname`` nor
    ``nodata_fill_min_elevation`` is given: a void cell joined to the edge
    where the secondary is nodata or within this of 0 m is sea.
nodata_fill_min_elevation : float, keyword-only, default=-9999.0
    When not -9999: a void cell joined to the edge where the secondary is
    nodata or below this elevation (m) is sea, in place of the about-0 m
    rule. Ignored (with a warning) when ``sea_mask_fname`` is given.
sea_mask_fname : str, keyword-only, default=""
    A coastline or sea (or land) polygon file, any OGR format and CRS: void
    cells on its sea side are sea and every other void is filled, whatever
    its elevation.
sea_mask_layer : str, keyword-only, default=""
    Layer of ``sea_mask_fname``; empty for the first.
sea_mask_side_choice : str, keyword-only, default="auto"
    ``auto``, ``sea_inside``, ``land_inside``, ``sea_left`` or ``sea_right``,
    as lsdtt-raster-preprocessing.
sea_mask_max_distance_metres : float, keyword-only, default=500.0
    Lines only: after a leak, the sea side within this distance (m).
resampling_method : str, keyword-only, default="cubic"
    GDAL resampling of the secondary onto the primary grid.
nodata_fill_allow_datum_mismatch : bool, keyword-only, default=False
    Fill even when a secondary file's LSDTT_VERTICAL_DATUM differs from the
    primary's.
nodata_fill_max_iter : int, keyword-only, default=10000
    Iteration cap of the solves (positive).
n_threads : int, keyword-only, default=0
    OpenMP threads; 0 uses all.

Returns
-------
VoidFillResult
    ``filled`` (the filled Raster), ``code`` (what was done per cell), the
    counts and percentages, and ``provenance``. Warnings (the datum
    assumption, a void with no secondary) are issued as ``UserWarning``.
    Inconsistent options raise ``ValueError``; a failed fill raises
    ``RuntimeError``.
)doc");

    m.def("add_uniform_noise", &add_uniform_noise, nb::arg("raster"), nb::arg("seed"), nb::arg("magnitude"), R"doc(
Add reproducible uniform noise to valid pixels.

Parameters
----------
raster : Raster
    Input raster.
seed : int
    Random seed; the same seed gives the same noise.
magnitude : float
    Noise is drawn uniformly from ``[-magnitude, magnitude]``, in the units
    of the raster (m for a DEM); non-negative.

Returns
-------
Raster
    New in-memory raster; nodata pixels are unchanged.
)doc");
    m.def("fill_interior_nodata", &fill_interior_nodata, nb::arg("raster"),
        nb::arg("method") = "laplacian", nb::arg("max_iter") = 10000,
        nb::arg("tolerance") = 1e-6f, nb::arg("n_threads") = 0, R"doc(
Fill nodata regions that are not connected to the raster edge.

Holes enclosed by valid pixels are filled by interpolation; nodata regions
that touch the raster edge are left as nodata.

Parameters
----------
raster : Raster
    Input raster.
method : {"laplacian", "iterative"}, default="laplacian"
    ``"laplacian"`` solves Laplace's equation across each hole (smooth
    surface through its rim); ``"iterative"`` repeatedly averages valid
    neighbours.
max_iter : int, default=10000
    Maximum number of iterations (positive).
tolerance : float, default=1e-6
    Convergence tolerance on the change per iteration, in raster units
    (positive).
n_threads : int, default=0
    OpenMP thread count; 0 uses the runtime default.

Returns
-------
Raster
    New in-memory raster.
)doc");
    m.def("clip_to_maximum_rectangle", &clip_to_maximum_rectangle, nb::arg("raster"), R"doc(
Crop to the largest all-valid axis-aligned rectangle.

Parameters
----------
raster : Raster
    Input raster, for example a reprojected DEM with nodata corners.

Returns
-------
Raster
    New, smaller raster with no nodata pixels and updated georeferencing.
)doc");
    m.def("set_nodata_rectangle", &set_nodata_rectangle, nb::arg("raster"),
        nb::arg("row_start"), nb::arg("row_stop"), nb::arg("col_start"), nb::arg("col_stop"), R"doc(
Set a half-open row/column rectangle to nodata.

Pixels with ``row_start <= row < row_stop`` and ``col_start <= col <
col_stop`` (as in NumPy slicing; row 0 is the northern edge) become nodata.

Parameters
----------
raster : Raster
    Input raster.
row_start, row_stop : int
    Row range; non-empty and within the raster.
col_start, col_stop : int
    Column range; non-empty and within the raster.

Returns
-------
Raster
    New in-memory raster.
)doc");
    m.def("mask_to_nodata", &mask_to_nodata, nb::arg("raster"),
        nb::arg("threshold"), nb::arg("below") = true, R"doc(
Set valid pixels below (or above) a threshold to nodata.

With ``below=True`` pixels with value ``<= threshold`` become nodata; with
``below=False`` pixels with value ``> threshold`` become nodata. A common
use is masking the sea in a Copernicus DEM, which stores sea as exactly
0 m: ``mask_to_nodata(dem, 0.0)``.

Parameters
----------
raster : Raster
    Input raster.
threshold : float
    Threshold in the units of the raster (m for a DEM).
below : bool, default=True
    True masks values ``<= threshold``; False masks values ``> threshold``.

Returns
-------
Raster
    New in-memory raster with the selected pixels set to nodata.
)doc");
    m.def("threshold_above", &threshold_above, nb::arg("raster"), nb::arg("threshold"), R"doc(
Return a binary mask that is True where valid values exceed threshold.

Pixels with value ``>= threshold`` are 1 and others 0 (the threshold
itself counts as above).

Parameters
----------
raster : Raster
    Input raster.
threshold : float
    Threshold in the units of the raster.

Returns
-------
Raster
    0/1 raster; nodata where the input is nodata or not finite.
)doc");
    m.def("threshold_below", &threshold_below, nb::arg("raster"), nb::arg("threshold"), R"doc(
Return a binary mask that is True where valid values are below threshold.

Pixels with value ``<= threshold`` are 1 and others 0 (the threshold
itself counts as below).

Parameters
----------
raster : Raster
    Input raster.
threshold : float
    Threshold in the units of the raster.

Returns
-------
Raster
    0/1 raster; nodata where the input is nodata or not finite.
)doc");
    m.def("invert_binary_mask", &invert_binary_mask, nb::arg("raster"), R"doc(
Invert a binary raster mask while preserving nodata.

Parameters
----------
raster : Raster
    0/1 raster; values > 0.5 count as 1.

Returns
-------
Raster
    0 where the input is > 0.5, 1 elsewhere; nodata stays nodata.
)doc");
    m.def("mask_by_binary", &mask_by_binary, nb::arg("values"), nb::arg("keep_mask"), R"doc(
Set values to nodata where keep_mask is false or nodata.

Parameters
----------
values : Raster
    Raster whose values are kept.
keep_mask : Raster
    0/1 raster on the same grid; values are kept where it is > 0.5, for
    example ``BasinCollection.mask(0)`` or ``threshold_above(...)``.

Returns
-------
Raster
    ``values`` where ``keep_mask`` > 0.5, nodata elsewhere.
)doc");
    m.def("add", &add, nb::arg("a"), nb::arg("b"), R"doc(
Add two grid-compatible rasters.

Parameters
----------
a, b : Raster
    Rasters on the same grid (shape, cell size and georeferencing).

Returns
-------
Raster
    ``a + b``; nodata where either input is nodata.
)doc");
    m.def("subtract", &subtract, nb::arg("a"), nb::arg("b"), R"doc(
Subtract two grid-compatible rasters.

Parameters
----------
a, b : Raster
    Rasters on the same grid.

Returns
-------
Raster
    ``a - b`` (for example a DEM of difference); nodata where either input
    is nodata.
)doc");
    m.def("multiply", &multiply, nb::arg("a"), nb::arg("b"), R"doc(
Multiply two grid-compatible rasters.

Parameters
----------
a, b : Raster
    Rasters on the same grid.

Returns
-------
Raster
    ``a * b``; nodata where either input is nodata.
)doc");
    m.def("absolute", &absolute, nb::arg("raster"), R"doc(
Absolute value of every valid pixel (for example abs(subtract(a, b)) for a DEM of absolute difference).

Parameters
----------
raster : Raster
    Input raster.

Returns
-------
Raster
)doc");
    m.def("divide", &divide, nb::arg("a"), nb::arg("b"), R"doc(
Divide two grid-compatible rasters (a / b); nodata where b is 0 or either input is nodata.

Parameters
----------
a, b : Raster
    Numerator and denominator rasters on the same grid.

Returns
-------
Raster
)doc");
    m.def("scale", &scale, nb::arg("raster"), nb::arg("factor"), R"doc(
Multiply valid raster values by a scalar factor.

Parameters
----------
raster : Raster
    Input raster.
factor : float
    Multiplier, for example 0.3048 to convert feet to metres.

Returns
-------
Raster
)doc");
    m.def("normalize_unit_interval", &normalize_unit_interval, nb::arg("raster"), R"doc(
Linearly rescale valid values to the closed interval [0, 1].

Parameters
----------
raster : Raster
    Input raster; its minimum maps to 0 and maximum to 1.

Returns
-------
Raster
)doc");
}
} // namespace lsdtt3_python
