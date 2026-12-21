# CLI reference: lsdtt-basin-surface-metrics

Extracts basins from a CSV of outlet points and measures multiscale surface
metrics (polynomial-fit slope, maximum curvature and others) along each basin
outline and inside each basin. For each smoothing length in `lambda_scales`
it can report how often curvature changes sign along the divide, log-binned
slope–area distributions, and the drainage area at which the median slope
peaks.

## Usage

```
lsdtt-basin-surface-metrics  <path> <parameter_file>
lsdtt-basin-surface-metrics  <parameter_file>        # path defaults to ./
lsdtt-basin-surface-metrics  -h                      # print help and exit
lsdtt-basin-surface-metrics  -v                      # print version and exit
lsdtt-basin-surface-metrics  -c                      # print citation and exit
```

## Parameter file format

```
# Lines beginning with # are comments.
key: value
```

Keys use `snake_case`. All keys and their defaults are listed under
[Parameters](#parameters) below.

---

## Pipeline

1. Load the DEM, fill pits (skipped with `raster_is_filled: true`) and build
   D8 routing.
2. Read the outlets from `basin_outlet_fname` (a CSV with `latitude` and
   `longitude` columns, WGS84, or a FlatGeobuf or GeoPackage point layer), snap them with `basin_outlet_snapping_method`
   (default `downstream`; also `expanding_square`, `largest_area` and `none`;
   see [From points to basins](../design_and_algorithms/points_to_basins.md))
   and extract each basin. Basins that touch the DEM edge or nodata are kept.
3. Trace each basin's outline.
4. If a slope–area output is requested, build D-infinity routing on the filled
   DEM for the drainage area.
5. For each smoothing length λ in `lambda_scales` (default `10,50,100` m), fit
   the polynomial surface to the unfilled DEM and compute the metrics in
   `polyfit_metrics` (default `slope,maximum_curvature`).
6. Write the requested outputs.

## Example

```
read_fname: my_dem.tif
basin_outlet_fname: outlets.csv
lambda_scales: 10,50,100
polyfit_metrics: slope,maximum_curvature
write_basin_slope_area_stats: true
write_outline_curvature_flips: true
write_outline_polygons_with_flipstats: true
```

## Outputs

Every output is off by default. `<outlet_flat>` is the flat index of a
basin's snapped outlet pixel, and `<metric>_lambda<λ>` is, for example,
`slope_lambda50`.

| File | Written when | Contents |
|---|---|---|
| `<write_fname>_basin_<outlet_flat>_outline.csv` | `write_basin_outlines_csv` | One file per basin: distance along the outline, elevation and each metric at each λ |
| `<write_fname>_outline_curvature_flips.csv` | `write_outline_curvature_flips` (needs `maximum_curvature`) | Per basin and λ, how often and how far apart maximum curvature changes sign along the outline |
| `<write_fname>_basin_<outlet_flat>_slope_area_histogram.csv` | `write_basin_slope_area_csv` | One file per basin: slope percentiles (p05, p25, p50, p75, p95) in bins of log10 area, `slope_area_log_bin_width` wide |
| `<write_fname>_slope_area_stats.csv` | `write_basin_slope_area_stats` (needs `slope`) | Per basin and λ, the drainage area (m²) at which the median slope is greatest |
| `<write_fname>_basin_polygons.fgb` (or `.gpkg`) | `write_outline_polygons_with_flipstats` | Basin polygons with the curvature-flip and slope–area statistics for each λ as attributes. Turning this on also computes those statistics. |
| `<write_fname>_<metric>_lambda<λ>.tif` | `write_polyfit_rasters` | Each metric raster at each λ |
| `<write_fname>_dinf_area.tif`, `<write_fname>_dinf_log10area.tif` | `write_dinf_area_raster`, `write_dinf_area_log10_raster` | D-infinity drainage area (m²) and its log10 |

<!-- BEGIN GENERATED CLI PARAMETERS -->
## Parameters

This section is generated from the executable's `-h json` registry. Do not edit it manually.

**Status: stable.**

### File I/O

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `read_path` | `string` | `./` | `io` | - | Directory from which input files are read. | Defaults to the directory holding the parameter file. |
| `read_fname` | `string` | - | `io` | - | Input filename, with or without extension (e.g. my_dem.tif). | Read from read_path. lsdtt3 uses GDAL, so any GDAL-readable raster format works. If empty, defaults to the parameter filename stem. |
| `write_path` | `string` | - | `io` | - | Directory to which output files are written. | Defaults to read_path when not set. |
| `write_fname` | `string` | - | `io` | - | Output filename prefix (no path, no extension). | All outputs are named &lt;write_fname&gt;_&lt;descriptor&gt;.&lt;ext&gt;. Defaults to the stem of read_fname when not set. |

### Threading &amp; I/O

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `n_threads` | `int` | `0` | `io` | - | Number of OpenMP threads. | 0 = use all hardware threads. 1 = serial (default). |
| `write_output_format` | `string` | `cog` | `io` | - | Output raster format. | cog: Cloud Optimised GeoTIFF (default). gtiff: plain compressed. same_as_input: match input format. |

### Pit filling

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `raster_is_filled` | `bool` | `false` | `switch` | - | Assert that the input raster has ALREADY been pit-filled. | ASKS: has the input already been filled? Filling is REQUIRED for this analysis, so this switch does not choose whether to fill -- it only lets the tool skip filling a surface that is filled already. Setting it true for a DEM that still contains pits gives BAD routing, not different routing. Do not confuse this with fill_before_routing, which asks whether to fill at all. |
| `fill_flat_resolution_choice` | `string` | `inline_gradient` | `param` | - | How flats are made drainable: inline_gradient, barnes2014b_gradient or barnes2014b_float_step. | inline_gradient (default, unchanged): the Priority-Flood fill imposes fill_min_slope during the flood. The barnes2014b options make flow converge across flats (Barnes et al. 2014, doi:10.1016/j.cageo.2013.01.009). barnes2014b_gradient uses fill_min_slope (m/m, must be &gt; 0) as the minimum gradient; flats are raised about 3-4x more, capped below their rims, and capped flats are reported. barnes2014b_float_step is equivalent to RichDEM ResolveFlats on float32 in its first pass: it ignores fill_min_slope and its slopes depend on elevation (of order ULP(z) / cell size). With either barnes2014b option the result is always routable: cells the first pass leaves without a lower neighbour are refilled and resolved again (up to 4 rounds), and any still left are raised by a final priority-flood pass by one float32 step each; the report gives the rounds and the cells changed after the first pass. |

### Basin outlets

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `basin_outlet_fname` | `string` | `NULL` | `param` | - | File of requested basin outlet points (CSV, FlatGeobuf or GeoPackage). | Format is auto-detected from the file extension: *.csv is read as a text file with latitude and longitude columns (WGS84 / EPSG:4326 decimal degrees); *.fgb or *.gpkg is read as a point vector layer in its own CRS, which is then transformed to the raster CRS. For CSV inputs the file must contain columns named exactly 'latitude' and 'longitude'. For vector inputs all features must be point geometry. |
| `basin_outlet_snapping_method` | `string` | `downstream` | `param` | - | How outlet points are snapped onto the channel network. | Allowed values: none, expanding_square, downstream, largest_area. none: use the mapped raster pixel directly. expanding_square: search outward ring-by-ring until a pixel reaching basin_outlet_contributing_pixels_threshold is found. downstream: follow the D8 receiver chain until a qualifying pixel is found. largest_area: take the pixel with the most contributing pixels in the square of half-width basin_outlet_snap_max_search_radius_pixels, if it reaches basin_outlet_contributing_pixels_threshold (a large radius can jump onto a bigger neighbouring river). Choosing a method, and complete basins: https://lsdtopotools.github.io/lsdtt3/design_and_algorithms/points_to_basins.html |
| `basin_outlet_contributing_pixels_threshold` | `int` | `1000` | `param` | - | Contributing-pixel threshold a pixel must reach (&gt;=) to accept an outlet. | This is the total number of upslope contributing pixels from the flow-routing object, not the number of direct donors to a pixel. Used only when basin_outlet_snapping_method is not none. It is a separate quantity from threshold_contributing_pixels, which sets where the channel network begins. |
| `basin_outlet_snap_min_search_radius_pixels` | `int` | `0` | `param` | - | Minimum expanding-square snapping search radius in pixels. | Used only when basin_outlet_snapping_method is expanding_square. 0 means the mapped input pixel is tested first. |
| `basin_outlet_snap_max_search_radius_pixels` | `int` | `25` | `param` | - | Maximum expanding-square snapping search radius in pixels. | Used only when basin_outlet_snapping_method is expanding_square or largest_area. For expanding_square the search stops at the first radius containing one or more qualifying pixels; for largest_area it is the half-width of the square searched. |
| `write_basin_outlet_snap_csv` | `bool` | `false` | `param` | `basin_outlet_fname` | Write a per-point report of the basin outlet snapping (&lt;write_fname&gt;_basin_outlet_snap.csv). | One row per point read from basin_outlet_fname, in file order: the point as read, whether it mapped onto the grid, the snapping method and its result (snapped row/col/x/y, distance moved, search radius or downstream steps, contributing pixels). outcome is snapped, not_on_grid, snap_failed or not_snapped (method none, mapped pixel used as it is). It reports snapping only; a snapped outlet the analysis later leaves out (for example one that is off the channel network) is reported in the log. |

### Input &amp; Routing

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `boundary_conditions` | `string` | `oooo` | `param` | - | Boundary conditions for flow routing. | Four characters (north, east, south, west). o = open, n = no-flux, p = periodic, b = forced baselevel outlet. |
| `fill_min_slope` | `float` | `0.0001` | `param` | - | Minimum slope (m/m) imposed by pit filling or flat resolution. | inline_gradient (default): imposed during the Priority-Flood fill, so used only when raster_is_filled is false. barnes2014b_gradient: the minimum gradient across flats, also on a raster_is_filled input. barnes2014b_float_step: ignored. |

### Channel network

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `threshold_contributing_pixels` | `int` | `1000` | `param` | - | Contributing-pixel threshold defining a channel head. | The total number of upslope contributing pixels from the flow-routing object, not the number of direct donors to a pixel. Reduce this value to extract a denser network. This is a PIXEL COUNT and therefore depends on the grid resolution: the equivalent drainage area is threshold_contributing_pixels x cell area. Where a genuine area is wanted instead, the convention is &lt;what&gt;_area_threshold_m2. |

### Smoothing Scales &amp; Polyfit

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `lambda_scales` | `string` | `10,50,100` | `param` | `write_polyfit_rasters` | List of lambda scales (metres) separating multi-scale sweeps. | These characteristic lengthscales dictate the moving window for the polynomial fit and represent roughness at varying scopes. |
| `polyfit_metrics` | `string` | `slope,maximum_curvature` | `param` | `write_polyfit_rasters` | List of derived polyfit metrics to extract. | Supported metrics: slope, slope_degrees, aspect_radians, maximum_curvature, minimum_curvature, mean_curvature, laplacian, plan_curvature, profile_curvature, etc. |
| `polyfit_method` | `string` | `direct` | `param` | `write_polyfit_rasters` | Algorithm for surface fitting. | direct: rolling-moment O(n) fit. wavelet: FFT Gaussian fit. |
| `write_polyfit_rasters` | `bool` | `false` | `switch` | - | Output all generated polyfit representations directly to disk. | - |

### Outline Outputs

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `write_basin_outlines_csv` | `bool` | `false` | `switch` | - | Write 1D outline geometries and sampled surface metrics to CSVs. | Outputs one file per basin tracking exact values atop the divide. |
| `write_outline_curvature_flips` | `bool` | `false` | `switch` | - | Count spatial sign flips of maximum_curvature. | Requires 'maximum_curvature' polyfit metric. Outputs _outline_curvature_flips.csv charting frequency and spacing. |

### Slope-Area Outputs

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `write_dinf_area_raster` | `bool` | `false` | `switch` | - | Dump spatial D-Infinity flow accumulation (in m2) as a GeoTIFF. | - |
| `write_dinf_area_log10_raster` | `bool` | `false` | `switch` | - | Dump spatial log10(D-Inf Area) to disk as a GeoTIFF. | - |
| `write_basin_slope_area_csv` | `bool` | `false` | `switch` | - | Export log-binned slope-area distributions per basin. | Writes percentiles of multi-scalar slope across log area bins. |
| `write_basin_slope_area_stats` | `bool` | `false` | `switch` | - | Export global summary locating the Area of maximum median slope. | Requires 'slope' polyfit metric. Bins using user specified width. |
| `slope_area_log_bin_width` | `float` | `0.1` | `param` | - | Resolution of log10(Area) binning. | Default 0.1 creates logarithmic intervals equal to 1/10th decade. |

### Vector Polygon Outputs

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `write_outline_polygons_with_flipstats` | `bool` | `false` | `switch` | - | Write FGB/GPKG polygons populated with summary statistics. | If enabled, forces computation of slope_area_stats and curvature_flips, appending results per lambda as attributes. |
| `write_vector_format` | `string` | `flatgeobuf` | `param` | `write_outline_polygons_with_flipstats` | Vector output format for basin polygons. | Valid formats: flatgeobuf (or fgb) and gpkg. |

### Interior nodata

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `interior_nodata_method` | `string` | `sink` | `param` | - | How nodata pixels inside the DEM are treated: sink or fill. | Interior nodata are nodata pixels not connected to the raster edge through other nodata (isolated voids, moulins, masked lakes). sink (the default, unchanged behaviour): they are outlets, so flow that reaches them ends there, as at the DEM edge; use this for real internal drainage (e.g. moulins on an ice sheet). fill: they are interpolated with nodata_fill_method_choice before any filling or routing, so flow passes across them; use this for data voids. Nodata connected to the edge (e.g. sea removed by min_elevation) is never filled and always acts as an open boundary. |
| `nodata_fill_method_choice` | `string` | `laplacian` | `param` | `interior_nodata_method=fill` | Method for filling interior nodata pixels. | laplacian: smooth Dirichlet interpolation (recommended). iterative_weighted_average: fast, well-suited to thin voids. Used when interior_nodata_method is fill. |
| `nodata_fill_max_iter` | `int` | `10000` | `param` | `interior_nodata_method=fill` | Maximum iterations for iterative nodata fill methods. | Used when interior_nodata_method is fill. |

### Orientations

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `bearings_relative_to_true_north` | `bool` | `false` | `param` | - | Write bearings, aspects and orientations clockwise from true north. | Off (default): they are clockwise from grid north (grid up), so in an oblique frame with the feature along +x, 90 degrees means along the feature. On: each value is converted with the grid convergence at its own location (each cell of a raster, each row of a table), which also removes the up to about 3 degree difference between UTM grid north and true north. Angles between two directions (junction angles, deflections, contrasts) are unchanged, and hillshade illumination always stays relative to grid up. Needs a raster with a CRS. |

<!-- END GENERATED CLI PARAMETERS -->
