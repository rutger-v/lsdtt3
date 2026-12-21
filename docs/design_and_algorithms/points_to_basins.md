# From points to basins

Many analyses start from a list of points: gauges, cosmogenic samples, or the
outlets of the basins you want to study. lsdtt3 turns each point into a basin
in three steps:

1. **Map** the point onto the DEM grid.
2. **Snap** it to a channel pixel, because a surveyed point rarely falls
   exactly on the DEM's channel.
3. **Delineate** the basin: every pixel whose D8 flow path passes through the
   snapped pixel (the outlet).

Snapping uses the same code in every tool, so the same point, method,
threshold and radius give the same outlet everywhere, including from Python.
This page explains the snapping methods, the check that a basin is complete,
and how to find out what happened to each point.

To attach channel properties to points without building basins, see
[Field points on the channel network](channel_points.md).

---

## Two families of parameters

| | `basin_outlet_*` | `sample_basin_*` |
|---|---|---|
| Use | choose the basins to analyse | get one result per sample |
| Point file | `basin_outlet_fname` | `sample_points_fname`, or `erosion_rate_fname` in `lsdtt-chi-analysis` |
| Default method | `downstream` (`none` in `lsdtt-basin-stats`) | `reported_area` |
| Search radius | `basin_outlet_snap_max_search_radius_pixels`, 25 pixels | `sample_basin_snap_max_search_radius_metres`, 300 m |
| Channel threshold | `basin_outlet_contributing_pixels_threshold`, 1000 | `threshold_contributing_pixels`, the tool's own channel threshold |

A radius in metres is divided by the cell size and rounded up to whole
pixels.

Tools that use `basin_outlet_*`:
[`lsdtt-basin-extraction`](../cli_reference/cli_reference_lsdtt_basin_extraction.md),
[`lsdtt-basin-stats`](../cli_reference/cli_reference_lsdtt_basin_stats.md),
[`lsdtt-basin-surface-metrics`](../cli_reference/cli_reference_lsdtt_basin_surface_metrics.md),
[`lsdtt-channel-network-analysis`](../cli_reference/cli_reference_lsdtt_channel_network_analysis.md),
[`lsdtt-chi-analysis`](../cli_reference/cli_reference_lsdtt_chi_analysis.md),
[`lsdtt-distributed-hydrology`](../cli_reference/cli_reference_lsdtt_distributed_hydrology.md),
[`lsdtt-divide-migration`](../cli_reference/cli_reference_lsdtt_divide_migration.md),
[`lsdtt-hillslope-channel-tagging`](../cli_reference/cli_reference_lsdtt_hillslope_channel_tagging.md)
and [`lsdtt-ridgeline-analysis`](../cli_reference/cli_reference_lsdtt_ridgeline_analysis.md).

Tools that use `sample_basin_*`:
[`lsdtt-chi-analysis`](../cli_reference/cli_reference_lsdtt_chi_analysis.md),
[`lsdtt-cosmo-tool`](../cli_reference/cli_reference_lsdtt_cosmo_tool.md),
[`lsdtt-cosmo-prediction`](../cli_reference/cli_reference_lsdtt_cosmo_prediction.md),
[`lsdtt-cosmo-landslides`](../cli_reference/cli_reference_lsdtt_cosmo_landslides.md)
and [`lsdtt-cosmo-storage`](../cli_reference/cli_reference_lsdtt_cosmo_storage.md).

## The snapping methods

A *channel pixel* is one with at least the threshold number of contributing
pixels. The threshold is a count, so the drainage area it stands for changes
with the cell size: 1000 pixels is 0.9 km² at 30 m and 0.001 km² at 1 m.

| Method | Where the point goes |
|---|---|
| `expanding_square` | The nearest channel pixel. The search starts at the point's own pixel and moves outward one square ring at a time, stopping at the first ring that holds a channel pixel. Within that ring it takes the closest; equal distances go to the larger drainage area. |
| `downstream` | The first channel pixel on the D8 flow path from the point. There is no distance limit. |
| `largest_area` | The pixel with the most contributing pixels in the search square, if it reaches the threshold. This is the "snap pour point" rule of many GIS packages. |
| `reported_area` | The nearest channel pixel in the search square whose drainage area matches the area reported for the sample. If none matches, the one closest in area. `sample_basin_*` only. |
| `none` | The point's own pixel, whatever its drainage area. |

The search area is a square: a radius of 25 pixels covers 51 × 51 pixels.

A point already on a channel pixel stays there with `expanding_square`,
`downstream` and `none`. `largest_area` moves it to the largest river within
the radius, which is usually the same river further downstream.

**Keep the two thresholds consistent.** With `basin_outlet_*`, the outlet
threshold is separate from `threshold_contributing_pixels`, which sets where
the channel network begins. Several tools, including `lsdtt-basin-extraction`,
`lsdtt-basin-surface-metrics` and `lsdtt-distributed-hydrology`, need the
outlet to be on that network. If
`basin_outlet_contributing_pixels_threshold` is the smaller of the two, a
point can snap to a pixel that is not on the network. The outlet is then
skipped with a warning, or, in `lsdtt-distributed-hydrology`, the run stops.

### Choosing a method

- **You know the drainage area** (most gauges, many published samples): use
  `reported_area`. It is the only method that can tell a small tributary from
  the trunk river beside it.
- **The point was measured at the channel**, with no reported area: use
  `expanding_square`. Keep the radius close to the position error of the
  points, and check the result near confluences.
- **The point is on a hillslope above the channel you want:** use
  `downstream`. A point on the wrong side of a small divide follows the flow
  into the wrong channel.
- **You want the main river near the point:** use `largest_area` with a small
  radius. A large one can jump to a bigger neighbouring river.
- **The points are already DEM channel pixels**, for example outlets written
  by another lsdtt3 tool on the same DEM: use `none`.

`reported_area` needs an area to match. The cosmogenic tools read no reported
area, so for them it does the same as `expanding_square`.

## Matching a reported drainage area

`lsdtt-chi-analysis` reads a reported area for each sample, in km², from the
column named by `sample_points_reported_area_column` (or
`erosion_rate_reported_area_column`). It uses it twice:

1. **To snap**, as above. An area matches when the ratio of DEM area to
   reported area is between 1/*t* and *t*, where *t* is
   `sample_basin_area_mismatch_tolerance` (1.25).
2. **To check the basin.** The `area_check` column says `ok`, `mismatch` or
   `no_reported_area`. A mismatch excludes the sample
   (`sample_basin_area_mismatch_action: exclude`, the default) or only flags
   it (`flag`).

Published coordinates are sometimes rounded. 0.01° of latitude is about
1.1 km, which is more than the default radius. With
`sample_basin_coarse_coordinate_decimals: 2`, samples whose latitude or
longitude is written with two decimal places or fewer are searched for within
`sample_basin_coarse_coordinate_snap_max_search_radius_metres` (2000 m)
instead. This reads the decimals in a CSV; it has no effect on other file
types.

## Complete and incomplete basins

A basin is *incomplete* if any of its pixels touches an open edge of the DEM
or a nodata pixel. Some of its drainage area may then lie outside the data.
Its area is too small, and basin averages, chi values and erosion rates
computed from it are wrong by an unknown amount.

An outlet on the edge of the DEM always gives an incomplete basin, because the
outlet itself touches the edge.

What happens to an incomplete basin depends on the tool:

| Tool | Incomplete basins |
|---|---|
| `lsdtt-chi-analysis` | always left out |
| `lsdtt-hillslope-channel-tagging` (chi and k_sn tags) | always left out if they touch the edge of the grid; **kept** if they touch only nodata |
| `lsdtt-cosmo-tool`, `-prediction`, `-landslides`, `-storage` (samples) | left out, unless `sample_basin_keep_incomplete: true` |
| `lsdtt-basin-stats` | left out, unless `reject_nodata_edge_basins: false` |
| `lsdtt-channel-network-analysis` | left out, unless `only_complete_basins: false` |
| `lsdtt-basin-extraction`, `lsdtt-ridgeline-analysis` | **kept**, unless `filter_incomplete_basins: true` |
| `lsdtt-divide-migration` | **kept**, unless `outlet_control_mode: complete_only` |
| `lsdtt-basin-surface-metrics`, `lsdtt-distributed-hydrology` | **kept**; there is no check |

The remedy is a larger DEM that holds the whole basin. If the basin touches a
hole inside the DEM, fill it (`interior_nodata_method: fill`, or see
[Filling holes in a DEM](void_filling.md)).

Set `sample_basin_keep_incomplete: true` only when the DEM is the whole
landscape, as with a synthetic surface that drains to its own edge.

The outlet given to `lsdtt-cosmo-prediction` for a step change
(`step_change_basin_outlet_fname`) is not checked.

## What happened to each point

Check the snapping before you use the results. Where each tool reports it:

| Tool | Where |
|---|---|
| `lsdtt-chi-analysis`, `sample_points_fname` | `<write_fname>_sample_basins.csv`, one row per sample |
| `lsdtt-chi-analysis`, `erosion_rate_fname` | `<write_fname>_erodibility_calibration_samples_mn_*.csv`, one row per sample |
| `lsdtt-cosmo-landslides` | `<write_fname>_LS_SAMPLE_EFFECT.csv`, one row per sample |
| `lsdtt-cosmo-tool`, `lsdtt-cosmo-prediction`, `lsdtt-cosmo-storage` | a warning for each sample left out, which has no row in the output |
| `lsdtt-basin-extraction`, `lsdtt-basin-surface-metrics`, `lsdtt-channel-network-analysis`, `lsdtt-distributed-hydrology`, `lsdtt-divide-migration`, `lsdtt-ridgeline-analysis` | `<write_fname>_basin_outlet_snap.csv`, with `write_basin_outlet_snap_csv: true` |

### Sample status

The tables with one row per sample use these values. A sample gets the first
one that applies:

| Status | Meaning |
|---|---|
| `outside_dem` | The point is not on the DEM grid. Check the coordinates and their order. |
| `too_small_for_dem` | The reported area is smaller than the channel threshold, so no channel pixel can match. Lower the threshold or use a finer DEM. `sample_points_fname` only. |
| `snap_failed` | No channel pixel was found. |
| `incomplete_basin` | The basin touches the DEM edge or nodata. |
| `area_mismatch` | The DEM area does not match the reported area. |
| `duplicate_of:<name>` | The sample has the same outlet as an earlier one, and shares its result. `lsdtt-cosmo-landslides` only; `lsdtt-chi-analysis` uses the `duplicate_outlet_of` column. |
| `nested_excluded` | Left out by `sample_basin_nesting_policy`. |
| `ok` | Used. |

`status_detail` gives the reason in words. The erodibility calibration has
further values of its own, listed in the
[`lsdtt-chi-analysis` reference](../cli_reference/cli_reference_lsdtt_chi_analysis.md).

In `lsdtt-cosmo-landslides` the column is called `snap_status`. Older versions
wrote `failed_no_channel` and `snapped_<n>_pixels` there; `status_detail`
names the old value.

### The outlet snapping report

`<write_fname>_basin_outlet_snap.csv` has one row per point in the file, in
order. `outcome` is `snapped`, `not_on_grid`, `snap_failed`, or `not_snapped`
(method `none`, where the tool uses the pixel as it is). The other columns
give the point as read, the snapped row, column and coordinates, the distance
moved (`snap_distance_m`), and the contributing pixels before and after.

The report covers snapping only. A basin left out later, for example because
it is incomplete, is reported in the log.

## Nested samples

When one sample's outlet is upstream of another's, its basin lies inside the
other: the two are *nested* and their results are not independent.
`lsdtt-chi-analysis` records this in `nested_in`, `n_samples_inside` and
`nesting_group`, and `<write_fname>_sample_basins_nesting.csv` gives the next
sample downstream of each one. `sample_basin_nesting_policy` chooses what is
used:

- `keep` (default): every sample;
- `outermost`: only samples that are inside no other;
- `innermost`: only samples that contain no other.

## Examples

### Outlets for basin extraction

```text
read_path: /data/my_site/
read_fname: my_site_dem.tif
write_path: /data/my_site/results/
write_fname: my_site

select_basins_from_outlets: true
threshold_contributing_pixels: 1000
basin_outlet_fname: outlets.csv
basin_outlet_snapping_method: expanding_square
basin_outlet_contributing_pixels_threshold: 1000
basin_outlet_snap_max_search_radius_pixels: 10
filter_incomplete_basins: true

write_basin_outlet_snap_csv: true
write_basin_outlines: true
```

```bash
lsdtt-basin-extraction outlets.param
```

`outlets.csv` needs `latitude` and `longitude` columns, in WGS84 degrees. A
FlatGeobuf or GeoPackage point layer also works, in any coordinate system.
(`lsdtt-basin-stats` reads a CSV only.)

### A table of gauges

```text
read_path: /data/my_site/
read_fname: my_site_dem.tif
write_path: /data/my_site/results/
write_fname: my_site

threshold_contributing_pixels: 1000

sample_points_fname: gauges.csv
sample_points_id_columns: gauge_id
sample_points_reported_area_column: area_km2
sample_basin_snap_max_search_radius_metres: 500
```

```bash
lsdtt-chi-analysis gauges.param
```

With `gauges.csv`:

```text
gauge_id,latitude,longitude,area_km2
0101,45.10342,7.21877,152
0102,45.08915,7.30561,38.4
```

The run writes the sample table, the nesting table, the basins as polygons
and the channel steepness of each basin (one table per m/n). Identifiers are copied as text, so `0101`
keeps its leading zero.

## Parameters that have been replaced

Old parameter files still run, and print a warning:

| Old | New |
|---|---|
| `sample_snap_max_search_radius_pixels` (cosmogenic tools) | `sample_basin_snap_max_search_radius_metres` |
| `erosion_rate_snapping_method` | `sample_basin_snapping_method` |
| `erosion_rate_snap_max_distance_metres` | `sample_basin_snap_max_search_radius_metres` |
| `erosion_rate_area_mismatch_tolerance` | `sample_basin_area_mismatch_tolerance` |
| `erosion_rate_area_mismatch_action` | `sample_basin_area_mismatch_action` |
| `erosion_rate_nested_basins` | `sample_basin_nesting_policy` |
| `erosion_rate_min_reach_pixels` | `sample_basin_min_reach_pixels` |

Two changes can alter the results of the cosmogenic tools for an old
parameter file:

- **The search starts at the sample's own pixel.** `lsdtt-cosmo-tool`,
  `lsdtt-cosmo-prediction` and `lsdtt-cosmo-storage` used to start one pixel
  away, so a sample already on a channel pixel was moved to a neighbour.
- **Incomplete basins are left out.** They used to be inverted like any other.

## From Python

- `FlowInfo.snap_points` snaps points with the `downstream`,
  `expanding_square` and `largest_area` methods. See
  [Flow and networks](../python/flow_networks.md).
- `crn_invert_basin_erosion` snaps samples as `lsdtt-cosmo-tool` does, with
  the same defaults. It returns the status in `crn_status` and the reason in
  `crn_status_detail`. See [Cosmogenic erosion tools](../python/cosmogenic.md).
