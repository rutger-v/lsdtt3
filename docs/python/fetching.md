# Fetch a DEM

`fetch_dem` retrieves, mosaics, projects, and returns a `Raster`; it does not
write an output file unless your script asks it to.

```python
import lsdtt3

dem = lsdtt3.fetch_dem(
    west=25.35,
    south=47.00,
    east=25.65,
    north=47.20,
    grid_spacing=30.0,
    cache_dir="dem_cache",
)

dem.write("carpathians_dem.tif")
```

Bounds are WGS84 longitude/latitude. The default `source`, `"cop30_aws"`, is
the Copernicus GLO-30 DEM on AWS, which needs no account or API key. The
returned DEM is reprojected to `target_epsg`; the default, `0`, means the UTM
zone at the centre of the box (`lsdtt3.utm_epsg_for_point(lon, lat)` gives the
code), so the pixels are square and in metres. The Copernicus DEM stores the
sea as 0 m rather than nodata: `lsdtt3.mask_to_nodata(dem, 0.0)` removes it. Use `bounds_from_vector` for a vector
study area, or `fetch_dem_for_outlets` when the task starts from outlet points
and needs complete upstream basins.

## High-resolution national and polar DEMs

`fetch_dem` reaches the same keyless national and polar sources as
`lsdtt-fetch-raster`, with the same parameter names. `lsdtt3.dem_sources()`
lists them, with each one's resolutions, surface models (DSM or DTM),
vertical datum, coverage and the attribution to cite.

```python
dem = lsdtt3.fetch_dem(
    west=-105.65, south=40.00, east=-105.55, north=40.06,
    source="us_3dep",
)
```

When `grid_spacing` is not given, a national or polar source is returned on
its native resolution (10 m for `us_3dep`), and the global sources on 30 m.
The other source options:

- `source_resolution_metres` picks one of a source's native resolutions,
  for example `2` for `arctic_arcticdem`.
- `surface_model_choice` picks `"dtm"` or `"dsm"` where a source offers
  both, for example `nl_ahn`.
- `source_collection_choice` picks one Scottish lidar phase for
  `gb_sct_lidar`. The default, `"latest"`, uses the newest phase with tiles
  in the area. Phases are never mixed.
- `max_output_pixels`, `max_download_megabytes` and `max_tiles` limit the size
  of a request, and `request_delay_milliseconds` paces the requests to tile
  services. The size limits are checked before any download;
  `max_download_megabytes` also stops a transfer that runs past it, where
  lsdtt3 does the HTTP itself.

Coverage gaps, overviews read at a coarse `grid_spacing`, and other notes
from the fetch come back as Python `UserWarning`s. Asking for an area
outside a source's coverage, or over a size limit, raises `RuntimeError`.
`nz_lidar` needs a GDAL built with LERC; it warns, and fails on a GDAL
without it. The same data are available from OpenTopography with an API
key. `fetch_dem_for_outlets` accepts only the global sources, as
`lsdtt-fetch-raster` does in outlets mode.

## Filling holes

Some DEMs have holes: Google's GEM-15 (`source="gem15"`, 15 m, a terrain model
by default) has none over water bodies, salt pans, snow and ice and some dense
forest. `fetch_dem` fills them in the same call, from a second DEM fetched over
the same area, as `lsdtt-fetch-raster` does:

```python
dem = lsdtt3.fetch_dem(
    west=-0.12, south=47.24, east=-0.02, north=47.30,
    source="gem15",
    run_fetched_nodata_fill=True,       # from cop30_aws, by delta_surface
    # on a coast: sea_mask_fname="coastline.gpkg",
)
```

`delta_surface` keeps the second DEM's shape (a river's gradient), shifted to
meet your DEM at each hole's edge. The sea is never filled, and no valid cell
is removed for its elevation, so land below sea level is kept. A
`UserWarning` says when the sea was found by the about-0 m rule; give a
coastline as `sea_mask_fname` to decide it yourself.

To fill a DEM you already have, or to see what was done to each cell, use
`fill_raster_voids`, the fill stage of `lsdtt-raster-preprocessing`. The second
DEM can be a `Raster` or a file:

```python
glo30 = lsdtt3.fetch_dem(-0.13, 47.23, -0.01, 47.31, source="cop30_aws")
result = lsdtt3.fill_raster_voids(
    dem, glo30,
    nodata_fill_method_choice="delta_surface",
    nodata_fill_scope_choice="all",
)
filled = result.filled
codes = result.code        # 0 valid, 2 filled from the second DEM, 6 sea, ...
print(result.summary, result.sea_percent)
```

Give the second DEM a margin beyond your DEM: its cells near its own edge are
not used. The methods, the sea rules and measurements on real DEMs are in
[Filling holes in a DEM](../design_and_algorithms/void_filling.md).

## When a download link stops working

When a fetch fails, the link is checked as in the CLIs. If it fails while other
hosts answer, `RuntimeError` says "the download link for this data product
does not appear to be working, please check with the provider" and names what
you were trying to download. `run_source_link_check` checks every link a tool
uses without downloading anything:

```python
import pandas as pd
pd.DataFrame(lsdtt3.run_source_link_check("fetch_raster"))
lsdtt3.run_source_link_check("fetch_lithology")   # also fetch_erosion_rates, fetch_river_lines
```

The [lsdtt-fetch-raster reference](../cli_reference/cli_reference_lsdtt_fetch_raster.md)
describes each source: DSM or DTM, vertical datums (ArcticDEM and REMA
heights are ellipsoidal), and the attribution each provider asks for.

See [Fetching and vector API](../python_api/fetch.md) for the return objects
and outlet-fetch options.
