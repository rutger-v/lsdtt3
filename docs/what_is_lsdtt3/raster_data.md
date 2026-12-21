# Raster Data

Rasters are the main data format in `lsdtt3`. A raster combines a regular grid of
values with its dimensions, cell size, origin, coordinate reference system
(CRS), data type, and nodata value. I'm not sure why we are telling you this because it is very difficult to imagine you looking for this software if you don't know what a raster is. But better safe than sorry, we guess. 

## Input Formats

lsdtt3 reads raster formats supported by [GDAL](https://gdal.org/en/stable/). GeoTIFF is the usual input
format, including Cloud Optimized GeoTIFF (COG). Input filenames are supplied
with the parameters `read_path` and `read_fname`; individual tools document any additional
raster inputs they require.

In practice "supported by GDAL" is a big claim, so these are the raster formats
we actually have made sure that `lsdtt3` can open. If you have a raster format that is different from the ones below, 
you have found your way onto some weird corner of the ancient internet, I do hope you found Bruce Gitting's old website while you were at it. Anyway, to test formats, use
`unit_gdal_format_support`: it writes a small raster in each format and
checks that lsdtt3 reads the geometry, the CRS and the pixel values back:

| Format | Extension | Notes |
|---|---|---|
| GeoTIFF | `.tif` | what you should be using |
| Cloud Optimized GeoTIFF | `.tif` | also what you should be using |
| VRT | `.vrt` | GDAL virtual raster; handy for mosaics |
| ERDAS Imagine | `.img` | including the 1/9 arc-second USGS 3DEP DEM, which is still distributed this way |
| ENVI | `.bil` / `.bsq` / `.bip` | the old LSDTopoTools workhorse |
| ESRI `.hdr`-labelled | `.bil` | the other old workhorse |
| ESRI ASCII grid | `.asc` | slow and enormous, but everyone has one |
| SRTM / NASADEM tiles | `.hgt` | raw `.hgt` as distributed |
| netCDF | `.nc` | |
| HDF5 | `.h5` | |
| Zarr | `.zarr` | cloud-native chunked arrays |
| PDS4 | `.xml` | planetary: MOLA, HiRISE, CTX |
| ISIS3 | `.cub` | planetary: USGS ISIS cubes |
| PNG | `.png` | readable, but see the output section — it is not for analysis |

Yes, planetary formats. If you want to do geomorphology on Mars, the file reading
side will not stop you. I have bad news, you probably can't get a Nature paper by saying there was water on Mars anymore, that golden age (the Nature paper one, not the age of Martian water) only lasted 10 years. 

Some things we deliberately do **not** read: JPEG 2000 (that way lies
multispectral analysis, which is not what this software is for), KML (convert it
first), and the various legacy elevation formats that nobody distributes any
more. If your data is in something exotic, `gdal_translate` it to GeoTIFF and
get on with your life.

## Coordinate Reference Systems

Most geomorphic analyses measure lengths, areas, gradients, or search radii and
therefore require a projected CRS with horizontal units in metres. A geographic
latitude/longitude raster should normally be reprojected before analysis, and in fact our `lsdtt-raster-preprocessing` enforces this. 
You should use `lsdtt-raster-preprocessing` before you do any serious analysis: it ensures your raster is in the right format, and it can additionally inspect, reproject, crop, and prepare a DEM.

Reprojecting between coordinate systems on the same datum (for example WGS 84
to UTM) is exact. Changing datum, for example from British National Grid
(OSGB36) or NAD27 to UTM, is only accurate to the metre if PROJ has the
national correction grid; otherwise it is quietly off by a metre or more, and
lsdtt3 prints a warning naming the missing grid. Converting heights between
geoids (EGM96 and EGM2008, with `lsdtt-raster-calculator`) also needs a grid,
and the EGM2008 one is not bundled. Which grids lsdtt3 carries, where this
matters, and how to add a grid are in [A note on datums and PROJ grids](note_on_grids.md).

We also have tools to make synthetic rasters, which receive a projected default georeference unless the generating
tool (you have three choices, see command line reference) provides another CRS option. Synthetic rasters end up being geolocated in [Watopia](https://zwiftmap.com/watopia), where you can often find the lead developer of this software. 

## Nodata and Masks

Nodata cells are excluded from analysis. Internally, lsdtt3 keeps raster values
and a validity mask together; output nodata cells carry the output raster's
declared nodata value. Be careful around raster edges and interior voids because
many flow-routing and neighbourhood operations depend on which cells are valid. You don't literally need to be careful around the edge. This is not Tron and you don't live inside a computer. Just be careful if your raster has some holes, okay?

`lsdtt-raster-preprocessing` provides tools for filling interior nodata holes,
masking values, and preparing hydrologically suitable surfaces. We already told you to use `lsdtt-raster-preprocessing` before doing any serious analysis. Don't make us tell you that a third time. 

## Holes, seas and nodata

A DEM's nodata cells come from three places, and lsdtt3 treats them
differently:

- **Holes the provider left.** Google's GEM-15 (`dem_source: gem15`) has no
  elevations over water bodies, salt pans and other low-texture surfaces, snow
  and ice, and some dense forest. Lidar terrain models have gaps where
  buildings and water were removed.
- **The sea.** Some DEMs store it as nodata (GEM-15), others as valid cells at
  or near 0 m (Copernicus GLO-30 and most global DEMs).
- **Cells you remove**, with `min_elevation`, `maximum_elevation`, a sea vector,
  a mask or a clip polygon in `lsdtt-raster-preprocessing`.

**Two rules hold everywhere:** land below sea level is never removed unless you
ask, and the sea is never filled. Low coasts (on some geoids), polders, the Dead
Sea and Death Valley are all below 0 m, so "below 0 m" is not used as the test
for the sea except where you set it.

**Filling holes.** There are two places to do it:

- In `lsdtt-fetch-raster`, set `run_fetched_nodata_fill: true`. A second DEM
  (`nodata_fill_secondary_source`, by default Copernicus GLO-30) is fetched over
  the same area and the holes are filled from it with the delta surface method:
  the second DEM's shape, shifted to meet your DEM at the hole's edge. By default
  it fills every hole, including rivers and lakes that leave the area
  (`nodata_fill_scope_choice: all`).
- In `lsdtt-raster-preprocessing`, set `interior_nodata_method: fill`. By default
  this fills only holes that do not touch the raster edge, with a smooth surface
  from the hole's rim (`laplacian`). Give a second DEM
  (`nodata_fill_secondary_raster_fname`) to use the delta surface method, or to
  fill holes that touch the edge.

A smooth surface across a river hole makes a surface at bank height, and the
channel disappears. For rivers and lakes, fill from a second DEM.

**How the sea is kept out of a fill.** A hole that touches the raster edge may
be the sea. Each hole cell is classed by the first of these that applies:

1. **A coastline or sea vector** (`sea_mask_fname`): cells on its sea side are
   sea; every other hole is filled, whatever its elevation. Use this on a coast.
2. **A minimum elevation** (`nodata_fill_min_elevation` in `lsdtt-fetch-raster`;
   off by default): edge-connected hole cells where the second DEM is below it
   are sea.
3. **Otherwise**, edge-connected hole cells where the second DEM is nodata or
   within 0.5 m of 0 m (`nodata_fill_sea_tolerance_metres`) are sea. The run
   prints a NOTE when this rule finds sea, recommending a coastline vector,
   because low coastal land within 0.5 m of 0 m is called sea too.

**What each tool does with valid cells.** The two tools differ on purpose:

| | `lsdtt-fetch-raster` | `lsdtt-raster-preprocessing` |
|---|---|---|
| Removes valid cells by elevation | never | cells at or below `min_elevation` (default **0 m**) and above `maximum_elevation` (default 30000 m) |
| The sea afterwards | as the source stores it: nodata in GEM-15, valid cells near 0 m in GLO-30 | removed by `min_elevation`, or by `sea_mask_fname` |
| Land below sea level | kept | removed by the default `min_elevation`; keep it by lowering `min_elevation` below the lowest land, or set `min_elevation: -9999` and give the coastline as `sea_mask_fname` |

Every run of either tool prints a `WARNING: elevation thresholds ...` block that
says which of these was applied and, in `lsdtt-raster-preprocessing`, how many
cells were removed and how many of those were below −1 m. Read it on any DEM
that reaches 0 m.

`write_nodata_fill_code_raster: true` writes a raster recording, per cell,
whether it was valid, filled (and how), left as nodata, or classed as sea. The
methods, the sea rules in full, and measurements on real DEMs are in
[Filling holes in a DEM](../design_and_algorithms/void_filling.md). Each
parameter's full description is printed by `-h <parameter>`, for example
`lsdtt-fetch-raster -h nodata_fill_scope_choice`.

## Pit Filling and Flats

Water can only be routed across a surface with no closed depressions, so the
routing tools fill pits first. Filling leaves flat areas (lake floors, floodplains,
the bottoms of filled basins), and water on a flat needs a direction. The
parameter `fill_flat_resolution_choice` chooses how that direction is given. It
is available in `lsdtt-raster-preprocessing` and in the routing tools that fill
their own input (see their [command line reference pages](../cli_reference/cli_reference_lsdtt_raster_preprocessing.md)).

| Value | When to use it |
|---|---|
| `inline_gradient` (default) | Most users should keep this. The fill gives each flat a gradient of `fill_min_slope` (default 0.0001 m/m) as it floods. Flow on flats runs in parallel lines towards the outlet. |
| `barnes2014b_gradient` | You want flow on flats to converge towards the outlet, with a physical gradient of `fill_min_slope`. Flats are raised more than with the default. Where a flat sits too close to its rim to take the full gradient, some of its cells end up below `fill_min_slope`. The report counts them. |
| `barnes2014b_float_step` | You want flow on flats to converge, and you are matching RichDEM's `ResolveFlats` on float32 data. The slopes it leaves on flats are not physical (see below), so use it only where those slopes are not used directly. |

Both `barnes2014b` options always give a surface the router accepts. Cells left
without a way down are refilled and resolved again, up to four rounds, and any
still left get a final one-step adjustment. The report gives the number of
rounds and the number of cells changed after the first pass. `fill_min_slope`
is ignored by `barnes2014b_float_step`.

A few things to know before choosing `barnes2014b_float_step`:

* The slope on a flat is about one float32 step of the elevation divided by the
  cell size. On a 30 m grid that is about 2e-7 m/m at 100 m and about 1e-6 m/m
  at 1000 m. It depends on elevation, not on the landscape.
* Many analysis tools impose a minimum slope of 1e-5 to 1e-3, so they will treat
  these flats as flat. On a slope-area plot the flats form horizontal bands set
  by elevation rather than by the landscape.
* The elevation change is usually millimetres to centimetres. On large flats at
  high elevation it can be metres, and a rim a few steps above a flat can be
  overtopped by it.

`min_elevation` (default 0) sets cells at or below that elevation to nodata
before filling in `lsdtt-raster-preprocessing`, so flats at or below sea level
are removed by default (see [Holes, seas and nodata](#holes-seas-and-nodata)).
If you lower it, sea-level flats take part in the fill.
Near 0 m the native float32 step is almost zero, so the float step uses a fixed
step of about 1.2e-7 m per unit for flats below 1 m. This keeps the slopes
finite.

The method and the measurements behind these statements are in
[Flow routing](../design_and_algorithms/flow_routing.md#flat-resolution-barnes-et-al-2014b).

## Output Formats

Most raster-producing CLIs use `write_output_format`:

| Value | Result |
|---|---|
| `cog` | Cloud Optimized GeoTIFF; the standard default |
| `gtiff` | Conventional GeoTIFF |
| `same_as_input` | Use the input raster format where supported |
| `png` | PNG plus georeferencing where supported. This is nice if you want to look at the raster you made with no fancy software. |

Output filenames use `write_path` and `write_fname`, followed by a descriptor
specific to the result. The generated CLI reference gives the exact outputs and
format support for each executable.

Note that the output list is much shorter than the input list, and that is on
purpose. lsdtt3 writes GeoTIFF because it is the format everything else can
read. PNG is there so you can look at what you made without opening a GIS; it is
an 8-bit stretch with the georeferencing as an additional file, so do not feed it back in
and expect your elevations to still be elevations.
