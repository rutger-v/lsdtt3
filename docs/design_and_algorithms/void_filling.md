# Filling holes in a DEM

Some DEMs arrive with holes: cells with no elevation (NoData). Google's GEM-15
masks water bodies, salt pans and other low-texture surfaces, snow and ice, and
some dense forest; lidar terrain models have gaps where buildings and water were
removed; and most DEMs stop at the coast. lsdtt3 can fill holes in two places:

- `lsdtt-fetch-raster`, with `run_fetched_nodata_fill: true`, fills the DEM it
  has just fetched from a second DEM (`nodata_fill_secondary_source`, by default
  Copernicus GLO-30 from `cop30_aws`);
- `lsdtt-raster-preprocessing`, with `interior_nodata_method: fill` (or
  `write_filled_nodata_raster: true`), fills the DEM you give it, from its own
  edges or from a second DEM you supply (`nodata_fill_secondary_raster_fname`).

Both use the same routine (`fill_voids`, in
`src/cpu/lsdtt_raster_nodata_filling_cpu.cpp`). This page describes the methods,
how the sea is kept out of the fill, and what was measured on real DEMs. The
parameters are in the
[lsdtt-fetch-raster](../cli_reference/cli_reference_lsdtt_fetch_raster.md) and
[lsdtt-raster-preprocessing](../cli_reference/cli_reference_lsdtt_raster_preprocessing.md)
references, and `-h <parameter>` prints each one's full description.

---

## Methods

`nodata_fill_method_choice` picks one:

| Method | What it does | Suited to | Where it is wrong |
|---|---|---|---|
| `laplacian` | A smooth surface (a harmonic membrane) across the hole, fixed to the elevations round its rim | small holes; flat surfaces such as lakes and salt pans | a river: the hole becomes a surface at bank height, and the channel disappears |
| `iterative_weighted_average` | Repeated mean of the valid neighbours, working inwards | thin holes | as `laplacian` |
| `delta_surface` | The second DEM's shape, shifted so it meets the first DEM at the rim (below) | rivers, lakes, any hole the second DEM covers | where the second DEM is wrong, or the offset between the two DEMs is not smooth across the hole |
| `secondary_direct` | The second DEM's values pasted in, unshifted | comparison only | leaves a step at the rim |
| `flat_minimum` | Each hole set to its lowest rim elevation | closed lakes | a river, which has a gradient |

`laplacian` and `iterative_weighted_average` need no second DEM, and fill only
holes that do not touch the raster edge (there is nothing to fix the surface to
beyond the edge). `delta_surface` and `secondary_direct` need a second DEM;
interior holes that the second DEM also misses are filled by `laplacian`.

The defaults differ: `delta_surface` in `lsdtt-fetch-raster`, where a second DEM
is always fetched, and `laplacian` in `lsdtt-raster-preprocessing`, where there
is none unless you give one.

### The delta surface

The delta surface fill follows Grohman, Kroenung and Strebeck (2006), who used
it to fill SRTM voids. Write *P* for the DEM being filled (the primary) and *S*
for the second DEM (the secondary), put onto *P*'s grid. On the valid cells
round a hole the difference

$$\delta = P - S$$

is measured. Across the hole δ is interpolated as a harmonic membrane,

$$\nabla^2 \delta = 0 \quad \text{inside the hole}, \qquad \delta = \delta_{\text{rim}} \quad \text{on the rim},$$

and the fill is

$$z = S + \delta .$$

The fill therefore has the secondary's shape (a river's gradient down the
valley, a lake's flatness) and meets the primary at the rim without a step. It
assumes δ varies smoothly across the hole. Trees on one bank and a bare bank on
the other break that assumption.

**A robust rim δ.** lsdtt3 departs from Grohman et al. in how δ is taken on the
rim, because the two DEMs often measure different surfaces there (GLO-30 is a
surface model that includes canopy and buildings, while GEM-15's default is a
terrain model):

- each rim cell's δ is the median of *P* − *S* over the valid cells within 2
  pixels of it (`delta_ring_pixels`; Grohman et al. used 1);
- a rim δ is rejected when it lies more than 3 MADs (median absolute
  deviations, at least 0.01 m) from the median of the rim δs **of the same hole
  within 500 m of it**. The 500 m window moves along the rim, so a hole whose δ
  trends from one end to the other (a long river) is judged locally;
- rejected rim cells, and rim cells where the secondary is NoData, are not fixed
  values: they are solved for with the hole.

**The solver.** Each membrane (the δ surface and the `laplacian` fill) is solved
by conjugate gradients in double precision. The δ solve stops when the residual
falls below a tolerance relative to its right-hand side, with a 1 mm floor. The
number of iterations grows roughly in proportion to the hole's width in pixels.

### Putting the second DEM on the grid

The secondary is fetched (or read) over a box padded by one secondary pixel
plus the resampling kernel, and warped onto the primary's grid in memory with
`resampling_method` (cubic by default). A cell whose kernel touches secondary
NoData is NoData. In `lsdtt-fetch-raster` the secondary is fetched at its
native resolution and discarded after the fill; the cache holds only the raw
fetch, so changing the fill options never returns an old fill.

**Vertical datum.** Both DEMs must be on the same vertical datum, or δ carries
the datum offset into the fill. `lsdtt-fetch-raster` stamps each DEM's datum
(`LSDTT_VERTICAL_DATUM`); when both carry one and they differ, the fill is
refused unless `nodata_fill_allow_datum_mismatch: true`. When either is missing
(most rasters not fetched by lsdtt3), a warning names the assumption. GEM-15 and
GLO-30 are both above EGM2008.

---

## Which holes are filled, and the sea

`nodata_fill_scope_choice` chooses between `interior` (only holes not joined to
the raster edge through NoData) and `all` (holes touching the edge too, such as
a river or lake that leaves the DEM). `all` needs `delta_surface` or
`secondary_direct`: extending a membrane past the raster edge is refused. The
default is `all` in `lsdtt-fetch-raster` and `interior` in
`lsdtt-raster-preprocessing`.

Holes that touch the edge include the sea. Two things are never done unless you
ask: **land below sea level is never removed**, and **the sea is never filled**.
Low coasts on some geoids, the Dead Sea, Death Valley and the Caspian are all
below 0 m, so "below 0 m" cannot be the test for the sea.

Each hole cell is classed as sea or land by the first of these rules that
applies:

1. **A coastline or sea vector** (`sea_mask_fname`, with `sea_mask_layer`,
   `sea_mask_side_choice` and `sea_mask_max_distance_metres`). Hole cells on its
   sea side are sea, and every other hole is land and is filled, whatever its
   elevation. This is the rule to use on a coast.
2. **A minimum elevation** (`nodata_fill_min_elevation`, in
   `lsdtt-fetch-raster`; off by default). A hole cell is sea when a flood from
   the raster edge through hole cells reaches it and the secondary there is
   NoData or below this value. Interior holes are never sea by this rule.
3. **Otherwise, the about-0 m rule.** The same flood from the edge, and a cell
   is sea where the secondary is NoData or within
   `nodata_fill_sea_tolerance_metres` (0.5 m) of 0 m. GLO-30 stores the sea
   surface at 0 m and has no tiles over open ocean. When this rule calls any
   cell sea, the run prints a NOTE recommending a coastline vector.

A key that is ignored because a higher rule decides gets a warning. Sea is
decided per cell, not per hole, so an estuary joined to a river hole is split
at the point where the secondary leaves the band round 0 m.

Land below sea level is filled by rules 1 and 3 (it is not within 0.5 m of
0 m), and by rule 2 unless you set the minimum above it.

In `lsdtt-raster-preprocessing` the sea is also what the earlier masking step
removed: cells removed by `sea_mask_fname`, and cells removed by `min_elevation`
that touch the raster edge, stay sea. The about-0 m rule applies there only when
a secondary is given and no vector is.

**The two tools treat valid cells differently.** `lsdtt-fetch-raster` never
removes a valid cell for its elevation, so the sea is left as the source stores
it: NoData in GEM-15, valid cells near 0 m in GLO-30. `lsdtt-raster-preprocessing`
removes cells at or below `min_elevation` (default 0 m) before anything else.
Both print a warning saying what they did; see
[Raster data](../what_is_lsdtt3/raster_data.md#holes-seas-and-nodata).

### What the fill did, per cell

`write_nodata_fill_code_raster: true` writes `<write_fname>_nodata_fill_code.tif`
(uint8; 255 is NoData):

| Code | Meaning |
|---|---|
| 0 | valid in the DEM, unchanged |
| 1 | filled by `laplacian` or `iterative_weighted_average` |
| 2 | filled by `delta_surface` (secondary + δ) |
| 3 | filled by `secondary_direct` |
| 4 | left NoData (no secondary there, and not an interior hole) |
| 5 | filled by `flat_minimum` |
| 6 | sea |

The counts are printed and recorded in the run summary whether or not the
raster is written, and the filled DEM carries `LSDTT_NODATA_FILL_METHOD`,
`LSDTT_NODATA_FILL_SECONDARY`, `LSDTT_NODATA_VOID_PERCENT`,
`LSDTT_NODATA_FILLED_PERCENT`, `LSDTT_NODATA_LEFT_PERCENT` and
`LSDTT_NODATA_SEA_PERCENT` in its metadata.

---

## Measurements

Measured 2026-12-06 with `lsdtt-fetch-raster`: GEM-15 at 15 m filled by
`delta_surface` from `cop30_aws`. For the analysis, GLO-30 was put onto the
GEM-15 grid with bilinear resampling. The boxes (west, south, east, north, in
degrees) were the Loire at Saumur (−0.12, 47.24, −0.02, 47.30), with both the
GEM-15 terrain and surface models as primary; the Tagus mouth (−9.30, 38.62,
−9.10, 38.72); and Badwater, Death Valley (−116.88, 36.18, −116.76, 36.30).

| Box | Holes (% of cells) | Filled with scope `interior` | Filled with scope `all` | Cells called sea | Rim cells (rejected) | Rim δ median / MAD (m) | CG iterations |
|---|---|---|---|---|---|---|---|
| Loire, terrain model | 6.84 | 10.8 % | 100 % | 0 | 5250 (9.6 %) | −0.33 / 1.19 | 93 |
| Loire, surface model | 6.84 | – | 100 % | 0 | 5250 (13.1 %) | +1.51 / 1.15 | 99 |
| Tagus mouth, terrain model | 46.21 | 11.6 % of the non-sea holes | 100 % of the non-sea holes | 99.12 % of the holes | 4798 (10.2 %) | −0.47 / 0.63 | 77 |
| Badwater, terrain model | 10.14 | 49.5 % | 100 % | 0 | 7376 (9.2 %) | −0.18 / 0.19 | 285 |

δ = GEM-15 − GLO-30 by distance from the holes (median, with the 5th–95th
percentile, m):

| Box | 1 pixel (Grohman et al.) | 2 pixels (the default) | 3 pixels | More than 10 pixels away |
|---|---|---|---|---|
| Loire, terrain model | −0.15 (−6.66 to 1.82) | −0.54 (−7.77 to 1.62) | −0.87 | −0.52 (−7.25 to 0.29) |
| Loire, surface model | +2.45 (−1.18 to 14.14) | +1.70 (−1.87 to 11.98) | +1.30 | +0.16 (−1.92 to 4.38) |
| Tagus mouth, terrain model | −0.22 (−4.35 to 0.51) | −0.20 | −0.26 | −1.73 |
| Badwater, terrain model | −0.16 (−6.99 to 2.15) | −0.16 | −0.15 | −0.02 |

- With the terrain model as primary, the rim δ median was within 0.6 m of zero
  in every box. With the surface model it was +1.5 to +2.5 m (riparian trees),
  so a fill of the surface model sits about that far above GLO-30's water
  surface.
- Scope `interior` filled 10–50 % of the holes: rivers and lakes cross the box
  edge.
- About 10 % of rim cells were rejected in every box (9.2–13.1 %), against
  about 4 % expected for normally distributed δ with a 3-MAD cut. The moving
  window is there for holes whose δ trends along the rim. In the unit test, a
  56-pixel hole whose rim δ rises from 0 to 20 m along it: one median per hole
  rejected 40 rim cells and the fill was up to 15.8 m wrong; a 100 m window
  rejected none and the fill was within 1.5 mm.
- **The sea band (Tagus mouth).** Of the 398 589 hole cells joined to the edge,
  the share with GLO-30 within 0.1 m of 0 m was 98.14 %; within 0.25 m, 98.81 %;
  0.5 m, 99.27 %; 1 m, 99.67 %; 2 m, 99.87 %; 5 m, 99.95 %. The cells called sea
  had GLO-30 between −0.02 and 0.09 m (1st–99th percentile). Along the shore,
  1742 filled cells touch the sea, with GLO-30 at a median of 0.81 m (95th
  percentile 3.67 m): a strip one pixel wide, consistent with resampling
  blending GLO-30's 0 m sea into the land pixel. A coastline vector decides
  these cells instead.
- **Below sea level (Badwater).** No cell was called sea (GLO-30's 1st
  percentile there is −85 m). The holes joined to the edge had a GLO-30 median
  of 240 m: GEM-15 masks low-texture hillslopes and fans as well as the salt
  pan.

---

## References

Batchu, V. V., et al. (2026). GEM-15: Global surface and terrain elevation
models (15 meters) from sub-meter optical stereo imagery. EarthArXiv,
doi:[10.31223/X55N75](https://doi.org/10.31223/X55N75).

Grohman, G., Kroenung, G. and Strebeck, J. (2006). Filling SRTM voids: the
delta surface fill method. *Photogrammetric Engineering and Remote Sensing*,
72(3), 213–216.
