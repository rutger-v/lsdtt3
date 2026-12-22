# CLI reference: lsdtt-litho-lem

`lsdtt-litho-lem` is a small transient landscape-evolution model over
three-dimensional lithology. Its processes are those of
`lsdtt-advection-diffusion`: D8 or D-infinity fluvial incision, linear ADI
hillslope diffusion and uniform uplift. In addition, the erodibility `K` and
the hillslope diffusivity `D` of every pixel come from the rock exposed at the
surface at that moment.

The geology is described by a **stratigraphic potential field** `phi(x, y, z)`:
flat-lying layers deformed by an ordered list of planar (tilt) and folded
steps, then cut into rock units at given values of `phi`. As the landscape
erodes and the rock is uplifted, new units are exposed and `K` and `D` change
with them.

## Usage

```text
lsdtt-litho-lem <path> <parameter_file>
lsdtt-litho-lem <parameter_file>
lsdtt-litho-lem -h
lsdtt-litho-lem -v
lsdtt-litho-lem -c
```

When two positional arguments are supplied, `<path>` is used as the parameter
file directory and `<parameter_file>` is the parameter filename. With one
argument, the parameter file is read from the current directory.

## Parameter file format

```text
# Lines beginning with # are comments.
key: value
```

Values are parsed according to the parameter type. Boolean values should be
written as `true` or `false`. Paths may be absolute or relative to the process
working directory.

The geology is not given in the parameter file. It is read from two CSV
files, named by `units_csv` (required) and `structure_csv` (optional), so a
geological scenario can be edited, versioned and reused separately from the
model settings.

## Pipeline overview

1. Parse and validate the parameter file.
2. Read the rock units (`units_csv`).
3. Load an input grid, resume from the highest checkpoint, or generate the
   red-noise initial surface.
4. Fill the initial surface and apply baselevel boundaries.
5. Read the structure (`structure_csv`) and check it against periodic
   boundaries.
6. Enter the fixed-timestep loop. Each step:
    1. finds the unit, and so `K` and `D`, of the rock at every surface pixel;
    2. applies uniform uplift, routes flow on the start-of-step surface,
       applies fluvial incision and ADI hillslope diffusion, and restores the
       baselevel boundaries;
    3. adds the step's uplift to the cumulative uplift of every pixel;
    4. writes scheduled outputs.
7. Write the final elevation and geology rasters, and the share of the final
   surface that each unit covers.

The fluvial incision implementation follows Braun and Willett (2013) for D8
and Anand et al. (2020) for D-infinity. The ADI hillslope diffusion follows
Perron et al. (2008), with a diffusivity that varies from pixel to pixel; see
[Hillslope diffusivity across contacts](#hillslope-diffusivity-across-contacts).

## Lithology

### What phi is

`phi` is a scalar field: one number at every point in the rock. Within one
conformable series it increases from older to younger strata, and every
geological contact is a **level set** of it, the surface on which `phi` takes
that contact's value. To know which unit a point lies in, it is enough to
compare `phi` at that point with the contact values.

In `lsdtt-litho-lem`, `phi` has a concrete meaning: **it is the elevation that a
piece of rock had before it was deformed.** The rock starts as flat-lying
layers, where `phi = z`. Deformation moves the rock but each piece keeps its
`phi`, so the contacts, which were horizontal planes `z = level`, become
whatever surfaces the deformation has turned them into. The contact levels in
`units_csv` are therefore elevations in the undeformed column (metres).

`phi` describes the geology at the start of the run (`t = 0`), in the frame of
the rock. During the run the rock is uplifted, so it no longer sits where the
geology was defined; see [The rock frame](#the-rock-frame).

### Rock units: `units_csv`

One row per unit, **oldest first**:

```text
name,top_level,K,D
basement,-6,0.0001,0.01
lower sandstone,-3,0.0004,0.04
mudstone,0,0.0001,0.01
upper sandstone,3,0.0004,0.04
cover,,0.0002,0.025
```

| Column | Required | Meaning |
|---|---|---|
| `name` | yes | Unit name. A name may be repeated: each row is still its own layer, with its own contacts, `K` and `D`. |
| `top_level` | yes | `phi` of the unit's upper contact, increasing down the file. Leave it blank on the last (youngest) row: the youngest unit is unbounded above. |
| `K` | yes | Erodibility of the unit, finite and `> 0`. |
| `D` | yes | Hillslope diffusivity of the unit (m² yr⁻¹), finite and `>= 0`. |

Repeated names describe repeated lithologies, for example alternating
resistant and weak beds:

```text
name,top_level,K,D
hard,-150,0.00001,0.002
soft,-100,0.0001,0.01
hard,-50,0.00001,0.002
soft,0,0.0001,0.01
hard,,0.00001,0.002
```

With `n` units there are `n - 1` contacts. Unit `k` lies between the top of
unit `k - 1` and its own top; the oldest unit extends without limit below the
first contact. A point exactly on a contact belongs to the younger unit.

`K` is in m^(1-2m) yr⁻¹. With `use_specific_drainage_area: true` it is `K_a`
(Bonetti et al., 2020), equivalent to `K dx^m` (Litwin et al., 2025), in
m^(1-m) yr⁻¹.

### Structure: `structure_csv`

One row per **deformation step, oldest first**. Each row is a `planar` or a
`folded` step:

```text
step,type,name,dip,dip_direction,amplitude,wavelength,trend,axial_dip,x0,y0,z0
1,folded,upright north-south folds,,,3,50,0,,25,0,0
2,planar,later tilt to the north,10,0,,,,,0,40,0
```

| Column | Step | Default | Meaning |
|---|---|---|---|
| `type` | both | required | `planar` or `folded`. |
| `step` | both | - | Optional integer; if present it must increase down the file. |
| `name` | both | - | Free text, shown in the run log. |
| `dip` | planar | required | Dip in degrees, 0 (horizontal) to 90 (vertical). |
| `dip_direction` | planar | `0` | Azimuth the beds dip towards, degrees clockwise from north. |
| `overturned` | planar | `false` | `true` turns the beds upside down (they young downwards). |
| `amplitude` | folded | required | Half the crest-to-trough height of each horizon (m), `>= 0`. |
| `wavelength` | folded | required | Crest-to-crest distance, horizontal and across the axis (m), `> 0`. |
| `trend` | folded | `0` | Azimuth of the fold axis, degrees clockwise from north. |
| `plunge` | folded | `0` | Degrees the hinge lines descend in the trend direction, in (-90, 90). |
| `axial_dip` | folded | `90` | Dip of the axial surface, in (0, 90]; 90 is upright. |
| `x0`, `y0` | both | `0` | Planar: a point on the rotation axis. Folded: a point on an anticline crest line. |
| `z0` | both | `0` | Planar: elevation of the rotation axis. Folded: see below. |

A non-blank cell that the row's step does not use, or a column not in this
table, is an error, so a misspelt header cannot silently fall back to a
default. A file with a header and no rows, or no `structure_csv` at all, gives
flat-lying strata, `phi = z`.

`x0` and `y0` are metres from the lower-left (south-west) corner of the grid
with `structure_coordinates: relative` (the default), or map coordinates in the
grid's CRS with `structure_coordinates: absolute`. Angles are in degrees, x is
east, y is north and z is up.

#### Planar step

A rigid rotation about the horizontal strike line through `(x0, y0, z0)` that
turns a horizontal plane into one dipping at `dip` towards `dip_direction`.
Applied to flat layers it gives planar beds:

```text
phi = z0 + n · (p - p0)
```

where `n` is the unit normal to bedding, pointing towards younger strata, `p`
is the point and `p0 = (x0, y0, z0)`. `phi` is then a signed distance, so
differences in `phi` are true stratigraphic thicknesses, and the contact
through `p0` has `phi = z0`. Beds dipping north get younger towards the north
at a given elevation.

`overturned: true` rotates by `180 - dip` towards `dip_direction + 180`
instead, which carries the same plane but turns the beds upside down.

#### Folded step

Cylindrical sine folds of similar style, made by simple shear parallel to the
axial surface.

**Upright folds** (`axial_dip: 90`). Every contact is the surface

```text
z = level + amplitude · cos(2π · across / wavelength) − along · tan(plunge)
```

where `across` is the horizontal distance perpendicular to the fold axis and
`along` the horizontal distance along it, both measured from `(x0, y0)`. An
anticline crest runs through `(x0, y0)`. Every contact is the same surface
shifted vertically, so differences in `phi` are thicknesses measured
vertically; on the limbs the true thickness, perpendicular to bedding, is
smaller. The steepest limb dips at `atan(2π · amplitude / wavelength)`.
`z0` has no effect on an upright fold.

**Inclined folds** (`axial_dip < 90`). The axial surface runs parallel to the
fold axis and dips at `axial_dip` to the **right** of the trend direction: with
`trend: 90` the axes run east-west and the axial surface dips south; use
`trend: 270` to make it dip north. Flat layers are displaced down the dip of
the axial surface by `amplitude · cos(2π u / wavelength)`, where `u` is constant
along that direction. The vertical part of the displacement is still
`amplitude · cos(...)`, so amplitude and wavelength keep their meaning. The
contact `phi = z0` has its crest at `(x0, y0, z0 + amplitude)`; deeper contacts
have their crests further in the dip direction of the axial surface.

The fold becomes asymmetric. With `a = 2π · amplitude / wavelength` and
`c = 1 / tan(axial_dip)` the limbs dip at

```text
gentle limb:  atan(a / (1 + a c))      on the side the axial surface dips towards
steep limb:   atan2(a, 1 − a c)        the forelimb: the fold verges this way
```

The forelimb is vertical when `a c = 1` and overturned when `a c > 1`. The run
log reports both limb dips for every folded step and flags an overturned
forelimb.

**Plunge** tilts the hinge lines down in the trend direction (a negative value
plunges them the other way). It is a vertical shear, so contacts stay copies of
one another.

### Combining steps: how adding phis works

A structure with more than one step is a **history**. Steps are not added
together; they are **composed**, in order.

Each step is a map that carries every piece of rock from where it was before
the step to where it is after it. To evaluate `phi` at a point today, the steps
are undone, **youngest first**, until the point is back in the flat layers,
and `phi` is the elevation it has there:

```text
phi(p) = z-coordinate of  undo_1( undo_2( ... undo_N(p) ) )
```

where step 1 is the oldest (the first row of `structure_csv`) and step N the
youngest (the last row). Both kinds of step can be undone exactly, so this
costs a few trigonometric evaluations per pixel.

**Why not sum phi fields?** Adding a planar `phi` to a folded `phi` gives a
field whose level sets are folds of the wrong amplitude on a sheared
reference surface: neither a tilted fold nor a folded plane, and no longer a
measure of thickness. Composing the steps instead reproduces what deformation
does to rock.

**Order matters**, as it does in nature:

| Rows of `structure_csv`, oldest first | Result |
|---|---|
| `planar` | Planar dipping beds. |
| `folded` | Folds of flat-lying beds. |
| `folded`, then `planar` | A **tilted fold**: the folds were made first and the whole structure was then rotated, so the axial surface and hinge lines are tilted with the beds. |
| `planar`, then `folded` | A **fold of beds that were already dipping**: the fold's shear acts on a dipping sequence, so the contacts are folded about the fold's own (untilted) axial surface. |
| `folded`, then `folded` | Fold interference, e.g. two perpendicular sets of upright folds give dome-and-basin structures. For upright folds the contacts are then the sum of the two fold surfaces. |
| `folded`, `folded`, `planar` | Interference folds, tilted afterwards. |

For example, to tilt a set of upright north-south folds 10° to the north
about an east-west axis 40 m north of the grid's south edge:

```text
step,type,name,dip,dip_direction,amplitude,wavelength,trend,axial_dip,x0,y0,z0
1,folded,upright north-south folds,,,3,50,0,,25,0,0
2,planar,later tilt to the north,10,0,,,,,0,40,0
```

The rotation axis runs east-west, perpendicular to the fold axes, so the
axial surfaces (vertical planes striking north-south) stay vertical, while the
fold axes, horizontal before the tilt, now plunge 10° to the north. Along each
fold the units therefore get younger northwards. Listing the two rows the other
way round would instead fold beds that already dipped north, about vertical
axial surfaces and horizontal hinges.

### Grid orientation

lsdtt3 rasters are north-up: row 0 is the **northern** edge of the grid, and
the centre of row `r`, column `c` is at

```text
x = x_min + (c + 0.5) · dx
y = y_min + (n_rows − r − 0.5) · dx
```

`phi` is evaluated at cell centres.

### Periodic boundaries

Across a periodic axis (`p` in `boundary_conditions`) the geology must repeat
over one domain length (`n_cols · dx` west-east, `n_rows · dx` north-south), or
the units jump at the seam. With `check_periodic_geology: true` (the default)
the run is refused if `phi` changes over one domain length, and the message
says which step is to blame and why:

* planar beds repeat only if they are flat or strike parallel to the periodic
  axis;
* folds repeat only if the domain is a whole number of wavelengths across the
  fold axis, and a plunging axis must run perpendicular to the periodic axis;
* a tilt about an axis parallel to a periodic axis keeps folds that fit it
  periodic.

With `opop` boundaries (x periodic) on a 50-column, 2 m grid,
north-south folds (`trend: 0`) need a wavelength that divides 100 m, and a
planar step must strike east-west (`dip_direction` 0 or 180).

## The rock frame

The geology is defined at `t = 0`. During the run every pixel is uplifted, so
the rock now at the surface elevation `ζ` sat lower at `t = 0`. The model
tracks the **cumulative uplift** `Uc` of every pixel (the sum of
`uplift_rate · timestep` over the steps taken) and queries the geology at

```text
z_rock = ζ − Uc
```

the elevation the surface rock had at `t = 0`. The unit there, and its `K` and
`D`, are what the fluvial and hillslope steps use. Erosion lowers `ζ − Uc`, so a pixel that erodes
cuts down into older or younger strata exactly as the structure dictates;
a pixel that keeps pace with uplift stays in the same rock.

Rock uplift is a property of the rock, so it is accumulated on every valid
pixel, including the fixed-elevation baselevel pixels whose surface is held.
`Uc` is kept in double precision and written with every elevation output as
`<frame>_cumulative_uplift.tif`.

`K` and `D` are evaluated from the surface at the start of each step and held
for that step.

## Hillslope diffusivity across contacts

Hillslope diffusion is solved with the alternating direction implicit (ADI)
method: each step is split into two half steps, one implicit along rows and one
implicit along columns, each solved as tridiagonal systems. Soil moves between
neighbouring pixels through the **face** they share, at a rate set by the
slope between them and a diffusivity for that face.

With a uniform `D` every face has the same diffusivity. With `D` from the
rock, two neighbouring pixels can lie in different units. The face between
pixels `P` and `Q` then takes the **harmonic mean** of their diffusivities
(Patankar, 1980, *Numerical Heat Transfer and Fluid Flow*):

```text
D_face = 2 D_P D_Q / (D_P + D_Q)
```

The harmonic mean treats the face as two half-cells in series: soil has to
cross the half in `P` and then the half in `Q`, so the less mobile rock limits
the flux, as in two pipes joined end to end. For `D_P = 1` and `D_Q = 0.01` it
gives about 0.02, where an ordinary average would give about 0.5. Where both
pixels are in the same unit, the face takes that unit's `D` exactly.

Each face is computed once and shared by the two pixels on either side, so
whatever soil leaves one pixel arrives in the other: soil is conserved at
contacts, and the scheme stays stable for any timestep. At steady state the
flux is the same on both sides of a contact, so the hillslope gradient jumps
across it in inverse proportion to `D`.

The face coefficient is `gamma = D_face dt / (2 dx²)`. The explicit half of
each ADI half step multiplies a pixel's elevation by `1 - gamma_N - gamma_S`
(or `1 - gamma_E - gamma_W`); where that is negative, a pixel can overshoot
its neighbours slightly next to sharp features. This is not an instability,
but it is set by the **largest** `D`, so the run log prints a note at the
start when `max(D) dt / dx² > 1`. A shorter timestep avoids it.

## Input/output parameters

| Parameter | Type | Default | Description |
|---|---|---|---|
| `read_path` | string | empty | Directory containing an optional initial raster. |
| `read_fname` | string | empty | Optional initial raster filename. |
| `write_path` | string | `./outputs` | Directory for outputs and continuation checkpoints. |
| `write_fname` | string | `litho_lem` | Prefix for output files. |
| `write_output_format` | string | `cog` | Elevation output format; geology rasters are GeoTIFF (`gtiff` if this is `gtiff`, otherwise `cog`). |
| `units_csv` | string | empty | Rock units CSV; required. |
| `structure_csv` | string | empty | Structure CSV; empty gives flat-lying strata. |
| `structure_coordinates` | string | `relative` | `x0`, `y0` relative to the grid's lower-left corner, or `absolute` map coordinates. |
| `check_periodic_geology` | bool | `true` | Refuse geology that does not repeat across periodic boundaries. |
| `frequency_of_output_writing` | int | `0` | Write intermediate outputs every N iterations. |
| `write_unit_maps` | bool | `true` | Write the map of units at the surface with every elevation output. |
| `write_erodibility_rasters` | bool | `false` | Write `K` at the surface with every elevation output. |
| `write_diffusivity_rasters` | bool | `false` | Write `D` at the surface with every elevation output. |
| `write_phi_rasters` | bool | `false` | Write `phi` of the surface rock with every elevation output. |

The hillshade and drainage-area diagnostics, and `read_path` / `read_fname`,
work as in `lsdtt-advection-diffusion`.

## Outputs

Outputs are written at the start of the run (frame `_initial`), every
`frequency_of_output_writing` iterations (frame `_model_iteration_<N>`) and at
the end (frame `_modelled`). Each frame has:

| File | When | Content |
|---|---|---|
| `<write_fname>_initial_topography.tif`, `<write_fname>_model_iteration_<N>.tif`, `<write_fname>_modelled_topography.tif` | always | Elevation. |
| `<write_fname><frame>_cumulative_uplift.tif` | always | Cumulative uplift `Uc` (m). A resumed run reads it back. |
| `<write_fname><frame>_unit_code.tif` | `write_unit_maps` | Name code of the rock at the surface (Int16): one code per distinct unit name, numbered from 0 in order of first appearance in `units_csv`, so layers that share a name share a code. |
| `<write_fname><frame>_unit_code.qml` | `write_unit_maps` | QGIS style for the unit code raster, labelling every code with its unit name. |
| `<write_fname><frame>_erodibility.tif` | `write_erodibility_rasters` | `K` at the surface. |
| `<write_fname><frame>_diffusivity.tif` | `write_diffusivity_rasters` | `D` at the surface (per pixel; faces use the harmonic mean of these). |
| `<write_fname><frame>_phi.tif` | `write_phi_rasters` | `phi` of the surface rock. Contacts are its contours at the `top_level` values. |
| `<write_fname>_unit_legend.csv` | `write_unit_maps` | Once per run, one row per layer: `layer, code, name, bottom_level, top_level, K, D`. `layer` is the row of `units_csv` (0 = oldest), `code` the name code used in the unit map. |

**Map of unit names.** A raster holds numbers, so the unit map is written as
codes, with two companions that carry the names: the QGIS style file next to
each unit raster and the legend CSV. QGIS loads a `.qml` file with the same
name as a raster automatically, so opening `<frame>_unit_code.tif` in QGIS
shows the map coloured and labelled by unit name. In other software, join the
codes to `<write_fname>_unit_legend.csv`.

The run log lists the units and the structure (with the limb dips of every
fold) at the start, and the share of the final surface covered by each unit
name at the end.

## Channel network

With `write_channel_network: true`, every elevation output (initial,
intermediate and final frames) also writes the channel network of that
surface:

```text
write_channel_network: true
channel_network_threshold_contributing_pixels: 50
```

A pixel is a channel when at least
`channel_network_threshold_contributing_pixels` pixels drain through it, the
pixel itself included (a drainage-area threshold of that number times the cell
area). Flow is routed D8 (steepest descent) on the model surface of the frame
**as it is, without pit filling**: a pit or flat pixel with no lower neighbour
ends the flow there. Boundaries follow `boundary_conditions`, so channels wrap
across periodic edges. The network is D8 whatever `fluvial_incision_model` the
model uses, so with `dinf` it is a single-flow-direction view of the surface,
not the routing of the incision step.

| File | Content |
|---|---|
| `<write_fname><frame>_channel_network.tif` | Drainage area (m²) on channel pixels, nodata elsewhere. |
| `<write_fname><frame>_channel_network.csv` | One row per channel pixel: `column, row, x, y, receiver_column, receiver_row, receiver_x, receiver_y, drainage_area_m2, contributing_pixels`. The receiver is the D8 downstream pixel; it is blank where the flow leaves the grid or ends in a pit. Across a periodic edge the receiver is on the opposite side of the grid. |

If no pixel reaches the threshold, the files are written empty and the run
log notes it.

## Cross-sections

`lsdtt-litho-lem` can write vertical cross-sections through the model at a
list of x and/or y coordinates, with every elevation output (initial,
intermediate and final frames). Each shows the rock units below the surface,
in the same codes and colours as the unit map, and the surface itself.

```text
section_x_coordinates: 500,1200
section_y_coordinates: 750
section_coordinates: relative
section_bottom_elevation_metres: -200
section_top_elevation_metres: 400
section_dz_metres: 2
```

| Parameter | Default | Meaning |
|---|---|---|
| `section_x_coordinates` | empty | x of north-south sections, comma separated, no spaces. |
| `section_y_coordinates` | empty | y of west-east sections, comma separated, no spaces. |
| `section_coordinates` | `relative` | `relative`: metres from the grid's lower-left corner; `absolute`: map coordinates. |
| `section_bottom_elevation_metres` | `0` | Bottom of every section. |
| `section_top_elevation_metres` | `0` | Top of every section; must be above the bottom. |
| `section_dz_metres` | `1` | Height of each elevation bin. |

**Snapping.** A section runs along the grid column (for x) or row (for y)
whose cells contain the coordinate, at the cells' centres, so the surface along
it is exactly the elevation raster's. A coordinate on a cell edge belongs to
the cell above (east or north of) it, and on the grid's outer edge to the edge
cell. File names carry the snapped coordinate. Two coordinates that snap to
the same column or row give one section. A coordinate outside the grid stops
the run before it starts.

**Fixed extent.** The bottom and top are fixed for the whole run, so every
frame of a section has the same size and extent and the frames can be
animated directly. If `top - bottom` is not a whole number of bins, the top is
raised to the next bin. Set the top above the highest surface the run will
reach; a surface above it is cut off, and the run log notes it once.

**What each cell shows.** Each cell of a section shows the unit of the rock
at its centre, found in the frame of the rock (at `z − Uc`, as for the map;
see [The rock frame](#the-rock-frame)). Cells above the surface are nodata. The
model itself does not use the sections: the unit at each surface pixel comes
from its exact elevation, so `section_dz_metres` only affects the picture.
Contacts are placed to within `dz/2` vertically and half a cell horizontally.
A contact with apparent dip `θ` in the section plane is drawn in steps about
`dz / tan θ` wide; `dz <= cell_size_metres × tan θ` keeps the steps no coarser
than the columns. Steep contacts are limited by the cell size, gentle ones by
`dz`.

**Files**, per section and frame (`<s>` is `x<x>` or `y<y>`, the snapped
coordinate, e.g. `x505`):

| File | Content |
|---|---|
| `<write_fname><frame>_section_<s>_unit_code.tif` | Unit name codes (Int16), one row per elevation bin (top row first), one column per cell along the section. Nodata above the surface and in nodata columns. GeoTIFF without a CRS: the horizontal axis is the map coordinate along the section, the vertical axis is elevation, and pixels are `cell_size_metres` wide and `section_dz_metres` tall. |
| `<write_fname><frame>_section_<s>_unit_code.qml` | The same QGIS style as the unit map. |
| `<write_fname><frame>_section_<s>_profile.csv` | The surface along the section, one row per cell: `distance` (m from the first cell), `along` (the map coordinate on the section's horizontal axis), `x`, `y`, `column`, `row`, `surface_elevation`, `cumulative_uplift`, `surface_code`, `surface_name`. Nodata cells have the last four blank. |

**Orientation.** A north-south (`x`) section has y on its horizontal axis,
increasing to the right: south on the left, north on the right, as seen from
the east. A west-east (`y`) section has x increasing to the right: west on the
left, as seen from the south.

**Viewing.** QGIS opens a section raster as a flat image with the unit
colours and names, at the right aspect ratio. It treats the vertical axis as
if it were northing, so open sections in a project of their own; they do not
line up with the map. For figures, plot with, for example, matplotlib: the
raster with `imshow` (extent from the GeoTIFF's geotransform, colours from the
legend) and `surface_elevation` against `along` from the profile CSV.

## Continuation

As in `lsdtt-advection-diffusion`, continuation is automatic when no input
grid is supplied: the executable scans `write_path` for the highest
`<write_fname>_model_iteration_<N>.tif` and resumes from iteration `N + 1`. It
also reads `<write_fname>_model_iteration_<N>_cumulative_uplift.tif`, and
refuses to resume without it, because the geology cannot be found without the
uplift that has accumulated. A resumed run reproduces an uninterrupted one
exactly. Keep `units_csv` and `structure_csv` unchanged when resuming.

## Fluvial, hillslope and uplift parameters

These are as in `lsdtt-advection-diffusion`, except that there are no `K` and
`D` parameters: erodibility and hillslope diffusivity come from `units_csv`.
`uplift_rate` is uniform.

## Example

`folds.param`:

```text
write_path: ./outputs
write_fname: folds
n_rows: 200
n_cols: 300
cell_size_metres: 10
noise_target_stddev_metres: 2
random_seed: 7
boundary_conditions: opop
baselevel_elevation: 0

units_csv: units.csv
structure_csv: structure.csv
structure_coordinates: relative

fluvial_incision_model: dinf
m_exponent: 0.5
n_exponent: 1
uplift_rate: 0.0005

timestep: 500
number_of_iterations: 4000
frequency_of_output_writing: 400

write_unit_maps: true
write_erodibility_rasters: true
write_diffusivity_rasters: true
write_phi_rasters: true
write_hillshade_rasters: true

section_x_coordinates: 1500
section_y_coordinates: 1000
section_bottom_elevation_metres: -200
section_top_elevation_metres: 500
section_dz_metres: 5
```

`units.csv` (alternating strong and weak beds above a strong basement):

```text
name,top_level,K,D
basement,-400,0.00002,0.005
weak 1,-300,0.0001,0.02
strong 1,-200,0.00002,0.005
weak 2,-100,0.0001,0.02
strong 2,,0.00002,0.005
```

`structure.csv` (inclined folds verging north, tilted afterwards):

```text
step,type,name,dip,dip_direction,amplitude,wavelength,trend,axial_dip,x0,y0,z0
1,folded,north-verging folds,,,150,1000,90,60,0,1000,-200
2,planar,later tilt to the north,8,0,,,,,0,1000,-200
```

The grid is 3000 m west-east and periodic in x (`opop`). The fold axes run
east-west (`trend: 90`), along the periodic axis, without plunge, so they
repeat across it; the axial surfaces dip 60° south, so the folds verge north.
The later tilt rotates the whole structure about an east-west axis, which also
keeps it periodic in x. A tilt towards the east would be refused, because the
units would then change across the west-east seam.

The two cross-sections snap to the column centred on x = 1505 m and the row
centred on y = 1005 m (`folds<frame>_section_x1505_*` and
`folds<frame>_section_y1005_*`). The north-south one cuts across the folds.

<!-- BEGIN GENERATED CLI PARAMETERS -->
## Parameters

This section is generated from the executable's `-h json` registry. Do not edit it manually.

**Status: experimental.** This CLI is not yet fully tested.

### File I/O

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `read_path` | `string` | - | `io` | - | Optional directory containing an existing input grid. | This loads a grid for a new run and automatically takes n_rows, n_cols and cell_size_metres from its raster metadata. It is distinct from automatic continuation: continuation instead discovers the highest &lt;write_fname&gt;_model_iteration_N.tif in write_path. |
| `read_fname` | `string` | - | `io` | - | Filename of the existing input grid in read_path. | Use with read_path to start a new run from an existing grid; this is not a continuation switch. |
| `write_path` | `string` | `./outputs` | `io` | - | Directory for outputs. | - |
| `write_fname` | `string` | `litho_lem` | `io` | - | Output filename prefix. | - |
| `write_output_format` | `string` | `cog` | `io` | - | Elevation output: cog, gtiff, or png. | Geology rasters (unit codes, erodibility, phi, cumulative uplift) are always GeoTIFF: gtiff when this is gtiff, otherwise cog. |

### Lithology

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `units_csv` | `string` | - | `io` | - | CSV of rock units, oldest first: name, top_level, K, D. | Required. A name may be repeated (e.g. alternating hard and soft beds); each row is still its own layer with its own contacts, K and D. top_level is the phi value of the unit's upper contact; leave it blank for the youngest unit, which is unbounded above. K is the erodibility of the unit in m^(1-2m) yr^-1; with use_specific_drainage_area it is K_a (Bonetti et al., 2020, PNAS), equivalent to K*dx^m (Litwin et al., 2025, ESurf), in m^(1-m) yr^-1. D is the hillslope diffusivity of the unit in m^2 yr^-1, finite and &gt;= 0. A relative path is relative to the working directory. |
| `structure_csv` | `string` | - | `io` | - | CSV of deformation steps, oldest first (planar and folded). | Optional; empty gives flat-lying strata (phi = z). Columns: type (planar or folded), step, name, dip, dip_direction, overturned (planar), amplitude, wavelength, trend, plunge, axial_dip (folded), x0, y0, z0 (both). Steps are composed: phi is found by undoing them, youngest first, back to flat layers. A relative path is relative to the working directory. |
| `structure_coordinates` | `string` | `relative` | `param` | - | How x0 and y0 in structure_csv are given: relative or absolute. | relative: metres from the lower-left (south-west) corner of the grid. absolute: map coordinates in the grid's CRS. |
| `check_periodic_geology` | `bool` | `true` | `switch` | - | Refuse geology that does not repeat across periodic boundaries. | On a periodic axis phi must repeat over one domain length, or the units jump at the seam. Set false only if such a seam is intended. |

### Grid settings

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `n_rows` | `int` | `128` | `param` | - | Number of grid rows. | - |
| `n_cols` | `int` | `128` | `param` | - | Number of grid columns. | - |
| `cell_size_metres` | `float` | `1` | `param` | - | Grid cell size (m). | - |
| `boundary_conditions` | `string` | `opop` | `param` | - | Boundary conditions in N,E,S,W order. | o=open fixed-baselevel, n=no-flux, p=periodic, b=forced outlet. |
| `n_threads` | `int` | `0` | `io` | - | OpenMP threads; 0 uses all available. | - |

### Initial conditions

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `random_seed` | `int` | `33` | `param` | - | Red-noise random seed. | - |
| `noise_target_stddev_metres` | `float` | `1` | `param` | - | Red-noise standard deviation (m). | - |
| `fill_initial_surface` | `bool` | `true` | `switch` | - | Fill the red-noise surface before routing. | Set false only when initial internal drainage is intentional. |

### Fluvial incision

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `fluvial_incision_model` | `string` | `dinf` | `param` | - | Fluvial model: d8 or dinf. | D8 follows the numerical scheme of Braun &amp; Willett (2013, doi:10.1016/j.geomorph.2012.10.008); whereas the dinf follows the numerical scheme of Anand et al. (2020, doi:10.1016/j.envsoft.2020.104804). |
| `m_exponent` | `float` | `0.45` | `param` | - | Drainage-area exponent m. | - |
| `n_exponent` | `float` | `1` | `param` | - | Slope exponent n. | - |
| `use_specific_drainage_area` | `bool` | `false` | `param` | - | Use A/dx rather than total drainage area A. | When false, normal drainage area is used and the model scales according to the nondimensionalised equations provided by Theodoratos et al., (2018, ESurf). When true, specific drainage area is used and the model scales according to the nondimensionalised equations in Litwin et al. (2025, ESurf). |
| `multiply_stream_power_term_by_w_over_dx` | `bool` | `false` | `switch` | - | Multiply the stream-power incision term by channel_width_w / dx. | This flow-width correction was proposed to reduce grid-resolution dependence by Perron et al. (2008, doi:10.1029/2007JF000977), following Howard (1994, doi:10.1029/94WR00757); see also Hergarten (2020, doi:10.5194/esurf-8-367-2020). The fixed channel-width approach is that of Perron et al. (2008). This correction is separate from use_specific_drainage_area. An alternative is to use specific area A/dx with m=1 and n=1 (Kargere et al., 2025, doi:10.5194/esurf-13-403-2025); that formulation implies channel concavity theta=m/n=1, rather than theta=0.5 for m=0.5 and n=1. |
| `channel_width_w` | `float` | `1` | `param` | - | Channel width w, in the same length units as dx. | Used only when multiply_stream_power_term_by_w_over_dx is true. The incision term is multiplied by w/dx. |
| `drainage_area_moving_average_kernel_size_pixels` | `int` | `1` | `param` | - | Odd-sized square moving-average kernel for drainage area used by stream-power incision; 1 disables smoothing. | Only positive odd values are allowed. |

### Hillslope diffusion

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `hillslope_model` | `string` | `adi` | `param` | - | Hillslope model; only adi is supported. | ADI linear diffusion follows Perron et al. (2008, doi:10.1029/2007JF000977). The diffusivity D of every pixel comes from the D column of units_csv; each face between two pixels uses the harmonic mean of their D, so a resistant unit limits the flux across a contact. |

### Uplift

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `uplift_rate` | `float` | `1e-4` | `param` | - | Uniform uplift rate (m yr^-1). | - |
| `baselevel_elevation` | `float` | `0` | `param` | - | Fixed open-boundary elevation (m). | - |

### Timestepping

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `timestep` | `float` | `100` | `param` | - | Fixed timestep (yr). | Adaptive timesteps are not supported. |
| `number_of_iterations` | `int` | `100` | `param` | - | Number of fixed timesteps. | No convergence or steady-state stopping is performed. |
| `progress_reporting_interval` | `int` | `500` | `param` | - | Progress-report interval in iterations. | Set 0 to suppress progress reporting. |

### Outputs

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `frequency_of_output_writing` | `int` | `0` | `param` | - | Write elevation every N iterations; 0 disables intermediate output. | Initial and final elevation are always written, each with a cumulative uplift raster (&lt;frame&gt;_cumulative_uplift.tif), which is also what a resumed run reads back. |
| `write_unit_maps` | `bool` | `true` | `switch` | - | Write a map of the unit at the surface with each elevation output. | &lt;frame&gt;_unit_code.tif holds the name code of the rock at the surface: one code per distinct unit name, numbered from 0 in order of first appearance in units_csv, so layers that share a name share a code. &lt;frame&gt;_unit_code.qml beside it is a QGIS style that labels every code with its name, so QGIS opens the raster as a map of unit names. &lt;write_fname&gt;_unit_legend.csv lists every layer: layer, code, name, contact levels and K. |
| `write_erodibility_rasters` | `bool` | `false` | `switch` | - | Write the erodibility K at the surface with each elevation output. | &lt;frame&gt;_erodibility.tif: the K the fluvial step used (initial and intermediate frames) or would use next (final frame). |
| `write_diffusivity_rasters` | `bool` | `false` | `switch` | - | Write the hillslope diffusivity D at the surface with each elevation output. | &lt;frame&gt;_diffusivity.tif: the D of each pixel that the hillslope step used (initial and intermediate frames) or would use next (final frame). Faces between pixels use the harmonic mean of these values. |
| `write_phi_rasters` | `bool` | `false` | `switch` | - | Write phi of the rock at the surface with each elevation output. | &lt;frame&gt;_phi.tif: the potential field at the surface, i.e. the elevation the surface rock had before deformation. Contacts are its contour lines at the units_csv top_level values. |
| `write_hillshade_rasters` | `bool` | `false` | `switch` | - | Write hillshade diagnostic rasters. | Written for the initial, intermediate and final topography, in the format set by diagnostics_write_output_format. |
| `write_drainage_area_rasters` | `bool` | `false` | `switch` | - | Write log10 drainage-area diagnostic rasters. | Written for the initial, intermediate and final topography, in the format set by diagnostics_write_output_format. Uses the routing model selected by fluvial_incision_model. |
| `diagnostics_write_output_format` | `string` | `png` | `param` | - | Format of hillshade and drainage-area diagnostics: cog, png, or both. | Applies only to write_hillshade_rasters and write_drainage_area_rasters; elevation outputs use write_output_format. |
| `intermediate_hillshade_write_path` | `string` | - | `io` | - | Optional directory for hillshade outputs. | Empty uses write_path. |
| `intermediate_drainage_area_write_path` | `string` | - | `io` | - | Optional directory for drainage-area outputs. | Empty uses write_path. |
| `write_intermediate_png_sidecars` | `bool` | `false` | `switch` | - | Keep PNG georeferencing sidecars. | False removes .wld/.pgw and .aux.xml sidecars after writing. |

### Channel network

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `write_channel_network` | `bool` | `false` | `switch` | - | Write the channel network with each elevation output. | Channels are the pixels with at least channel_network_threshold_contributing_pixels contributing pixels (the pixel itself included), routed D8 (steepest descent) on the model surface of that frame as it is: no pit filling. A pit or flat pixel with no lower neighbour ends the flow there. Boundaries follow boundary_conditions, so channels wrap across periodic edges. &lt;frame&gt;_channel_network.tif holds the drainage area (m^2) on channel pixels, nodata elsewhere; &lt;frame&gt;_channel_network.csv lists every channel pixel with its D8 receiver (blank where the flow leaves the grid or ends in a pit), drainage area and contributing pixels. The network is D8 whatever fluvial_incision_model is. |
| `channel_network_threshold_contributing_pixels` | `int` | `50` | `param` | `write_channel_network` | Contributing pixels (itself included) for a pixel to be a channel. | Drainage area threshold = this x cell_size_metres^2. Must be &gt;= 1. |

### Cross-sections

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `section_x_coordinates` | `string` | - | `param` | - | x coordinates of north-south cross-sections, comma separated (e.g. 250,500). | Each section runs along the grid column whose cells contain that x, snapped to the column's centre, so its surface is exactly the elevation raster's. Written with every elevation output: &lt;frame&gt;_section_x&lt;x&gt;_unit_code.tif (units, with the unit-map QGIS style beside it) and &lt;frame&gt;_section_x&lt;x&gt;_profile.csv (the surface). &lt;x&gt; is the snapped coordinate, in the convention of section_coordinates. In the section raster the horizontal axis is y, increasing northward (the section seen from the east); the vertical axis is elevation. |
| `section_y_coordinates` | `string` | - | `param` | - | y coordinates of west-east cross-sections, comma separated (e.g. 750). | As section_x_coordinates, along a grid row: &lt;frame&gt;_section_y&lt;y&gt;_unit_code.tif and _profile.csv. The horizontal axis is x, increasing eastward (the section seen from the south). |
| `section_coordinates` | `string` | `relative` | `param` | - | How section coordinates are given: relative or absolute. | relative: metres from the lower-left (south-west) corner of the grid. absolute: map coordinates in the grid's CRS. |
| `section_bottom_elevation_metres` | `float` | `0` | `param` | - | Elevation of the bottom of every cross-section (m). | Fixed for the whole run, with section_top_elevation_metres, so every frame of a section has the same size and extent. |
| `section_top_elevation_metres` | `float` | `0` | `param` | - | Elevation of the top of every cross-section (m). | Must be above section_bottom_elevation_metres when sections are requested. Set it above the highest surface of the run: a surface above it is cut off (the run log notes it once). |
| `section_dz_metres` | `float` | `1` | `param` | - | Height of each elevation bin in the cross-sections (m). | Each section cell shows the unit at its centre, so contacts are placed to within dz/2 vertically (and cell_size_metres/2 horizontally). A contact with apparent dip theta is drawn in steps about dz/tan(theta) wide; dz &lt;= cell_size_metres * tan(theta) keeps them no coarser than the columns. dz only affects the sections, not the model. |

<!-- END GENERATED CLI PARAMETERS -->
