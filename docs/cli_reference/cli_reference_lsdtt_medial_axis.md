# CLI reference: lsdtt-medial-axis

Computes interior shrinking-ball medial-axis transform (MAT) points from a
digital elevation model (DEM), using upward surface normals derived from a
direct polynomial fit. Optionally projects MAT centers onto valid DEM
cell-center samples to produce ridge-point outputs. The tool is experimental;
inspect outputs and parameters carefully before using them in further analysis.

The DEM must use a projected coordinate reference system with horizontal units
in metres. Elevations must also be in metres. The tool does not convert
vertical units.

## Usage

```
lsdtt-medial-axis <path> <parameter_file>
lsdtt-medial-axis <parameter_file>     # path defaults to ./
lsdtt-medial-axis -h                   # print help and exit
lsdtt-medial-axis -v                   # print version and exit
lsdtt-medial-axis -c                   # print citation and exit
```

## Parameter file format

```
# Lines beginning with # are comments.
key: value
```

Relative `read_path` and `write_path` values are interpreted relative to the
parameter file directory. The output directory must already exist.

## Pipeline overview

| Step | Description | Trigger |
|---|---|---|
| 1 | Fit a quadratic surface and derive `dz/dx` and `dz/dy`; optionally write upward-normal component rasters. | Always fits; normal rasters are controlled by their individual switches. |
| 2 | Compute interior shrinking-ball MAT points. | Always. |
| 3 | Project MAT centers to DEM samples and optionally write ridge points and rasters. | Projection runs if any ridge output is enabled. |

The MAT centers are computed even if `write_medial_axis_points` is false,
because ridge projection depends on them.

## Input and output parameters

| Parameter | Type | Default | Description |
|---|---|---|---|
| `read_path` | string | parameter file directory | Directory containing the input DEM. |
| `read_fname` | string | parameter file stem | Input DEM filename. GDAL-readable raster formats are accepted. |
| `write_path` | string | same as `read_path` | Existing directory for output files. |
| `write_fname` | string | input filename stem | Prefix used for output files. Must not be empty. |
| `write_output_format` | string | `cog` | Raster output format: `cog`, `gtiff`, `same_as_input`, or `png`. PNG is for visualisation, not analysis reuse. |
| `write_vector_format` | string | `flatgeobuf` | Vector format for point layers: `flatgeobuf` or `gpkg`. |
| `n_threads` | int | `0` | Number of OpenMP threads. `0` uses the runtime default. |

## Step 1: Polynomial surface fit and normals

A direct quadratic fit is evaluated at the DEM scale specified by
`polyfit_lambda_metres`. Its first derivatives are used internally for MAT
normals whether or not normal rasters are requested.

For fitted elevation `z = f(x, y)`, the upward unit normal is

```text
(-dz/dx, -dz/dy, 1) / sqrt((dz/dx)^2 + (dz/dy)^2 + 1)
```

The `x` and `y` components are eastward and northward components; `z` is the
upward component. All are dimensionless. The upward normal has `x` and `y` in
`[-1, 1]` and `z` in `[0, 1]`.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `polyfit_lambda_metres` | float | `70.0` | Characteristic lengthscale (half-wavelength, not radius) of the direct quadratic fit. Must be positive and at least one DEM cell in size. |
| `write_normal_x_raster` | bool | `false` | Write the eastward upward-normal component to `<write_fname>_normal_x.<ext>`. |
| `write_normal_y_raster` | bool | `false` | Write the northward upward-normal component to `<write_fname>_normal_y.<ext>`. |
| `write_normal_z_raster` | bool | `false` | Write the vertical upward-normal component to `<write_fname>_normal_z.<ext>`. |

Normal rasters use NoData where either derivative is invalid. `write_output_format`
controls the raster extension and encoding.

## Step 2: Shrinking-ball MAT

The tool considers DEM cells valid in the DEM and both derivative rasters. At
each such cell it iteratively places a ball center below the surface along the
negative upward normal, finds a nearby surface sample, and updates the radius.
Candidates that do not yield an accepted interior radius are rejected.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `initial_radius_metres` | float | `1500.0` | Initial and maximum accepted shrinking-ball radius. Accepted points must have a radius smaller than this value. |
| `detect_planar_degrees` | float | `10.0` | On the first iteration, reject a ball when the angle between the two center-to-surface vectors is below this threshold. Set to `0` to disable this check. |
| `denoise_degrees` | float | `8.0` | After the first iteration, stop shrinking and retain the previous ball when the denoising angle is below this threshold and the ball radius exceeds the distance between the surface samples. Set to `0` to disable this check. |
| `radius_convergence_metres` | float | `0.005` | Stop iterating when successive radii differ by less than this tolerance. |
| `max_iterations` | int | `30` | Maximum shrinking iterations per surface cell. |
| `write_medial_axis_points` | bool | `false` | Write MAT centers to `<write_fname>_medial_axis.<vector_ext>`. |

The MAT point layer has one 2D point feature for each accepted MAT center. Its
attributes are `x`, `y`, `z`, and `radius_metres`; `z` and `radius_metres` are
in metres. The point geometry uses the center's `x` and `y` coordinates.

## Step 3: Ridge projection and outputs

Ridge projection is performed if at least one of the ridge output switches is
true. For each accepted MAT center `c`, the algorithm projects `c` onto the
infinite 3D line through the source surface sample `p` and its shrinking-ball
neighbour sample `q`. It then selects a valid DEM cell-center sample in the
axis-aligned XY bounds of `p` and `q` with the smallest perpendicular distance
to the line through `c` and the projected point. The selected locations are
aggregated by DEM cell for output.

The ridge-projection approach is described by Lindenbergh et al. (2025) and
Hulskamp et al. (2026); see the full references below.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `write_ridge_points` | bool | `false` | Write one point feature per selected DEM cell to `<write_fname>_ridge_points.<vector_ext>`. |
| `write_ridge_count_raster` | bool | `false` | Write `<write_fname>_ridge_count.<raster_ext>` with the number of MAT centers projected to each selected cell. Cells without projected points are NoData. |
| `write_ridge_radius_largest_raster` | bool | `false` | Write `<write_fname>_ridge_radius_largest.<raster_ext>` with the largest contributing MAT radius at each selected cell. Cells without projected points are NoData. |

The ridge point layer uses 2D cell-center point geometry and has these
attributes:

| Attribute | Meaning |
|---|---|
| `z` | DEM elevation at the selected cell center, in metres. |
| `radius_largest` | Largest MAT-ball radius among centers projected to the cell, in metres. |
| `radii` | Comma-separated list of all contributing MAT-ball radii, in metres. |
| `count` | Number of MAT centers projected to the cell. |

The count and largest-radius rasters share the DEM grid. Their valid cells are
the projected ridge cells; all other cells are NoData.

## Example

```text
read_path: ./data/
read_fname: New_River_DEM.tif
write_path: ./lsdtt3_mat_output/
write_fname: New_River_medial_axis

polyfit_lambda_metres: 90.0
initial_radius_metres: 1500.0
detect_planar_degrees: 10.0
denoise_degrees: 8.0
radius_convergence_metres: 0.005
max_iterations: 30

write_medial_axis_points: true
write_ridge_points: true
write_ridge_count_raster: true
write_ridge_radius_largest_raster: true
write_vector_format: flatgeobuf
write_output_format: cog
```

The example's output directory must exist before running the tool.

## References

- Ma, J., Bae, S. W., & Choi, S. (2012). 3D medial axis point approximation
  using nearest neighbors and the normal field. *The Visual Computer*, 28,
  7–19. <https://doi.org/10.1007/s00371-011-0594-7>
- Peters, R., & Ledoux, H. (2016). Robust approximation of the medial axis
  transform of LiDAR point clouds as a tool for visualisation. *Computers &
  Geosciences*, 90, 123–133. <https://doi.org/10.1016/j.cageo.2016.02.019>
- Lindenbergh, R., Dewez, T., & Hulskemper, D. (2025). *Assessing 3D
  morphological dune changes using medial axes*. Contribution submitted to the
  6th Joint International Symposium on Deformation Monitoring (JISDM 2025),
  Karlsruhe, Germany, 7–9 April 2025. Karlsruhe Institute of Technology.
  <https://doi.org/10.5445/IR/1000179777>
- Hulskamp, R. L., Hulskemper, D. C., Antolínez, J. A. Á., Lindenbergh, R. C.,
  Pregnolato, M., & de Vries, S. (2026). Relating monthly to yearly
  morphological changes in embryonic coastal dune systems. *Journal of
  Geophysical Research: Earth Surface*, 131(10), e2026JF009232.
  <https://doi.org/10.1029/2026JF009232>
