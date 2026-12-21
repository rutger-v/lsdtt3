# CLI reference: lsdtt-spectral-analysis

Spectral analysis of a raster after Perron, Kirchner and Dietrich (2008): finds characteristic spatial scales, such as ridge-valley spacing, dune or vegetation-pattern spacing, and their orientations. It computes the 2D power spectrum, compares it with the spectrum of synthetic fractal surfaces, and reports the frequencies and bearings that stand out. It is analysis only: it does not filter or write a filtered raster. Requires FFTW3. The method, its equations and its tests are described in [Spectral analysis](../design_and_algorithms/spectral_analysis.md).

## Usage

```
lsdtt-spectral-analysis  <path> <parameter_file>
lsdtt-spectral-analysis  <parameter_file>        # path defaults to ./
lsdtt-spectral-analysis  -h                      # print help and exit
lsdtt-spectral-analysis  -v                      # print version and exit
lsdtt-spectral-analysis  -c                      # print citation and exit
```

## Parameter file format

```
# Lines beginning with # are comments.
key: value
```

Keys use `snake_case`. The full parameter list is in [Parameters](#parameters),
generated from the CLI's own help.

---

## Requirements

Requires FFTW3 library. If FFTW3 is not available at compile time, this CLI is not built. Verify availability: `lsdtt-spectral-analysis -h` should execute without error.

---

## Pipeline overview

Steps run in this order:

| Step | Description |
|---|---|
| 1. Prepare | Load the raster, remove a best-fit plane, apply a Hann window, zero-pad to a power of two in each direction |
| 2. Periodogram | 2D FFT and periodogram; collapse to a radial spectrum |
| 3. Rollover | Log-bin the radial spectrum, find the rollover and the power-law exponent beta |
| 4. Background | Average the periodograms of `n_background_iterations` synthetic fractal surfaces with that exponent |
| 5. Normalise and test | Observed / background; flag binned frequencies above 2.9955 and 2D cells above `-ln(1 - confidence)` |
| 6. Output | Write the 2D spectrum rasters and the CSVs below |

---

## Input / output parameters

| Parameter | Type | Default | Description |
|---|---|---|---|
| `read_path` | string | directory of parameter file | Directory containing the input DEM. |
| `read_fname` | string | parameter file stem | Input DEM filename. Any GDAL-supported format. |
| `write_path` | string | same as `read_path` | Directory for output files. |
| `write_fname` | string | same as `read_fname` | Output filename stem. |

---

## Spectral analysis

`n_threads` defaults to `0`, which uses all available hardware threads. Use
`1` for serial execution, or set an explicit limit no greater than the allocated
physical cores on a shared machine.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `n_threads` | int | `0` | OpenMP threads; `0` uses all available hardware threads. |
| `spectral_log_bin_width` | float | `0.05` | Log10 bin width for the radial spectrum. |
| `n_background_iterations` | int | `100` | Number of synthetic fractal surfaces averaged into the background. More iterations bring the 2D test's false-alarm rate closer to nominal: at 9.21 it is about 1.5 in 10,000 cells at 100, 5 in 10,000 at 20 (the default before 2026-10-21). |
| `background_seed` | int | `-1` | Background seed; `-1` selects the reproducible built-in sequence (base 1000). For a given seed every output is bit-identical, whatever `n_threads` is. |
| `significant_frequencies_2d_confidence` | float | `0.9999` | Confidence level for `_significant_frequencies_2d.csv`; the normalised-PSD threshold is `-ln(1 - confidence)` (9.2103 at 0.9999). |

---

## Valley spacing

| Parameter | Type | Default | Description |
|---|---|---|---|
| `run_valley_spacing` | bool | `false` | Measure characteristic valley spacing. Former `compute_valley_spacing` is an unchanged-value alias. |
| `valley_spacing_axis` | string | `rows` | Axis along which spacing is measured: `rows` or `columns`. |
| `valley_spacing_margin` | int | `20` | Flow-direction boundary cells omitted at each end. |
| `valley_spacing_K` | float | `0` | Erodibility for the channelization index; `0` skips it. |
| `valley_spacing_D` | float | `0` | Hillslope diffusivity for the channelization index. |
| `valley_spacing_U` | float | `0` | Uplift rate for the channelization index. |
| `valley_spacing_area_exponent` | float | `0.45` | Dimensionless drainage-area exponent m. Former `valley_spacing_m` is an unchanged-value alias. |
| `valley_spacing_n` | float | `1.0` | Dimensionless slope exponent n. |

---

## Outputs

| Parameter | Type | Default | Description |
|---|---|---|---|
| `write_2d_spectrum_rasters` | bool | `true` | Write observed and background 2D PSD rasters. Former `write_2d_spectrum` is an unchanged-value alias. |
| `write_radial_spectrum` | bool | `false` | Write the log-binned radial spectrum CSV. |
| `write_significant_frequencies` | bool | `true` | Write significant frequencies and rollover summaries. |
| `write_significant_frequencies_2d` | bool | `true` | Write the individual significant 2D spectrum cells, with bearings. |

### Significant 2D frequencies with bearings

`_significant_frequencies_2d.csv` lists every cell of the 2D spectrum whose
normalised PSD (observed / background) exceeds `-ln(1 - confidence)`, the
χ²(2 DOF) quantile divided by 2 (Perron et al. 2008, eq. 9). It replaces the
legacy LSDTopoTools `_significant_freq.csv`, at the same default 99.99% level.

**Where 9.21 comes from.** For a surface with no characteristic scale, each
periodogram cell divided by its expected value (the normalised PSD) follows an
exponential distribution with mean 1: it is a sum of two squared Gaussians (the
real and imaginary parts of the Fourier coefficient), i.e. χ² with 2 degrees of
freedom, divided by 2. The chance that such a cell exceeds `t` is `exp(-t)`.
Setting that chance to 1 in 10,000 (confidence 0.9999) gives
`t = -ln(0.0001) = 9.2103`. The legacy code wrote the same value as
`18.42185 / 2`, half the χ²₂ value at 99.99 %. The binned test's 2.9955 is the
same construction at 95 % (`5.991 / 2`). See
[Spectral analysis, section 2.11](../design_and_algorithms/spectral_analysis.md)
for the derivation and for the effect of a finite number of background
iterations.

| Column | Units | Meaning |
|---|---|---|
| `bearing_rad`, `bearing_deg` | rad, ° | Direction of the wave vector, clockwise from north, in [0, 2π) / [0, 360). The crests run perpendicular to it. |
| `frequency_cycles_per_m` | cycles/m | Radial frequency of the cell. |
| `wavelength_m` | m | 1 / frequency. |
| `normalised_psd` | - | Observed PSD / background PSD. |

Five `#` comment lines at the top record the confidence, threshold,
effective background seed, number of background iterations and
`n_significant_frequencies`. When nothing passes the threshold, a further `#`
line under the column header says so in words:

```
# n_significant_frequencies,0
bearing_rad,bearing_deg,frequency_cycles_per_m,wavelength_m,normalised_psd
# No significant frequencies were found in this raster: no cell of the 2D spectrum exceeded the normalised PSD threshold of 9.21034 (confidence 0.9999). This is a valid result, not an error.
```

`_significant_frequencies.csv` does the same, with its threshold (2.9955)
and `n_significant_frequencies` added to its rollover lines. Read either file
with `pandas.read_csv(path, comment="#")`.

- The spectrum of a real surface is point-symmetric, so a significant
  frequency normally appears twice, at θ and θ + 180°. Use `bearing_deg % 180`
  for an axial (orientation) analysis, or keep one of each pair.
- The exception is the Nyquist edges of the padded grid, i.e. wavelengths near
  two cells. +Nyquist and −Nyquist are the same frequency, so the twin of a cell
  on the north Nyquist row is on that row too, at 360° − θ, and the twin of a
  cell on the east Nyquist column is on that column, at 180° − θ. Three cells
  (bearings 0°, 270° and 315° at the Nyquist corners) are their own twins and
  appear once.
- The bearing uses the physical frequency components, so it is correct when
  the padded grid is not square. The legacy code used index offsets, which
  agree only for square grids.
- The 2D spectrum has thousands of cells, so a few pass the threshold by
  chance alone. 1 in 10,000 at 0.9999 is the limit for infinitely many
  background iterations; with the default 100 the rate is about 1.5 in 10,000,
  i.e. about 2.4 entries (one or two pairs) on a 128 × 128 padded grid. Repeat
  a run with another `background_seed` and keep detections that persist.

---

## Output format

| Parameter | Type | Default | Description |
|---|---|---|---|
| `write_output_format` | string | `cog` | Raster output format: `cog`, `gtiff`, `same_as_input`, `png`. `png` writes an 8-bit scaled image with a worldfile and PAM sidecar for quick visualisation only, not for analysis reuse. Output files take the extension of the chosen format. |

---

## Notes

- The DFT treats the raster as periodic. To limit the leakage from the jump
  between opposite edges, the tile is detrended and multiplied by a Hann window
  that falls to zero at the edges, then zero-padded, before the FFT.
- PSD values are variance per DFT cell, in the input units squared (m² for an
  elevation raster); they are not divided by the frequency-cell area.
- The tile must hold several wavelengths of a pattern for its peak to stand out
  from the lowest-frequency bins.
- The 2D spectrum rasters are in frequency space, with the zero frequency at
  (0, 0) and axes in cycles/m. Each axis is padded to its own power of two, so
  when the padded row and column counts differ (e.g. a 200 × 500 input pads to
  256 × 512) the north and east frequency spacings differ and the rasters are
  written with non-square pixels. This is deliberate: both axes are exact. They
  are the only lsdtt3 outputs with non-square pixels.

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

### Threading and boundaries

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `boundary_conditions` | `string` | `oooo` | `param` | - | Boundary conditions (north, east, south, west); only periodicity is used. | Four-character string for north, east, south, west: o = open, n = no-flux, p = periodic, b = forced outlet. Here only periodicity matters: the Holder exponent's windows wrap across a periodic pair (north and south, or east and west, must agree) and may not cross any other edge, so cells within a window radius of a non-periodic edge lose that scale. |
| `n_threads` | `int` | `0` | `io` | - | Number of OpenMP threads. | 0 = use all available hardware threads. A positive value is honoured verbatim and OVERRIDES OMP_NUM_THREADS, so setting 1 here runs serial on any machine. |

### Output format

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `write_output_format` | `string` | `cog` | `io` | - | Output raster format. | Allowed values: cog, gtiff, same_as_input, png. cog: Cloud Optimised GeoTIFF (default). gtiff: plain compressed GeoTIFF. same_as_input: match the input raster format. png: 8-bit scaled image with a worldfile and PAM sidecar for georeferencing - for quick visualisation only, not for analysis reuse. Output files take the extension of the chosen format. |

### Spectral options

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `spectral_log_bin_width` | `float` | `0.05` | `param` | - | Log10 bin width for the radial spectrum. | Controls the width of each frequency bin in log10 space. Smaller values give finer frequency resolution. Default is 0.05. |
| `run_spectral_analysis` | `bool` | `true` | `switch` | - | Run the full spectral analysis (periodogram, background, rollover). | The periodogram, the Monte Carlo background spectrum, the rollover and spectral slopes, and every output that depends on them (write_2d_spectrum_rasters, write_radial_spectrum, write_significant_frequencies, write_significant_frequencies_2d, the spectral_slope band fit). Most of the run time is the background spectrum (n_background_iterations synthetic surfaces, each FFT'd on the padded grid). Set false to run only the Holder exponent, the Holder-conditioned hypsometry or the valley spacing; the spectral output toggles are then ignored. |
| `n_background_iterations` | `int` | `100` | `param` | - | Number of synthetic fractal surfaces averaged into the background spectrum. | Each iteration makes a synthetic surface (white noise filtered to a power-law spectrum with the fitted exponent beta, scaled to the tile's standard deviation) and takes its periodogram with the same window and padding; the background is their mean. Its scatter in each cell is about 1/sqrt(N), and the 2D test's threshold assumes the background is exact: at 9.21 the per-cell false-alarm rate is (1 + 9.21/N)^-N, about 1.5e-4 at the default N = 100 (nominal 1e-4) and 5e-4 at N = 20. Default is 100. |
| `background_seed` | `int` | `-1` | `param` | - | Base seed for the Monte Carlo background spectrum. | Iteration i uses seed = background_seed + i. Default (-1) uses the built-in sequence (base 1000), which is always reproducible. Set an explicit non-negative integer to pin a specific realisation - record the value alongside results to reproduce them exactly. |
| `spectral_slope_min_wavelength_metres` | `float` | `0` | `param` | - | Shortest wavelength (m) of an optional spectral-slope fit over a band; unset = no band fit. | Set together with spectral_slope_max_wavelength_metres to fit beta = -(slope of log10 PSD against log10 frequency) over the log-binned observed radial spectrum (the rows of _radial_spectrum.csv) whose wavelength lies in [min, max], ends included. The fitted beta, its standard error, r^2, the number of bins and the frequency and wavelength range they cover are printed, recorded in the run summary and written as # lines of _significant_frequencies.csv, with the Hurst exponent H = (beta - 2)/2 and fractal dimension D_f = 3 - H (valid for a self-affine surface, 2 &lt; beta &lt; 4; reported as computed outside it). Use it to compare the spectral slope with the Holder exponent over the same scales: the Holder windows span radii (pixels) times the cell size. 0 (the default) means unset; both 0 = no band fit. Otherwise both must be set, finite and &gt; 0, with the minimum less than the maximum; one set and the other 0 is refused. Fewer than 3 bins in the band gives a warning and NaN values, not an error. |
| `spectral_slope_max_wavelength_metres` | `float` | `0` | `param` | - | Longest wavelength (m) of an optional spectral-slope fit over a band; unset = no band fit. | See spectral_slope_min_wavelength_metres. 0 (the default) means unset; when set, must be finite, &gt; 0 and greater than the minimum. |
| `significant_frequencies_2d_confidence` | `float` | `0.9999` | `param` | - | Confidence level for a 2D spectrum cell to be written as significant. | A cell is significant when its normalised PSD exceeds -ln(1 - confidence), the chi-squared (2 DOF) quantile divided by 2 (Perron et al. 2008, eq. 9). 0.9999 gives 9.2103, as in the legacy LSDTopoTools output; 0.95 gives 2.9957. Must lie strictly between 0 and 1. The spectrum has thousands of cells, so at 0.95 hundreds pass by chance alone. |

### Output toggles

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `write_2d_spectrum_rasters` | `bool` | `true` | `switch` | - | Write the 2D observed and background PSD rasters. | Writes _psd_2d.&lt;ext&gt; and _background_psd_2d.&lt;ext&gt; in frequency space; write_output_format selects the extension. |
| `write_radial_spectrum` | `bool` | `false` | `switch` | - | Write the log-binned radial spectrum as a CSV. | Writes _radial_spectrum.csv with columns: frequency, wavelength, psd, background_psd, normalised_psd, beta_by_bin, r_sq_by_bin, hurst_exponent_by_bin, fractal_dimension_by_bin (H = (beta - 2)/2 and D_f = 3 - H from beta_by_bin; valid for a self-affine surface, 2 &lt; beta &lt; 4). |
| `write_significant_frequencies` | `bool` | `true` | `switch` | - | Write a CSV of frequencies with significant spectral power. | Writes _significant_frequencies.csv. A frequency is significant if its normalised PSD exceeds the chi-squared 95% CI threshold (2.9955). Lines starting with # give the rollover summary, the threshold and n_significant_frequencies, then the Hurst exponent and fractal dimension from the rollover and sub-rollover beta, where the sub-rollover beta came from (sub_rollover_fit, or a fallback: rollover_beta or default_value), and the band fit when spectral_slope_min/max_wavelength_metres are set; when n_significant_frequencies is 0 a line under the column header says no significant frequencies were found. |
| `write_significant_frequencies_2d` | `bool` | `true` | `switch` | - | Write a CSV of individual 2D spectrum cells with significant power, with bearings. | Writes _significant_frequencies_2d.csv with columns bearing_rad, bearing_deg, frequency_cycles_per_m, wavelength_m, normalised_psd. The bearing is the direction of the wave vector, clockwise from grid north (from true north with bearings_relative_to_true_north, converted with the convergence at the grid centre, since the spectrum belongs to the whole raster); the crests run perpendicular to it. The spectrum of a real surface is point-symmetric, so each significant frequency appears twice, at bearings theta and theta + 180, except cells on the Nyquist edges of the padded grid (wavelengths near two cells), whose twin is at 360 - theta (first row) or 180 - theta (first column), or which appear once. Equivalent to the legacy _significant_freq.csv. The threshold is set by significant_frequencies_2d_confidence. Lines starting with # record the confidence, threshold, seed, iterations and n_significant_frequencies; when that is 0 a line under the column header says no significant frequencies were found, so an empty table is never mistaken for a failed run. Read with pandas.read_csv(path, comment='#'). |

### Valley spacing

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `run_valley_spacing` | `bool` | `false` | `switch` | - | Measure characteristic valley spacing (Perron 2008 / Bonetti 2020). | Reports three independent measures because each fails differently: the POWER-WEIGHTED mean of spectral peaks (Perron et al. 2008 -- weighted, not the argmax, because spacing occupies a band); the CONVEX HALF-WIDTH, the mean run of convex cells across the valleys, which uses thousands of samples and so survives a domain too small for a spectral peak; and the small-scale spectral exponent alpha, predicted to be 2m-3 (Bonetti et al. 2020, Hooshyar et al. 2021). Writes _valley_spacing.csv and, with the spectrum, _valley_spacing_spectrum.csv. |
| `valley_spacing_axis` | `string` | `rows` | `param` | - | Axis the spacing is measured ALONG: rows or columns. | Valleys run in the flow direction, so a landscape draining north-south has its spacing measured east-west, i.e. along rows. |
| `valley_spacing_margin` | `int` | `20` | `param` | - | Cells dropped at each end of the FLOW direction before measuring. | Base level pins elevation there, so those lines carry the boundary's imprint rather than the landscape's own scale. |
| `valley_spacing_K` | `float` | `0` | `param` | - | Erodibility K, for the Bonetti channelization index. 0 = skip CI. | CI = K l^(m+n) / (D^n U^(1-n)); for n = 1 it is independent of U. CI_c ~ 32-37 marks first channelization, so reporting CI beside the measured spacing is what makes a result comparable to the literature. |
| `valley_spacing_D` | `float` | `0` | `param` | - | Hillslope diffusivity D, for the channelization index. | See valley_spacing_K. |
| `valley_spacing_U` | `float` | `0` | `param` | - | Uplift rate U, for the channelization index (unused when n = 1). | See valley_spacing_K. |
| `valley_spacing_area_exponent` | `float` | `0.45` | `param` | - | Drainage-area exponent m, for CI and for the alpha = 2m-3 prediction. | See valley_spacing_K. |
| `valley_spacing_n` | `float` | `1.0` | `param` | - | Slope exponent n, for the channelization index. | See valley_spacing_K. |

### Holder exponent

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `run_holder_exponent` | `bool` | `false` | `switch` | - | Compute the pointwise Holder exponent alpha. | With the default oscillation estimator, O = max z - min z over square windows of half-width delta (pixels, or metres converted to pixels: holder_min_window_radius_metres) at several scales, and alpha is the least-squares slope of log O against log delta (Kolwankar and Levy Vehel 2002; Keylock et al.). Any surface with a gradient at the window scale (planar, convex or concave) gives alpha near 1; cliffs, knickpoints, sharp crests and grid-scale roughness give alpha below 1; stationary points (summits, pits, saddles, flat crests and floors) give alpha near 2. A scale is skipped at a cell when its window crosses a non-periodic edge, contains nodata, or has O &lt;= holder_min_oscillation_metres; cells with fewer than holder_min_valid_scales usable scales are nodata. holder_estimator_algorithm_choice selects the second-difference estimator instead. |
| `holder_min_window_radius_pixels` | `int` | `1` | `param` | - | Smallest window half-width delta_1 (pixels). | The window is the (2 delta + 1) x (2 delta + 1) square centred on the cell. Must be &gt;= 1. Must stay at its default when the radii are given in metres (holder_min_window_radius_metres). |
| `holder_max_window_radius_pixels` | `int` | `16` | `param` | - | Largest window half-width delta_K (pixels). | Must exceed holder_min_window_radius_pixels by at least holder_n_window_scales - 1. Cells closer than this to a non-periodic edge lose the largest scales. Must stay at its default when the radii are given in metres (holder_max_window_radius_metres). |
| `holder_min_window_radius_metres` | `float` | `0` | `param` | - | Smallest window half-width delta_1 in metres; unset (0) = use the pixel radii. | Set together with holder_max_window_radius_metres to give the window radii in metres, so DEMs of different resolution are compared over the same physical scales. The holder_n_window_scales radii are spaced geometrically in metres from the minimum to the maximum, each converted to pixels with round(radius / dx), where dx is the DEM's x cell size (the x and y cell sizes must agree to 1e-4 relative), then forced to distinct increasing integers with the last equal to round(maximum / dx), as for the pixel radii; so 30 to 480 m on a 30 m DEM gives the pixel defaults 1, 2, 3, 4, 5, 7, 11, 16. 0 (the default) means unset; both 0 = the pixel options apply. Otherwise both must be set, finite and &gt; 0, with the minimum less than the maximum, and holder_min_window_radius_pixels and holder_max_window_radius_pixels must stay at their defaults; one set and the other 0 is refused. Once the DEM is read, a range that rounds to a minimum below 1 pixel, or to fewer than holder_n_window_scales distinct pixel radii, is refused. |
| `holder_max_window_radius_metres` | `float` | `0` | `param` | - | Largest window half-width delta_K in metres; unset (0) = use the pixel radii. | See holder_min_window_radius_metres. 0 (the default) means unset; when set, must be finite, &gt; 0 and greater than the minimum. |
| `holder_n_window_scales` | `int` | `8` | `param` | - | Number of window scales K, spaced geometrically (2 to 16). | Radii are round(delta_1 r^(k-1)) with r = (delta_K/delta_1)^(1/(K-1)), forced to distinct increasing integers, the last equal to delta_K (in pixels, or in metres converted to pixels; see holder_min_window_radius_metres). The defaults give 1, 2, 3, 4, 5, 7, 11, 16. The radii used are printed and recorded in the run summary. |
| `holder_min_valid_scales` | `int` | `4` | `param` | - | Fewest usable scales for a cell to get an alpha (3 to holder_n_window_scales). | Two scales always fit a line exactly, so 3 is the floor. |
| `holder_min_oscillation_metres` | `float` | `1e-06` | `param` | - | Oscillation O, or second difference D (metres), at or below which a scale is unusable at a cell. | The floor of both estimators. Flat windows have O = 0 and planes have D = 0, with no logarithm. The default is a fixed 1e-6 m because the DEM's vertical resolution cannot be read from the raster; set it to the vertical resolution (e.g. 0.01 for centimetre DEMs) to keep quantisation steps out of the fit. |
| `holder_estimator_algorithm_choice` | `string` | `oscillation` | `param` | - | Holder estimator. Allowed values: oscillation, second_difference. | oscillation: O = max z - min z over the square window of each radius delta, and alpha is the slope of log O against log delta (Kolwankar and Levy Vehel 2002; Keylock et al.). second_difference: at each radius delta, D = the largest of \|z(x + delta e) - 2 z(x) + z(x - delta e)\| along the row and the column and half of it along the two diagonals (whose points are sqrt(2) delta away), and alpha is the slope of log D against log delta. A linear trend cancels, so curved smooth surfaces give alpha near 2 wherever they are curved, not only at stationary points, and planes give D = 0: no usable scale, alpha nodata (counted as cells below the floor). A scale is skipped when any of its 9 points is nodata or beyond a non-periodic edge, or D &lt;= holder_min_oscillation_metres. Not in Keylock et al.; noisier than the oscillation (one lag per direction, not a window extreme). |
| `write_holder_exponent_raster` | `bool` | `true` | `switch` | - | Write the Holder exponent raster (with run_holder_exponent). | Writes _holder_exponent.&lt;ext&gt;; write_output_format selects the extension. |
| `write_holder_fit_r2_raster` | `bool` | `false` | `switch` | - | Write the r^2 of each cell's log O against log delta fit. | Writes _holder_fit_r2.&lt;ext&gt;, to see where the scaling is poor; nodata where alpha is nodata. |
| `write_holder_planar_mask_raster` | `bool` | `false` | `switch` | - | Write a 0/1 raster of cells whose alpha is nodata only because of the floor. | Writes _holder_planar_mask.&lt;ext&gt; (byte; 255 = nodata where the DEM is nodata). 1 where at least holder_min_valid_scales scales are free of edges and nodata but fewer than that many exceed holder_min_oscillation_metres: planar cells under second_difference (D = 0 on any plane), flat windows under oscillation. 0 at every other cell with data, so nodata alpha from an edge or from nodata in the DEM reads 0. The count is printed and recorded either way. |

### Holder hypsometry

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `run_holder_hypsometry` | `bool` | `false` | `switch` | - | Compute Holder-conditioned hypsometry over the whole DEM (needs run_holder_exponent). | After Keylock et al. (2020). Uses every cell with both an elevation and an alpha. z and alpha are normalised to z* and alpha* in [0, 1] (holder_hypsometry_normalisation_choice), then split into equal-count bands (holder_hypsometry_n_bands). I_hyp = mean z* (the hypsometric integral), I_alpha = mean alpha*. The profile I_hyp\|alpha* is the mean z* in each alpha* band, at the band's median alpha*; I_alpha\|z* is the mean alpha* in each z* band. For each profile the residuals (band mean minus the integral, each band weighted equally) give a standard deviation, skewness and excess kurtosis, and theta is the least-squares slope of band mean against band median. Cells tied on a band edge (including the tails clamped to 0 and 1) are split between the bands by cell order. Writes _holder_hypsometry.csv (one summary row). Exits with an error if fewer than 3 cells are usable or either variable has equal lower and upper bounds. |
| `holder_hypsometry_normalisation_choice` | `string` | `percentile` | `param` | - | How z and alpha are normalised to [0, 1]. Allowed values: percentile, min_max. | percentile: (v - lo) / (hi - lo) clamped to [0, 1], with lo and hi the holder_hypsometry_normalisation_min_percentile and _max_percentile percentiles of the used cells; resists extreme alpha at edges, flats and single-cell spikes. min_max: lo and hi are the minimum and maximum (Keylock et al. 2020, eqs 1-2). |
| `holder_hypsometry_normalisation_min_percentile` | `float` | `1` | `param` | - | Lower percentile bound of the percentile normalisation. | Percentiles interpolate linearly between sorted values. Must satisfy 0 &lt;= min &lt; max &lt;= 100 (checked under either normalisation; ignored by min_max). |
| `holder_hypsometry_normalisation_max_percentile` | `float` | `99` | `param` | - | Upper percentile bound of the percentile normalisation. | Must satisfy 0 &lt;= min &lt; max &lt;= 100 (checked under either normalisation; ignored by min_max). |
| `holder_hypsometry_n_bands` | `int` | `0` | `param` | - | Number of equal-count bands of alpha* and of z*; 0 = automatic. | Automatic: N / 8000 (integer division) clamped to 20..500, and at most N, for N usable cells, so a band holds about 8000 cells (Keylock et al. used 500 bands on a 2048 x 2048 DEM). A value above N is an error. |
| `write_holder_hypsometry_profiles_csv` | `bool` | `false` | `switch` | - | Write both conditional profiles, one row per band (with run_holder_hypsometry). | Writes _holder_hypsometry_profiles.csv in long format with columns profile (hyp_given_alpha or alpha_given_z), band_index, band_median, band_mean, n_cells. |
| `write_holder_joint_histogram_csv` | `bool` | `false` | `switch` | - | Write the 50 x 50 joint histogram of (alpha*, z*) (with run_holder_hypsometry). | Writes _holder_joint_histogram.csv in long format, every bin including empty ones, with columns alpha_bin_index, z_bin_index, alpha_star_lower, alpha_star_upper, z_star_lower, z_star_upper, n_cells. Bins are equal width on [0, 1]; a value of exactly 1 is in the last bin. |

### Orientations

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `bearings_relative_to_true_north` | `bool` | `false` | `param` | - | Write bearings, aspects and orientations clockwise from true north. | Off (default): they are clockwise from grid north (grid up), so in an oblique frame with the feature along +x, 90 degrees means along the feature. On: each value is converted with the grid convergence at its own location (each cell of a raster, each row of a table), which also removes the up to about 3 degree difference between UTM grid north and true north. Angles between two directions (junction angles, deflections, contrasts) are unchanged, and hillshade illumination always stays relative to grid up. Needs a raster with a CRS. |

<!-- END GENERATED CLI PARAMETERS -->
