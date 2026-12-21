# Cosmogenic erosion tools

The cosmogenic bindings cover three related scales:

- one-dimensional columns (`CRNColumn` and paired-nuclide diagnostics);
- raster production/concentration prediction;
- basin-scale inversion and outlet predictions.

For a basin workflow, first construct the same D8 flow/network context used by
the basin and chi tools, then use `crn_invert_basin_erosion` with a selected
basin and a measured concentration. The result retains inversion diagnostics
instead of writing them implicitly.

`crn_invert_basin_erosion` snaps samples exactly as `lsdtt-cosmo-tool` does:
the same `snapping_method` values and defaults as `sample_basin_snapping_method`,
a radius in metres (`snap_max_search_radius_metres`, 300 m) and a search that
starts at the sample's own pixel. A sample whose basin reaches the grid edge or
nodata gets `crn_status` `incomplete_basin` and is not inverted, unless
`keep_incomplete=True` (for a synthetic grid that is the whole problem).
`crn_status_detail` says why a row failed.
[From points to basins](../design_and_algorithms/points_to_basins.md) explains the
methods and statuses.

The runnable examples in `python_bindings/examples/` are a better starting
point than a synthetic one-line call:

- `cosmo_column.py`
- `cosmo_raster.py`
- `cosmo_basin.py`
- `cosmo_basin_carpathians.py`

See [Cosmogenic API](../python_api/cosmogenic.md) for the complete callable
reference and units.
