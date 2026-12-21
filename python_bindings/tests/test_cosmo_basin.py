import geopandas as gpd
import numpy as np
from shapely.geometry import Point
import pytest

import lsdtt3

pytestmark = [pytest.mark.property, pytest.mark.unit]


def test_basin_inversion_returns_annotated_geodataframe():
    """crn_invert_basin_erosion on one sample returns status ok, at least one basin pixel,
    and a positive erosion rate and predicted concentration.
    """
    values = np.array([[100.0, 99.0, 98.0], [101.0, 100.0, 97.0], [102.0, 101.0, 96.0]], dtype=np.float32)
    meta = lsdtt3.RasterMeta.from_shape(3, 3, cell_size=30.0, x_min=500_000.0, y_min=4_400_000.0)
    dem = lsdtt3.Raster.from_numpy(values, np.ones(values.shape, dtype=bool), meta)
    flow = lsdtt3.FlowInfo(dem)
    production = lsdtt3.crn_uniform_raster(dem, 1.0)
    samples = gpd.GeoDataFrame(
        {"concentration": [200_000.0]},
        geometry=[Point(500_045.0, 4_400_045.0)],
    )

    # The 3 x 3 grid is the whole problem, so its edge-reaching basin is kept.
    result = lsdtt3.crn_invert_basin_erosion(
        flow, samples, production, channel_threshold_pixels=1, snap_max_search_radius_metres=30.0,
        keep_incomplete=True,
    )

    assert result.loc[0, "crn_status"] == "ok"
    assert result.loc[0, "basin_pixels"] >= 1
    assert result.loc[0, "erosion_rate_g_cm2_yr"] > 0
    assert result.loc[0, "predicted_concentration_atoms_g"] > 0


def _rimmed_valley():
    """9 x 9 grid, 30 m cells: an edge ring at 0 m, a 200 m rim inside it with one
    gap at (7, 4), and an interior valley down column 4 that leaves through the
    gap. A sample on the interior valley has a basin clear of the grid edge."""
    z = np.zeros((9, 9), dtype=np.float32)
    for r in range(9):
        for c in range(9):
            if r in (0, 8) or c in (0, 8):
                z[r, c] = 0.0
            elif r in (1, 7) or c in (1, 7):
                z[r, c] = 200.0
            else:
                z[r, c] = 50.0 + 5.0 * abs(c - 4) + 2.0 * (6 - r)
    z[7, 4] = 5.0
    meta = lsdtt3.RasterMeta.from_shape(9, 9, cell_size=30.0, x_min=500_000.0, y_min=4_400_000.0)
    dem = lsdtt3.Raster.from_numpy(z, np.ones(z.shape, dtype=bool), meta)
    return dem, lsdtt3.FlowInfo(dem), lsdtt3.crn_uniform_raster(dem, 1.0)


def _cell_point(row, col):
    return Point(500_000.0 + (col + 0.5) * 30.0, 4_400_270.0 - (row + 0.5) * 30.0)


def test_basin_inversion_statuses_match_the_cli():
    """With the defaults (as lsdtt-cosmo-tool): an interior sample is ok, a sample on
    the grid edge is incomplete_basin and not inverted, a point off the grid is
    outside_dem, a sample with no channel in reach is snap_failed; each failure has a
    crn_status_detail, and the old status strings are named there."""
    _, flow, production = _rimmed_valley()
    samples = gpd.GeoDataFrame(
        {"concentration": [200_000.0] * 3},
        geometry=[_cell_point(5, 4), _cell_point(8, 4), Point(0.0, 0.0)],
    )
    result = lsdtt3.crn_invert_basin_erosion(
        flow, samples, production, channel_threshold_pixels=2, snap_max_search_radius_metres=0.0,
    )
    assert list(result["crn_status"]) == ["ok", "incomplete_basin", "outside_dem"]
    assert result.loc[0, "crn_status_detail"] == ""
    assert result.loc[0, "erosion_rate_g_cm2_yr"] > 0
    assert result.loc[1, "basin_pixels"] > result.loc[0, "basin_pixels"]
    assert np.isnan(result.loc[1, "erosion_rate_g_cm2_yr"])
    assert "grid edge or nodata" in result.loc[1, "crn_status_detail"]
    assert "was outside_flow_grid" in result.loc[2, "crn_status_detail"]

    # A filtered frame (index starting at 1) is read by position.
    kept = lsdtt3.crn_invert_basin_erosion(
        flow, samples.iloc[[1]], production, channel_threshold_pixels=2,
        snap_max_search_radius_metres=0.0, keep_incomplete=True,
    )
    assert kept.iloc[0]["crn_status"] == "ok"

    rim = gpd.GeoDataFrame({"concentration": [200_000.0]}, geometry=[_cell_point(1, 1)])
    failed = lsdtt3.crn_invert_basin_erosion(
        flow, rim, production, channel_threshold_pixels=1000, snap_max_search_radius_metres=30.0,
    )
    assert failed.loc[0, "crn_status"] == "snap_failed"
    assert "was channel_not_found" in failed.loc[0, "crn_status_detail"]


def test_basin_inversion_snaps_from_the_own_pixel_in_metres():
    """The search starts at the sample's own pixel (radius 0, as every CLI); the radius
    in metres is rounded up to pixels; the deprecated pixel radius still works, with a
    DeprecationWarning, and gives the same snap; an unknown method is refused."""
    _, flow, production = _rimmed_valley()
    samples = gpd.GeoDataFrame({"concentration": [200_000.0]}, geometry=[_cell_point(5, 4)])
    metres = lsdtt3.crn_invert_basin_erosion(
        flow, samples, production, channel_threshold_pixels=2, snap_max_search_radius_metres=31.0,
    )
    assert (metres.loc[0, "snapped_row"], metres.loc[0, "snapped_col"]) == (5, 4)
    assert metres.loc[0, "snap_radius_pixels"] == 0
    with pytest.warns(DeprecationWarning, match="snap_radius_pixels is deprecated"):
        pixels = lsdtt3.crn_invert_basin_erosion(
            flow, samples, production, channel_threshold_pixels=2, snap_radius_pixels=2,
        )
    assert pixels.loc[0, "outlet_flat"] == metres.loc[0, "outlet_flat"]
    # Bit-for-bit: the basin sums are taken in a fixed order, whatever the threads.
    assert pixels.loc[0, "erosion_rate_g_cm2_yr"] == metres.loc[0, "erosion_rate_g_cm2_yr"]
    with pytest.raises(ValueError, match="sample_basin_snapping_method"):
        lsdtt3.crn_invert_basin_erosion(flow, samples, production, snapping_method="nearest")


def test_pair_diagnostics_returns_annotated_geodataframe():
    """crn_pair_diagnostics in burial mode, on the Al26 and Be10 concentrations of a
    steady-state column, converges with a positive erosion rate and a burial time of
    zero or more.
    """
    column = lsdtt3.CRNColumn()
    steady = column.steady_state(
        effective_erosion_rate_g_cm2_yr=0.01,
        production_scaling=1.0,
    )
    samples = gpd.GeoDataFrame(
        {"Al26_CONC": [steady.concentration_al26], "Be10_CONC": [steady.concentration_be10]},
        geometry=[Point(0.0, 0.0)],
    )
    result = lsdtt3.crn_pair_diagnostics(samples, mode="burial")
    assert result.loc[0, "crn_pair_status"] == "Converged"
    shifted = lsdtt3.crn_pair_diagnostics(samples.set_index(samples.index + 5), mode="burial")
    assert shifted.iloc[0]["crn_pair_status"] == "Converged"
    assert result.loc[0, "crn_pair_erosion_rate_g_cm2_yr"] > 0
    assert result.loc[0, "crn_pair_time_yr"] >= 0
